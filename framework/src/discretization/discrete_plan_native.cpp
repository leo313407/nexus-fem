#include "nexus/coefficient/native_scalar_traits.hpp"
#include "discrete_plan_impl.hpp"

namespace Nexus {
class ScalarMixedMassOperator final:public mfem::Operator {
public:
    ScalarMixedMassOperator(Field& trial,Field& test,mfem::Coefficient& coefficient,const std::vector<int>& attributes)
        :mfem::Operator(test.space().GetTrueVSize(),trial.space().GetTrueVSize()),
          rule_(mfem::IntRules.Get(test.space().GetTypicalFE()->GetGeomType(),
              3*std::max(trial.descriptor().order,test.descriptor().order)+2)),
          trial_(trial.space(),rule_,{{EvaluationChannel::Value}}),test_(test.space(),rule_,{{EvaluationChannel::Value}}),
          qspace_(*test.space().GetMesh(),rule_),coefficient_(qspace_) {
        coefficient.Project(coefficient_);
        restrictCoefficient(attributes);
    }
    void restrictCoefficient(const std::vector<int>& attributes) {
        if(!attributes.empty()) {
            mfem::Array<int> mask(test_.space().GetMesh()->attributes.Max()+1);mask=0;
            for(int a:attributes){if(a<=0||a>=mask.Size())throw std::runtime_error("Invalid mixed mass region");mask[a]=1;}
            const auto* m=mask.Read();const auto* a=test_.attributes().Read();auto* c=coefficient_.ReadWrite();const int nq=rule_.GetNPoints();
            mfem::forall(coefficient_.Size(),[=] MFEM_HOST_DEVICE(int i){if(!m[a[i/nq]])c[i]=0.0;});
        }
    }
    void Mult(const mfem::Vector& x,mfem::Vector& y)const override {
        trial_.interpolate(x,values_);values_*=coefficient_;test_.integrate(values_,y);
    }
    void MultTranspose(const mfem::Vector& x,mfem::Vector& y)const override {
        test_.interpolate(x,values_);values_*=coefficient_;trial_.integrate(values_,y);
    }
private:
    const mfem::IntegrationRule& rule_;VolumeQuadrature trial_,test_;
    mfem::QuadratureSpace qspace_;mfem::QuadratureFunction coefficient_;mutable mfem::Vector values_;
};

void DiscretePlan::Impl::compileNative(Native& n) {
        ++calls_["native_compile"];
        PerformanceContext context(identity_);AccumulatedTimer timer(assembly_seconds_);PerformanceScope profile("equation.assembly");
        pc_.dirty=true;
        auto& spec=n.spec;auto& test=registry_.get(spec.test_field);
        auto* trial=spec.trial_field.empty()?nullptr:&registry_.get(spec.trial_field);
        if(spec.kind==NumericalTerm::Divergence) {
            const auto* constant=nativeConstant(spec.coefficient.get());
            if((spec.attribute_values.empty()&&spec.coefficient&&(!constant||constant->constant!=1.0))||
               std::any_of(spec.attribute_values.begin(),spec.attribute_values.end(),[](double x){return x!=1.0;}))
                throw std::runtime_error("Divergence template requires a unit coefficient; use scale for a constant multiplier: "+spec.name);
        }
        const auto key=nativeKey(n);
        const bool reusable=!spec.time_dependent&&!spec.refresh_on_snapshot;
        if(reusable){auto found=cache_->entries.find(key);if(found!=cache_->entries.end())if(auto storage=found->second.storage.lock()) {
            ++calls_["native_cache_hits"];const auto& entry=found->second;n.storage=std::move(storage);n.op=entry.op;n.form=entry.form;n.mixed=entry.mixed;n.load=entry.load;spec.coefficient=entry.coefficient;return;
        }}
        ++calls_["native_cache_misses"];n.storage=std::make_shared<AssemblyResult>(fields_);n.op=nullptr;n.form=nullptr;n.mixed=nullptr;n.load=nullptr;
        if(!spec.attribute_values.empty()){auto coefficient=std::make_shared<mfem::PWConstCoefficient>(spec.attribute_values.size());mfem::Vector values(spec.attribute_values.size());std::copy(spec.attribute_values.begin(),spec.attribute_values.end(),values.HostWrite());coefficient->UpdateConstants(values);spec.coefficient=std::move(coefficient);}
        if(!spec.coefficient)spec.coefficient=std::make_shared<mfem::ConstantCoefficient>(1.0);
        auto remember=[&](){if(reusable)cache_->entries[key]={n.storage,n.op,n.form,n.mixed,n.load,spec.coefficient};};
        auto& coefficient=*spec.coefficient;
        n.revision=spec.revision?spec.revision():0;
        auto marker=[&](bool boundary)->mfem::Array<int>& {
            auto& mesh=*test.space().GetMesh();
            const auto& attrs=boundary?mesh.bdr_attributes:mesh.attributes;
            mfem::Array<int> m(attrs.Size()?attrs.Max():0);m=spec.attributes.empty()?1:0;
            for(int a:spec.attributes) {if(a<=0 || a>m.Size())throw std::runtime_error("Invalid contribution attribute in "+spec.name);m[a-1]=1;}
            return n.storage->marker(std::move(m));
        };
        if(spec.kind==NumericalTerm::Source || spec.kind==NumericalTerm::VectorSource ||
           spec.kind==NumericalTerm::BoundarySource || spec.kind==NumericalTerm::NormalBoundarySource || spec.kind==NumericalTerm::GradientSource) {
            auto& load=n.storage->linear(test);
            if(spec.kind==NumericalTerm::VectorSource) {
                if(!spec.vector_coefficient)throw std::runtime_error("Vector source needs a vector coefficient");
                load.AddDomainIntegrator(new mfem::VectorFEDomainLFIntegrator(*spec.vector_coefficient),marker(false));
            } else if(spec.kind==NumericalTerm::GradientSource) {
                if(!spec.vector_coefficient)throw std::runtime_error("Gradient source requires a vector coefficient");
                load.AddDomainIntegrator(new mfem::DomainLFGradIntegrator(*spec.vector_coefficient),marker(false));
            } else if(spec.kind==NumericalTerm::BoundarySource)
                load.AddBoundaryIntegrator(new mfem::BoundaryLFIntegrator(coefficient),marker(true));
            else if(spec.kind==NumericalTerm::NormalBoundarySource)
                load.AddBoundaryIntegrator(new mfem::VectorFEBoundaryFluxLFIntegrator(coefficient),marker(true));
            else if(auto* q=dynamic_cast<mfem::QuadratureFunctionCoefficient*>(&coefficient))load.AddDomainIntegrator(new mfem::QuadratureLFIntegrator(*q),marker(false));
            else load.AddDomainIntegrator(new mfem::DomainLFIntegrator(coefficient),marker(false));
            if(assembly_=="partial")load.UseFastAssembly(true);
            if(layout_.localAlgebra()){load.Assemble();n.load=&n.storage->ownVector(std::make_unique<mfem::Vector>(load));}
            else n.load=&n.storage->assembleLoad(load,runtime_.memoryType());remember();return;
        }
        if(!trial)throw std::runtime_error("Bilinear contribution needs a trial field: "+spec.name);
        if(trial->space().GetMesh()!=test.space().GetMesh())throw std::runtime_error("Bilinear contribution requires a common mesh");
        const bool equal_scalar_spaces=spec.kind==NumericalTerm::Mass &&
            test.descriptor().family==trial->descriptor().family && test.descriptor().order==trial->descriptor().order &&
            test.space().GetTrueVSize()==trial->space().GetTrueVSize();
        if(spec.test_field==spec.trial_field || equal_scalar_spaces) {
            auto& form=n.storage->bilinear(test,assembly_);n.form=&form;
            mfem::BilinearFormIntegrator* integrator=nullptr;
            switch(spec.kind) {
                case NumericalTerm::Diffusion:integrator=new mfem::DiffusionIntegrator(coefficient);break;
                case NumericalTerm::Mass:case NumericalTerm::BoundaryMass:integrator=new mfem::MassIntegrator(coefficient);break;
                case NumericalTerm::Convection:if(!spec.vector_coefficient)throw std::runtime_error("Convection requires velocity");integrator=new mfem::ConvectionIntegrator(*spec.vector_coefficient);break;
                case NumericalTerm::TestConvection:if(!spec.vector_coefficient)throw std::runtime_error("Test convection requires velocity");integrator=new mfem::ConservativeConvectionIntegrator(*spec.vector_coefficient,-1);break;
                case NumericalTerm::TensorDiffusion:if(!spec.matrix_coefficient)throw std::runtime_error("Tensor diffusion requires a tensor");integrator=new mfem::DiffusionIntegrator(*spec.matrix_coefficient);break;
                case NumericalTerm::VectorMass:integrator=new mfem::VectorFEMassIntegrator(coefficient);break;
                default:throw std::runtime_error("Unsupported square numerical template in "+spec.name);
            }
            if(spec.kind==NumericalTerm::BoundaryMass)form.AddBoundaryIntegrator(integrator,marker(true));
            else form.AddDomainIntegrator(integrator,marker(false));
            n.op=&n.storage->assemble(form);
            if(!layout_.localAlgebra() && !test.isParallel() && test.space().GetConformingProlongation())n.op=&n.storage->systemMatrix(form,{});
        } else {
            if(spec.kind==NumericalTerm::Mass && assembly_=="partial") {
                n.op=&n.storage->ownOperator(std::make_unique<ScalarMixedMassOperator>(*trial,test,coefficient,spec.attributes));
                if(spec.transpose)n.op=&n.storage->ownOperator(std::make_unique<mfem::TransposeOperator>(n.op));
                remember();return;
            }
            auto& form=n.storage->mixed(*trial,test,assembly_);n.mixed=&form;
            if(spec.kind==NumericalTerm::Divergence)form.AddDomainIntegrator(new RtL2DivergenceIntegrator(),marker(false));
            else if(spec.kind==NumericalTerm::Mass)form.AddDomainIntegrator(new mfem::MixedScalarMassIntegrator(coefficient),marker(false));
            else throw std::runtime_error("Unsupported rectangular numerical template in "+spec.name);
            form.Assemble();if(assembly_=="full")form.Finalize();
            n.op=layout_.localAlgebra()?static_cast<mfem::Operator*>(&form.SpMat()):&n.storage->rectangularSystemMatrix(form,{},{});
        }
        if(spec.transpose)n.op=&n.storage->ownOperator(std::make_unique<mfem::TransposeOperator>(n.op));
        remember();
    }

std::string DiscretePlan::Impl::nativeKey(const Native& n)const {
        const auto& spec=n.spec;const auto& field=registry_.get(spec.test_field);const auto& space=field.space();
        std::ostringstream out;out<<std::setprecision(17)<<space.GetMesh()<<':'<<space.FEColl()->Name()<<':'<<space.GetVDim()<<':'<<space.GetVSize()<<':'<<space.GetTrueVSize()<<':'<<space.GetSequence()<<':'<<space.GetMesh()->GetNodesSequence()<<':'<<assembly_<<':'<<layout_.localAlgebra()<<':'<<static_cast<int>(spec.kind)<<':'<<spec.transpose;
        if(!spec.trial_field.empty()){const auto& trial=registry_.get(spec.trial_field).space();out<<':'<<trial.FEColl()->Name()<<':'<<trial.GetVSize()<<':'<<trial.GetTrueVSize();}
        if(!spec.attribute_values.empty()){out<<":attributes";for(double v:spec.attribute_values)out<<':'<<v;}
        else if(!spec.coefficient)out<<":constant=1";
        else if(typeid(*spec.coefficient)==typeid(mfem::ConstantCoefficient))out<<":constant="<<static_cast<const mfem::ConstantCoefficient&>(*spec.coefficient).constant;
        else out<<":coefficient="<<spec.coefficient.get();
        out<<":matrix="<<spec.matrix_coefficient.get()<<":vector="<<spec.vector_coefficient.get();for(int a:spec.attributes)out<<":region="<<a;return out.str();
    }

void DiscretePlan::Impl::compileStaticGroups() {
        // Experimental opt-outs are for controlled ablations, never YAML physics.
        if(std::getenv("NEXUS_DISABLE_NATIVE_FUSION"))return;
        std::map<std::pair<int,double>,std::vector<int>> groups;
        for(int i=0;i<static_cast<int>(native_.size());++i) {
            const auto& n=native_[i];const auto& s=n.spec;
            if(n.storage||n.row!=n.column||s.test_field!=s.trial_field||s.transpose||s.time_derivative||s.time_dependent||s.refresh_on_snapshot||s.revision)continue;
            if((s.kind!=NumericalTerm::Mass&&s.kind!=NumericalTerm::Diffusion)||fields_[n.row]->descriptor().family!="H1")continue;
            groups[{n.row,s.scale}].push_back(i);
        }
        for(const auto& group:groups) {
            const auto& members=group.second;if(members.size()<2)continue;
            std::ostringstream signature;for(int i:members){const auto key=nativeKey(native_[i]);signature<<key.size()<<':'<<key;}
            const auto key=signature.str();auto& entry=cache_->combined_entries[key];auto storage=entry.storage.lock();
            if(!storage) {
                PerformanceContext context(identity_);PerformanceScope measured("equation.assembly");AccumulatedTimer timer(assembly_seconds_);
                storage=std::make_shared<AssemblyResult>(fields_);auto& field=*fields_[group.first.first];auto& form=storage->bilinear(field,assembly_);
                entry.coefficients.clear();
                for(int i:members) {
                    auto& s=native_[i].spec;
                    if(!s.attribute_values.empty()){auto c=std::make_shared<mfem::PWConstCoefficient>(s.attribute_values.size());mfem::Vector values(s.attribute_values.size());std::copy(s.attribute_values.begin(),s.attribute_values.end(),values.HostWrite());c->UpdateConstants(values);s.coefficient=std::move(c);}
                    if(!s.coefficient)s.coefficient=std::make_shared<mfem::ConstantCoefficient>(1.);
                    entry.coefficients.push_back(s.coefficient);
                    auto& attrs=field.space().GetMesh()->attributes;mfem::Array<int> marker(attrs.Size()?attrs.Max():0);marker=s.attributes.empty()?1:0;
                    for(int a:s.attributes){if(a<=0||a>marker.Size())throw std::runtime_error("Invalid contribution attribute in "+s.name);marker[a-1]=1;}
                    auto* integrator=s.kind==NumericalTerm::Mass?static_cast<mfem::BilinearFormIntegrator*>(new mfem::MassIntegrator(*s.coefficient)):new mfem::DiffusionIntegrator(*s.coefficient);
                    form.AddDomainIntegrator(integrator,storage->marker(std::move(marker)));
                }
                entry.op=&storage->assemble(form);entry.form=&form;
                if(!layout_.localAlgebra()&&!field.isParallel()&&field.space().GetConformingProlongation())entry.op=&storage->systemMatrix(form,{});
                entry.storage=storage;calls_["native_cache_misses"]+=members.size();++calls_["native_fused_builds"];
            }else calls_["native_cache_hits"]+=members.size();
            for(std::size_t j=0;j<members.size();++j) {
                auto& n=native_[members[j]];n.storage=storage;n.op=entry.op;n.form=entry.form;n.spec.coefficient=entry.coefficients[j];n.execute=j==0;n.fused=true;
            }
            pc_.dirty=true;++calls_["native_fused_groups"];
        }
    }
} // namespace Nexus
