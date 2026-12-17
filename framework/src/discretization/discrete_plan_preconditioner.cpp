#include "discrete_plan_impl.hpp"
#include "nexus/solver/local_ilu.hpp"

namespace Nexus {
class ElementTangentIntegrator final:public mfem::BilinearFormIntegrator {
public:
    explicit ElementTangentIntegrator(std::vector<mfem::DenseMatrix> values):values_(std::move(values)){}
    void AssembleElementMatrix(const mfem::FiniteElement&,mfem::ElementTransformation& tr,mfem::DenseMatrix& result)override{result=values_.at(tr.ElementNo);}
private:std::vector<mfem::DenseMatrix> values_;
};
class GaugeCorrectedSolver final:public mfem::Solver {
public:
    GaugeCorrectedSolver(mfem::Solver& approximation,const mfem::Vector& constant,
        const mfem::Vector& weights,RuntimeContext& runtime,bool parallel,bool pin_local)
        :mfem::Solver(approximation.Height()),approximation_(approximation),constant_(constant),weights_(weights),runtime_(runtime),parallel_(parallel) {
        projected_.UseDevice(true);constant_.UseDevice(true);weights_.UseDevice(true);
        squared_=sum(constant_*constant_);volume_=sum(weights_*constant_);
        if(!(squared_>0)||!(volume_>0))throw std::runtime_error("Invalid constant-nullspace gauge");
        if(pin_local)pin_.Append(0);
    }
    void SetOperator(const mfem::Operator&)override{}
    void Mult(const mfem::Vector& rhs,mfem::Vector& result)const override {
        const double mode=sum(constant_*rhs)/squared_;projected_=rhs;projected_.Add(-mode,constant_);
        if(pin_.Size())projected_.SetSubVector(pin_,0.0);
        result.SetSize(rhs.Size());result.UseDevice(true);approximation_.Mult(projected_,result);
        const double gauge=sum(weights_*result)/volume_;result.Add(mode-gauge,constant_);
    }
private:
    double sum(double value)const{return parallel_?runtime_.sum(value):value;}
    mfem::Solver& approximation_;const mfem::Vector& constant_;const mfem::Vector& weights_;
    RuntimeContext& runtime_;bool parallel_;double squared_,volume_;mfem::Array<int> pin_;mutable mfem::Vector projected_;
};

void DiscretePlan::auditLinearization(const mfem::Vector& base,mfem::Solver* pc) {
    auto& p=*impl_;if(!p.pc_.audit_form||!p.pc_.audit_approximate)throw std::runtime_error("Linearization audit needs one preconditioned field");
    mfem::Vector diagonal(base.Size());p.pc_.audit_form->AssembleDiagonal(diagonal);diagonal.SetSubVector(p.essential_,1.0);
    writeLinearizationAudit(*this,base,p.essential_,pc,*p.pc_.audit_approximate,diagonal,p.fields_.front()->isParallel()?p.runtime_.communicator():MPI_COMM_SELF);
}

mfem::Solver* DiscretePlan::acquirePreconditioner(const mfem::Array<int>& essential,bool allow_reuse,bool& rebuilt) {
    auto& p=*impl_;
    if(p.solver_.preconditioner=="none"){rebuilt=true;return nullptr;}
    for(const auto& n:p.native_)if(!n.storage)throw std::runtime_error("Restored/deferred preconditioner requires snapshotExternal");
    if(allow_reuse&&p.nonlinear_pc_reuse_solves_>1&&p.definition_.reuse_preconditioner&&
       p.pc_.op&&!p.pc_.dirty&&p.pc_.reuse_solves_remaining>0) {
        --p.pc_.reuse_solves_remaining;
        ++p.pc_.hits;
        ++p.calls_["preconditioner_refresh"];
        rebuilt=false;
        return p.pc_.op.get();
    }
    rebuilt=true;
    return refreshPreconditioner(essential);
}

mfem::Solver* DiscretePlan::refreshPreconditioner(const mfem::Array<int>&) {
    ++impl_->calls_["preconditioner_refresh"];PerformanceContext context(impl_->identity_);PerformanceScope measured("preconditioner_refresh");
    auto& p=*impl_;if(p.solver_.preconditioner=="none")return nullptr;
    const bool exact_local=p.solver_.preconditioner=="local_ilu";
    if(exact_local && (!p.layout_.parallel()||!p.structured_.empty()))throw std::runtime_error("local_ilu requires parallel local/native equations without structured blocks");
    for(const auto& n:p.native_)if(!n.storage)throw std::runtime_error("Restored/deferred preconditioner requires snapshotExternal");
    if(p.definition_.reuse_preconditioner&&p.pc_.op&&!p.pc_.dirty&&p.local_.empty()){++p.pc_.hits;return p.pc_.op.get();}
    PerformanceScope profile("equation.preconditioner_build");
    const auto started=std::chrono::steady_clock::now();++p.pc_.builds;
    p.pc_.probe_metrics.clear();
    p.pc_.clear();
    p.pc_.storage=std::make_unique<AssemblyResult>(p.fields_);
    p.pc_.op=std::make_unique<mfem::BlockDiagonalPreconditioner>(p.layout_.algebraOffsets());
    std::vector<mfem::BilinearForm*> diagonal_forms(p.layout_.blocks(),nullptr);
    std::vector<mfem::Operator*> diagonal_operators(p.layout_.blocks(),nullptr);
    std::vector<std::vector<mfem::Coefficient*>> vector_mass_coefficients(p.layout_.blocks());
    std::map<mfem::Coefficient*,const mfem::IntegrationRule*> coefficient_rules;
    std::map<std::string,std::tuple<mfem::BilinearForm*,mfem::Operator*,mfem::Solver*>> shared_diagonals;
    std::vector<int> saddle_roles(p.layout_.blocks(),0);
    std::vector<bool> saddle_primary(p.layout_.blocks(),false),saddle_amg(p.layout_.blocks(),false),skip_smoother(p.layout_.blocks(),false);
    for(const auto& s:p.definition_.saddle_blocks){++saddle_roles[p.index(s.primary_field)];++saddle_roles[p.index(s.multiplier_field)];}
    if(exact_local)for(const auto& s:p.definition_.saddle_blocks) {
        const int primary=p.index(s.primary_field),multiplier=p.index(s.multiplier_field);
        if(p.fields_[primary]->descriptor().family!="RT"||p.fields_[multiplier]->descriptor().family!="L2"||saddle_roles[primary]!=1||saddle_roles[multiplier]!=1)
            throw std::runtime_error("local_ilu saddle blocks require disjoint RT/L2 mass-divergence pairs");
    }
    if(exact_local||!std::getenv("NEXUS_DISABLE_SADDLE_PRUNING"))for(const auto& s:p.definition_.saddle_blocks) {
        const int primary=p.index(s.primary_field),multiplier=p.index(s.multiplier_field);
        bool mass_only=p.fields_[primary]->descriptor().family=="RT";
        for(const auto& n:p.native_)if(n.op&&n.spec.preconditioning&&n.row==primary&&n.column==primary&&n.spec.kind!=NumericalTerm::VectorMass)mass_only=false;
        if(exact_local) {
            for(const auto& l:p.local_)if(l.binding->row==primary) {
                for(const auto& test:l.binding->spec.tests)if(test.channel!=EvaluationChannel::Value)mass_only=false;
                for(const auto& read:l.binding->spec.reads)if(read.field==p.fields_[primary]->descriptor().name&&read.level==StateLevel::Current&&read.channel!=EvaluationChannel::Value)mass_only=false;
            }
            if(!mass_only)throw std::runtime_error("local_ilu saddle primary requires a mass-only RT diagonal");
        }
        if(saddle_roles[primary]!=1||saddle_roles[multiplier]!=1||!mass_only)continue;
        saddle_primary[primary]=true;skip_smoother[primary]=skip_smoother[multiplier]=true;
        saddle_amg[primary]=exact_local||(p.assembly_=="full"&&p.fields_[primary]->isParallel()&&p.solver_.preconditioner!="mass_schur_chebyshev")||p.solver_.preconditioner=="mass_schur_amg";
    }
    for(int field=0;field<p.layout_.blocks();++field) {
        if(skip_smoother[field]&&!saddle_primary[field])continue;
        auto& f=*p.fields_[field];const bool block_recipe=p.definition_.repeated_diagonal||p.solver_.preconditioner=="block_diagonal";
        bool elliptic=false;
        for(const auto& n:p.native_)if(n.row==field&&n.column==field&&n.spec.preconditioning&&(n.spec.kind==NumericalTerm::Diffusion||n.spec.kind==NumericalTerm::TensorDiffusion))elliptic=true;
        for(const auto& l:p.local_)if(l.binding->row==field)for(const auto& r:l.binding->spec.reads)if(r.field==f.descriptor().name&&r.channel==EvaluationChannel::Gradient&&r.level==StateLevel::Current)elliptic=true;
        const bool portable_scalar_amg=p.solver_.preconditioner=="mass_schur_amg"&&elliptic;
        if(portable_scalar_amg&&!f.isParallel())throw std::runtime_error("mass_schur_amg requires parallel elliptic fields");
        const auto pc_level=exact_local||portable_scalar_amg?std::string("full"):saddle_amg[field]||(block_recipe&&f.isParallel()&&elliptic)?std::string("full"):p.assembly_;
        std::ostringstream recipe;recipe<<std::setprecision(17)<<p.time_scale_<<':'<<pc_level;
        for(const auto& n:p.native_)if(n.op&&n.spec.preconditioning&&n.row==field&&n.column==field)recipe<<'|'<<p.nativeKey(n)<<':'<<n.spec.scale;
        for(int d:p.essential_)if(d>=p.layout_.algebraOffsets()[field]&&d<p.layout_.algebraOffsets()[field+1])recipe<<":essential="<<d-p.layout_.algebraOffsets()[field];
        if(p.definition_.repeated_diagonal && p.local_.empty()){auto found=shared_diagonals.find(recipe.str());if(found!=shared_diagonals.end()) {
            diagonal_forms[field]=std::get<0>(found->second);diagonal_operators[field]=std::get<1>(found->second);p.pc_.op->SetDiagonalBlock(field,std::get<2>(found->second));continue;
        }}
        mfem::BilinearForm* reused_form=nullptr;mfem::Operator* reused_op=nullptr;
        if(!std::getenv("NEXUS_DISABLE_PC_FORM_REUSE")&&pc_level==p.assembly_&&!skip_smoother[field]) {
            bool eligible=true;int count=0,executions=0;
            for(const auto& n:p.native_)if(n.op&&n.row==field&&n.column==field) {
                // The existing native PC approximation integrates volume
                // coefficients over the whole domain. A restricted execution
                // form is therefore not the same PC recipe.
                if(!n.spec.preconditioning||!n.spec.attributes.empty()||n.spec.scale!=1.||n.spec.time_derivative||n.spec.time_dependent||n.spec.refresh_on_snapshot||n.spec.revision||!n.form||n.spec.transpose){eligible=false;break;}
                if(reused_form&&reused_form!=n.form){eligible=false;break;}
                reused_form=n.form;reused_op=n.op;++count;if(n.execute)++executions;
            }
            for(const auto& l:p.local_)if(l.binding->row==field)eligible=false;
            if(!eligible||count<2||executions!=1){reused_form=nullptr;reused_op=nullptr;}
        }
        auto& form=reused_form?*reused_form:p.pc_.storage->bilinear(f,pc_level);bool any=reused_form;
        if(reused_form)++p.calls_["pc_native_form_reuse"];
        for(const auto& n:p.native_)if(!reused_form && n.op && n.spec.preconditioning && n.row==field && n.column==field) {
            const double scale=n.spec.scale*(n.spec.time_derivative?p.time_scale_:1.0);if(scale==0.0)continue;
            auto& c=p.pc_.storage->coefficient(std::make_unique<mfem::ProductCoefficient>(scale,*n.spec.coefficient));
            if(n.spec.kind==NumericalTerm::Diffusion)form.AddDomainIntegrator(new mfem::DiffusionIntegrator(c));
            else if(n.spec.kind==NumericalTerm::TensorDiffusion){auto tensor=std::make_unique<mfem::ScalarMatrixProductCoefficient>(scale,*n.spec.matrix_coefficient);auto* raw=tensor.get();p.pc_.matrix_coefficients.push_back(std::move(tensor));form.AddDomainIntegrator(new mfem::DiffusionIntegrator(*raw));}
            else if(n.spec.kind==NumericalTerm::VectorMass){form.AddDomainIntegrator(new mfem::VectorFEMassIntegrator(c));vector_mass_coefficients[field].push_back(&c);}
            else if(n.spec.kind==NumericalTerm::Mass)form.AddDomainIntegrator(new mfem::MassIntegrator(c));
            else if(n.spec.kind==NumericalTerm::BoundaryMass){auto& marker=p.pc_.storage->marker(boundaryMarker(*f.space().GetMesh(),n.spec.attributes));form.AddBoundaryIntegrator(new mfem::MassIntegrator(c),marker);}
            else continue;any=true;
        }
        if(exact_local) {
            const int ne=f.space().GetNE(),nd=f.space().GetTypicalFE()->GetDof();
            std::vector<mfem::DenseMatrix> elements;elements.reserve(ne);
            for(int e=0;e<ne;++e){elements.emplace_back(nd);elements.back()=0.;}
            bool local_found=false;
            for(auto& l:p.local_)if(l.binding->row==field) {
                const auto matrices=p.localElementMatrices(l,field);
                for(int e=0;e<static_cast<int>(matrices.size());++e)elements.at(l.binding->test->volumeElement(e))+=matrices[e];
                local_found=true;
            }
            for(auto& st:p.stabilized_)if(st.row==field) {
                const auto matrices=p.stabilizationElementMatrices(st,field);
                for(int e=0;e<ne;++e)elements[e]+=matrices[e];
                local_found=true;
            }
            if(local_found){form.AddDomainIntegrator(new ElementTangentIntegrator(std::move(elements)));any=true;}
        }
        // Extract only same-channel derivatives as a lagged elliptic/mass
        // approximation. Cross derivatives remain in the REAL tangent.
        for(auto& l:p.local_)if(!exact_local && l.binding->row==field && !l.binding->spec.boundary) {
            const auto& rule=*l.binding->rule;
            const int np=l.binding->test->points();mfem::Vector diffusion(np),mass(np);diffusion=0.0;mass=0.0;
            int gradient_count=0,value_count=0;
            for(int c=0;c<static_cast<int>(l.binding->spec.reads.size());++c) {
                const auto& read=l.binding->spec.reads[c];if(read.field!=f.descriptor().name || read.level!=StateLevel::Current)continue;
                for(int t=0;t<static_cast<int>(l.binding->spec.tests.size());++t) {
                    const auto test=l.binding->spec.tests[t];if(read.channel!=test.channel || read.component!=test.component)continue;
                    p.ownDirection(l);l.state.direction.SetSize(l.state.base_input.Size());l.state.direction.UseDevice(true);l.state.direction=0.0;
                    auto* d=l.state.direction.ReadWrite();mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){d[c*np+q]=1.0;});
                p.localDirection(l);
                    auto* target=read.channel==EvaluationChannel::Gradient?diffusion.ReadWrite():mass.ReadWrite();
                    const auto* source=l.state.output.Read();mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){target[q]+=source[t*np+q];});
                    if(read.channel==EvaluationChannel::Gradient)++gradient_count;else if(read.channel==EvaluationChannel::Value)++value_count;
                }
            }
            auto add=[&](mfem::Vector& values,bool grad,int count) {
                if(!count)return;values/=count;
                p.pc_.spaces.push_back(std::make_unique<mfem::QuadratureSpace>(*f.space().GetMesh(),rule));
                p.pc_.data.push_back(std::make_unique<mfem::QuadratureFunction>(*p.pc_.spaces.back()));
                static_cast<mfem::Vector&>(*p.pc_.data.back())=values;
                auto& c=p.pc_.storage->coefficient(std::make_unique<mfem::QuadratureFunctionCoefficient>(*p.pc_.data.back()));
                if(grad)form.AddDomainIntegrator(new mfem::DiffusionIntegrator(c,&rule));
                else if(f.descriptor().family=="RT"){auto* integrator=new mfem::VectorFEMassIntegrator(c);integrator->SetIntRule(&rule);form.AddDomainIntegrator(integrator);vector_mass_coefficients[field].push_back(&c);coefficient_rules[&c]=&rule;}
                else form.AddDomainIntegrator(new mfem::MassIntegrator(c,&rule));any=true;
            };
            add(diffusion,true,gradient_count);add(mass,false,value_count);
        }
        if(!any)continue;
        if(saddle_amg[field]) {
            // FormSystemMatrix below builds the final constrained parallel
            // matrix. ParallelAssemble here would allocate a second unused CSR.
            form.Assemble();form.Finalize();diagonal_forms[field]=&form;
            ++p.calls_["pc_saddle_smoother_skipped"];
            ++p.calls_["pc_saddle_parallel_copy_skipped"];
            continue;
        }
        auto* raw=reused_form?reused_op:&p.pc_.storage->assemble(form);
        if(!p.layout_.localAlgebra()&&!f.isParallel()&&f.space().GetConformingProlongation())raw=&p.pc_.storage->systemMatrix(form,{});
        if(p.diagnostic_probes_&&pc_level=="partial") {
            mfem::Vector diagonal(f.space().GetTrueVSize());form.AssembleDiagonal(diagonal);const auto* data=diagonal.HostRead();
            const auto min_key="diagnostic_pa_diagonal_min",max_key="diagnostic_pa_diagonal_max";
            double low=p.pc_.probe_metrics.count(min_key)?p.pc_.probe_metrics[min_key]:std::numeric_limits<double>::infinity();
            double high=p.pc_.probe_metrics.count(max_key)?p.pc_.probe_metrics[max_key]:-std::numeric_limits<double>::infinity();
            double nonpositive=p.pc_.probe_metrics["diagnostic_pa_diagonal_nonpositive"],nonfinite=p.pc_.probe_metrics["diagnostic_pa_diagonal_nonfinite"];
            for(int i=0;i<diagonal.Size();++i){low=std::min(low,data[i]);high=std::max(high,data[i]);if(!std::isfinite(data[i]))++nonfinite;else if(data[i]<=0)++nonpositive;}
            p.pc_.probe_metrics[min_key]=p.runtime_.min(low);p.pc_.probe_metrics[max_key]=p.runtime_.max(high);
            p.pc_.probe_metrics["diagnostic_pa_diagonal_nonpositive"]=p.runtime_.sum(nonpositive);p.pc_.probe_metrics["diagnostic_pa_diagonal_nonfinite"]=p.runtime_.sum(nonfinite);
        }
        diagonal_forms[field]=&form;diagonal_operators[field]=raw;
        if(skip_smoother[field]){++p.calls_["pc_saddle_smoother_skipped"];continue;}
        if(p.layout_.blocks()==1){p.pc_.audit_approximate=raw;p.pc_.audit_form=&form;}
        mfem::Array<int> essential;
        for(int d:p.essential_)if(d>=p.layout_.algebraOffsets()[field] && d<p.layout_.algebraOffsets()[field+1])
            essential.Append(d-p.layout_.algebraOffsets()[field]);
        mfem::Solver* smoother=nullptr;
        if(exact_local) {
            auto& op=p.pc_.storage->systemMatrix(form,essential);
            auto ilu=std::make_unique<LocalILU>(p.solver_.local_ilu,
                dynamic_cast<mfem::HypreParMatrix&>(op),p.identity_+"."+f.descriptor().name);
            smoother=&p.pc_.storage->ownPreconditioner(std::move(ilu));
        } else if(portable_scalar_amg) {
            auto& op=dynamic_cast<mfem::HypreParMatrix&>(p.pc_.storage->systemMatrix(form,essential));
            smoother=&p.pc_.storage->ownPreconditioner(HypreCompatibility::createBoomerAmg(op,true));
            p.pc_.name="lagged_diffusion_amg_portable";
        } else if(f.isParallel()&&!elliptic&&p.solver_.preconditioner!="chebyshev") {
            auto& diagonal=p.pc_.storage->ownVector(std::make_unique<mfem::Vector>(f.space().GetTrueVSize()));
            if(auto* matrix=dynamic_cast<mfem::HypreParMatrix*>(raw))matrix->GetDiag(diagonal);else form.AssembleDiagonal(diagonal);
            diagonal.SetSubVector(essential,1.0);auto& owned=p.pc_.storage->marker(std::move(essential));
            smoother=&p.pc_.storage->ownPreconditioner(std::make_unique<mfem::OperatorJacobiSmoother>(diagonal,owned));
        } else if(block_recipe) {
            auto* approximation=raw;
            if(f.isParallel()&&pc_level=="full")approximation=&p.pc_.storage->systemMatrix(form,essential);
            smoother=&p.pc_.storage->diagonalPreconditioner(form,*approximation,pc_level,f.isParallel());
        } else if(p.solver_.preconditioner=="chebyshev") {
            auto& op=p.pc_.storage->ownOperator(std::make_unique<mfem::ConstrainedOperator>(raw,essential));
            auto& diagonal=p.pc_.storage->ownVector(std::make_unique<mfem::Vector>(f.space().GetTrueVSize()));
            if(auto* matrix=dynamic_cast<mfem::HypreParMatrix*>(raw))matrix->GetDiag(diagonal);else form.AssembleDiagonal(diagonal);diagonal.SetSubVector(essential,1.0);
            auto& owned=p.pc_.storage->marker(std::move(essential));
            smoother=&p.pc_.storage->ownPreconditioner(std::make_unique<mfem::OperatorChebyshevSmoother>(op,diagonal,owned,p.solver_.chebyshev_order,
                f.isParallel()?p.runtime_.communicator():MPI_COMM_SELF));
        } else if(p.assembly_=="full" && f.isParallel()) {
            auto& op=p.pc_.storage->systemMatrix(form,essential);
            smoother=p.pc_.storage->scalarPreconditioner(form,op,essential,p.assembly_,true,false,"auto",p.solver_.print_level);
        } else if(p.layout_.localAlgebra()) {
            auto& diagonal=p.pc_.storage->ownVector(std::make_unique<mfem::Vector>());
            dynamic_cast<mfem::SparseMatrix&>(*raw).GetDiag(diagonal);
            auto& owned=p.pc_.storage->marker(std::move(essential));
            smoother=&p.pc_.storage->ownPreconditioner(std::make_unique<mfem::OperatorJacobiSmoother>(diagonal,owned));
        } else {
            auto& owned=p.pc_.storage->marker(std::move(essential));
            smoother=&p.pc_.storage->ownPreconditioner(std::make_unique<mfem::OperatorJacobiSmoother>(form,owned));
        }
        p.pc_.op->SetDiagonalBlock(field,smoother);
        shared_diagonals[recipe.str()]={&form,raw,smoother};
    }
    p.pc_.unique_diagonals=shared_diagonals.size();
    std::set<int> regularized_fields;
    for(const auto& saddle:p.definition_.saddle_blocks) {
        const int primary=p.index(saddle.primary_field),multiplier=p.index(saddle.multiplier_field);
        if(!diagonal_forms[primary])throw std::runtime_error("Saddle preconditioner requires a primary mass contribution");
        Impl::Native* divergence=nullptr;
        for(auto& n:p.native_)if(n.spec.kind==NumericalTerm::Divergence && !n.spec.transpose && n.row==multiplier && n.column==primary)divergence=&n;
        if(!divergence)throw std::runtime_error("Saddle preconditioner requires a divergence contribution");
        auto& field=*p.fields_[primary];auto& pressure=*p.fields_[multiplier];auto& mass=*diagonal_forms[primary];
        mfem::Array<int> essential;for(int d:p.essential_)if(d>=p.layout_.algebraOffsets()[primary]&&d<p.layout_.algebraOffsets()[primary+1])essential.Append(d-p.layout_.algebraOffsets()[primary]);
        const int primary_size=p.layout_.algebraOffsets()[primary+1]-p.layout_.algebraOffsets()[primary];
        const int multiplier_size=p.layout_.algebraOffsets()[multiplier+1]-p.layout_.algebraOffsets()[multiplier];
        mfem::Array<int> offsets({0,primary_size,primary_size+multiplier_size});
        const double scale=divergence->spec.scale;
        PressureCapability capability{p.identity_+".saddle."+field.descriptor().name,"mass_inverse_schur",false,false,true};
        std::unique_ptr<PressurePreconditioner> pc;
        const bool amg=exact_local||(p.assembly_=="full"&&field.isParallel()&&p.solver_.preconditioner!="mass_schur_chebyshev") || p.solver_.preconditioner=="mass_schur_amg";
        if(amg) {
            if(!field.isParallel() || (p.assembly_=="partial" && p.solver_.type!="fgmres"))
                throw std::runtime_error("PA assembled Schur-AMG requires parallel spaces and FGMRES");
            auto& full_mass=saddle_amg[primary]?mass:p.pc_.storage->bilinear(field,"full");
            if(!saddle_amg[primary]) {
                for(auto* c:vector_mass_coefficients[primary]){auto* integrator=new mfem::VectorFEMassIntegrator(*c);if(coefficient_rules.count(c))integrator->SetIntRule(coefficient_rules.at(c));full_mass.AddDomainIntegrator(integrator);}
                p.pc_.storage->assemble(full_mass);
            }else ++p.calls_["pc_saddle_mass_reuse"];
            auto& M=dynamic_cast<mfem::HypreParMatrix&>(p.pc_.storage->systemMatrix(full_mass,essential));
            auto& full_div=p.pc_.storage->mixed(field,pressure,"full");full_div.AddDomainIntegrator(new RtL2DivergenceIntegrator());full_div.Assemble();full_div.Finalize();
            auto& B=dynamic_cast<mfem::HypreParMatrix&>(p.pc_.storage->rectangularSystemMatrix(full_div,essential,{}));
            mfem::Vector diagonal;M.GetDiag(diagonal);
            auto Bt=std::unique_ptr<mfem::HypreParMatrix>(B.Transpose());Bt->InvScaleRows(diagonal);
            auto S=std::unique_ptr<mfem::HypreParMatrix>(mfem::ParMult(&B,Bt.get()));*S*=scale*scale;
            auto& schur=dynamic_cast<mfem::HypreParMatrix&>(p.pc_.storage->ownOperator(std::move(S)));
            const bool has_gauge=std::any_of(p.gauges_.begin(),p.gauges_.end(),[&](const auto& g){return g.field==multiplier;});
            if(has_gauge) {
                mfem::Array<int> pin;if(pressure.parSpace().GetMyTDofOffset()==0&&multiplier_size>0)pin.Append(0);
                std::unique_ptr<mfem::HypreParMatrix> eliminated(schur.EliminateRowsCols(pin));regularized_fields.insert(multiplier);
            }
            if(const char* audit=std::getenv("NEXUS_SADDLE_AUDIT_PREFIX")) {
                // Separate diagnostic runs only: matrix migration/printing is
                // deliberately excluded from unprofiled performance evidence.
                M.Print((std::string(audit)+".mass").c_str());
                schur.Print((std::string(audit)+".schur").c_str());
            }
            pc=PressureSolverService::createParallelFull(p.solver_,offsets,M,schur,capability);
        } else {
            mfem::Vector diagonal(primary_size),inverse,schur(multiplier_size);
            if(p.assembly_=="full"&&!field.isParallel())mass.SpMat().GetDiag(diagonal);else mass.AssembleDiagonal(diagonal);
            diagonal.SetSubVector(essential,1.0);
            PressureSolverService::invertDiagonal(diagonal,inverse);inverse.SetSubVector(essential,0.0);
            if(p.assembly_=="partial")divergence->mixed->AssembleDiagonal_ADAt(inverse,schur);
            else {
                const auto& B=divergence->mixed->SpMat();const auto* rows=B.ReadI();const auto* cols=B.ReadJ();const auto* data=B.ReadData();
                const auto* d=inverse.Read();auto* out=schur.Write();
                mfem::forall(schur.Size(),[=] MFEM_HOST_DEVICE(int i){double sum=0;for(int k=rows[i];k<rows[i+1];++k)sum+=data[k]*data[k]*d[cols[k]];out[i]=sum;});
            }
            schur*=scale*scale;
            pc=PressureSolverService::createDiagonal(p.solver_,offsets,*diagonal_operators[primary],diagonal,schur,field.isParallel(),capability);
        }
        auto& owned=p.pc_.storage->ownPressurePreconditioner(std::move(pc));
        p.pc_.op->SetDiagonalBlock(primary,&owned.op().GetDiagonalBlock(0));
        p.pc_.op->SetDiagonalBlock(multiplier,&owned.op().GetDiagonalBlock(1));
        p.pc_.name=owned.name();
        if(amg&&p.assembly_=="partial"&&!exact_local)p.pc_.name=p.solver_.preconditioner=="mass_schur_amg"?
            "pa_mass_jacobi_schur_amg_portable":"pa_hypre_diag_assembled_schur_amg";
    }
    for(const auto& gauge:p.gauges_) {
        auto& approximate=dynamic_cast<mfem::Solver&>(p.pc_.op->GetDiagonalBlock(gauge.field));
        const bool pin_local=regularized_fields.count(gauge.field)&&p.fields_[gauge.field]->parSpace().GetMyTDofOffset()==0&&gauge.constant.Size()>0;
        auto& corrected=p.pc_.storage->ownPreconditioner(std::make_unique<GaugeCorrectedSolver>(approximate,gauge.constant,gauge.weights,p.runtime_,p.layout_.parallel(),pin_local));
        p.pc_.op->SetDiagonalBlock(gauge.field,&corrected);
    }
    p.pc_.dirty=false;
    p.pc_.reuse_solves_remaining=std::max(0,p.nonlinear_pc_reuse_solves_-1);
    p.pc_.seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();return p.pc_.op.get();
}
} // namespace Nexus
