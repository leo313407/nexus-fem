#include "discrete_plan_impl.hpp"

namespace Nexus {
void DiscretePlan::Impl::compileStabilizations() {
    std::set<int> rows;
    for(const auto& spec:definition_.stabilizations) {
        StabilizedRow st;st.row=index(spec.field);
        auto& field=*fields_[st.row];auto& mesh=*field.space().GetMesh();
        st.dim=mesh.SpaceDimension();const int dim=st.dim;
        if(!rows.insert(st.row).second||field.descriptor().family!="H1"||
           mesh.Dimension()!=dim||dim<1||dim>3||static_cast<int>(spec.direction.size())!=dim||
           !(spec.strength>0.)||!std::isfinite(spec.strength))
            throw std::runtime_error("Invalid/duplicate scalar streamline stabilization: "+spec.field);
        const auto geometry=field.space().GetTypicalFE()->GetGeomType();
        if(geometry!=mfem::Geometry::SEGMENT&&geometry!=mfem::Geometry::SQUARE&&geometry!=mfem::Geometry::CUBE)
            throw std::runtime_error("Streamline residual requires tensor elements");
        double norm=0.;for(double d:spec.direction)norm+=d*d;norm=std::sqrt(norm);
        if(!std::isfinite(norm)||std::abs(norm-1.)>1.e-12)
            throw std::runtime_error("Streamline direction must be a finite unit vector");
        for(int i=0;i<static_cast<int>(local_.size());++i) {
            const auto& b=*local_[i].binding;if(b.row!=st.row||b.spec.boundary)continue;
            if(st.rule&&st.rule!=b.rule)throw std::runtime_error("Stabilized row requires a common volume quadrature rule");
            st.rule=b.rule;st.members.push_back(i);
            for(const auto& test:b.spec.tests)
                if(test.channel!=EvaluationChannel::Value&&test.channel!=EvaluationChannel::Gradient)
                    throw std::runtime_error("Stabilized row requires scalar value/gradient pairings");
        }
        if(!st.rule)throw std::runtime_error("Streamline stabilization requires local volume responses");
        for(const auto& n:native_)if(n.row==st.row&&n.spec.kind!=NumericalTerm::Source&&n.spec.kind!=NumericalTerm::BoundaryMass&&n.spec.kind!=NumericalTerm::BoundarySource&&n.spec.kind!=NumericalTerm::NormalBoundarySource)
            throw std::runtime_error("Stabilized row supports local volume responses and native scalar sources only");
        for(const auto& s:definition_.structured_contributions)
            if(std::find(s.fields.begin(),s.fields.end(),spec.field)!=s.fields.end())throw std::runtime_error("Structured response in stabilized row is unsupported");
        std::vector<TestChannel> channels;
        for(int d=0;d<dim;++d)channels.push_back({EvaluationChannel::Gradient,d});
        // Gradient demand must be present before sharing the H1 geometry view.
        const auto key=std::make_pair(&field.space(),st.rule);
        if(!gradient_demands_[key]) {
            gradient_demands_[key]=true;
            h1_data_.erase(key);
        }
        st.test=basis(field,*st.rule,channels);
        const int nq=st.rule->GetNPoints(),np=st.test->points();
        std::vector<std::vector<double>> nodes(dim);
        auto coord=[](const mfem::IntegrationPoint& ip,int d){return d==0?ip.x:d==1?ip.y:ip.z;};
        for(int d=0;d<dim;++d) {
            for(int q=0;q<nq;++q)nodes[d].push_back(coord(st.rule->IntPoint(q),d));
            auto& x=nodes[d];std::sort(x.begin(),x.end());
            x.erase(std::unique(x.begin(),x.end(),[](double a,double b){return std::abs(a-b)<1.e-13;}),x.end());
        }
        int tensor_points=1;for(const auto& x:nodes)tensor_points*=x.size();
        if(tensor_points!=nq)throw std::runtime_error("Streamline quadrature is not a tensor product");
        std::vector<mfem::DenseMatrix> derivative;
        for(const auto& x:nodes) {
            const int n=x.size();mfem::Vector w(n);w=1.;
            for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j)w[i]/=x[i]-x[j];
            derivative.emplace_back(n);auto& D=derivative.back();D=0.;
            for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j){D(i,j)=w[j]/(w[i]*(x[i]-x[j]));D(i,i)-=D(i,j);}
        }
        st.derivative.SetSize(np*nq*dim);st.streamline.SetSize(np*dim);
        auto* D=st.derivative.HostWrite();auto* tau=st.streamline.HostWrite();
        for(int e=0;e<mesh.GetNE();++e)for(int q=0;q<nq;++q) {
            auto* tr=mesh.GetElementTransformation(e);const auto& ip=st.rule->IntPoint(q);tr->SetIntPoint(&ip);
            const auto& inverse=tr->InverseJacobian();double inverse_length=0.;
            for(int a=0;a<dim;++a){double value=0.;for(int d=0;d<dim;++d)value+=inverse(a,d)*spec.direction[d];inverse_length+=value*value;}
            const double length=1./std::sqrt(inverse_length);const int point=e*nq+q;
            for(int d=0;d<dim;++d) {
                tau[d*np+point]=spec.strength*length*spec.direction[d];
                for(int j=0;j<nq;++j) {
                    const auto& jp=st.rule->IntPoint(j);double value=0.;
                    for(int a=0;a<dim;++a) {
                        bool same=true;for(int b=0;b<dim;++b)if(a!=b&&std::abs(coord(ip,b)-coord(jp,b))>1.e-13)same=false;
                        if(!same)continue;
                        const auto& x=nodes[a];
                        const auto iq=std::min_element(x.begin(),x.end(),[&](double u,double v){return std::abs(u-coord(ip,a))<std::abs(v-coord(ip,a));})-x.begin();
                        const auto ij=std::min_element(x.begin(),x.end(),[&](double u,double v){return std::abs(u-coord(jp,a))<std::abs(v-coord(jp,a));})-x.begin();
                        value+=inverse(a,d)*derivative[a](iq,ij);
                    }
                    D[(point*dim+d)*nq+j]=value;
                }
            }
        }
        st.derivative.UseDevice(true);st.streamline.UseDevice(true);
        stabilized_.push_back(std::move(st));
    }
}

void DiscretePlan::Impl::stabilizationOutput(StabilizedRow& st,bool direction) {
    const int np=st.test->points(),nq=st.test->pointsPerElement(),dim=st.dim;
    st.value.SetSize(np);st.flux.SetSize(np*dim);st.output.SetSize(np*dim);
    st.value.UseDevice(true);st.flux.UseDevice(true);st.output.UseDevice(true);st.value=0.;st.flux=0.;
    for(int member:st.members) {
        const auto& l=local_[member];const auto* data=l.state.output.Read();
        for(int c=0;c<static_cast<int>(l.binding->spec.tests.size());++c) {
            const auto test=l.binding->spec.tests[c];const int component=test.component;
            auto* dest=test.channel==EvaluationChannel::Value?st.value.ReadWrite():st.flux.ReadWrite()+component*np;
            mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){dest[q]+=data[c*np+q];});
        }
    }
    if(!direction) {
        // Native sources are prescribed coefficients. Evaluate them at the
        // same quadrature nodes, with their actual current time/region data.
        st.source.SetSize(np);st.source=0.;auto* source=st.source.HostReadWrite();
        auto& mesh=*st.test->space().GetMesh();
        for(const auto& n:native_)if(n.row==st.row&&n.spec.kind==NumericalTerm::Source) {
            for(int e=0;e<mesh.GetNE();++e) {
                if(!n.spec.attributes.empty()&&std::find(n.spec.attributes.begin(),n.spec.attributes.end(),mesh.GetAttribute(e))==n.spec.attributes.end())continue;
                auto* tr=mesh.GetElementTransformation(e);
                for(int q=0;q<nq;++q){const auto& ip=st.rule->IntPoint(q);tr->SetIntPoint(&ip);source[e*nq+q]-=n.spec.scale*n.spec.coefficient->Eval(*tr,ip);}
            }
        }
        st.value+=st.source;
    }
    const auto* value=st.value.Read();const auto* flux=st.flux.Read();const auto* D=st.derivative.Read();const auto* tau=st.streamline.Read();auto* out=st.output.Write();
    mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){
        double strong=value[q];const int start=(q/nq)*nq;
        for(int d=0;d<dim;++d)for(int j=0;j<nq;++j)strong-=D[(q*dim+d)*nq+j]*flux[d*np+start+j];
        for(int d=0;d<dim;++d)out[d*np+q]=tau[d*np+q]*strong;
    });
}

void DiscretePlan::Impl::applyStabilizations(mfem::Vector& value,bool direction) {
    for(auto& st:stabilized_) {
        stabilizationOutput(st,direction);st.test->integrate(st.output,st.result);
        auto out=block(value,layout_,st.row);out+=st.result;out.SyncAliasMemory(value);
    }
}

std::vector<mfem::DenseMatrix> DiscretePlan::Impl::stabilizationElementMatrices(StabilizedRow& st,int column) {
    auto& trial=*fields_[column];const int nd=trial.space().GetTypicalFE()->GetDof(),nt=st.test->dofsPerElement();
    const int ne=st.test->elements(),nq=st.test->pointsPerElement(),np=st.test->points(),dim=st.dim;
    std::vector<mfem::DenseMatrix> matrices;matrices.reserve(ne);
    for(int e=0;e<ne;++e){matrices.emplace_back(nt,nd);matrices.back()=0.;}
    const auto* weights=st.test->weights().HostRead();const auto* tests=st.test->basis().HostRead();
    for(int j=0;j<nd;++j) {
        for(int member:st.members) {
            auto& l=local_[member];ownDirection(l);l.state.direction.SetSize(l.state.base_input.Size());l.state.direction=0.;auto* delta=l.state.direction.HostReadWrite();
            for(int c=0;c<static_cast<int>(l.binding->spec.reads.size());++c) {
                const auto& read=l.binding->spec.reads[c];if(read.level!=StateLevel::Current||read.field!=trial.descriptor().name)continue;
                const auto& basis=*l.binding->inputs[c];const auto* b=basis.basis().HostRead();
                for(int q=0;q<np;++q)delta[c*np+q]=b[(q*basis.channels()+l.binding->input_channels[c])*nd+j];
            }
            localDirection(l);restrictRegion(l);
        }
        stabilizationOutput(st,true);const auto* output=st.output.HostRead();
        for(int e=0;e<ne;++e)for(int i=0;i<nt;++i) {
            double value=0.;for(int q=0;q<nq;++q)for(int d=0;d<dim;++d){const int point=e*nq+q;value+=weights[point]*tests[(point*dim+d)*nt+i]*output[d*np+point];}
            matrices[e](i,j)=value;
        }
    }
    return matrices;
}
} // namespace Nexus
