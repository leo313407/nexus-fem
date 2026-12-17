#include "discrete_plan_impl.hpp"

namespace Nexus {
std::vector<mfem::DenseMatrix> DiscretePlan::Impl::localElementMatrices(Local& l,int column) {
    const int np=l.binding->test->points(),nq=l.binding->test->pointsPerElement(),nt=l.binding->test->dofsPerElement(),nc=l.binding->test->channels();
    const auto* test=l.binding->test->basis().HostRead();const auto* weights=l.binding->test->weights().HostRead();
            auto& trial=*fields_[column];const int nd=trial.space().GetTypicalFE()->GetDof(),ne=l.binding->test->elements();
            std::vector<mfem::DenseMatrix> elements;elements.reserve(ne);
            for(int e=0;e<ne;++e){elements.emplace_back(nt,nd);elements.back()=0.0;}
            for(int j=0;j<nd;++j) {
                ownDirection(l);l.state.direction.SetSize(l.state.base_input.Size());l.state.direction=0.0;auto* delta=l.state.direction.HostReadWrite();
                for(int c=0;c<static_cast<int>(l.binding->spec.reads.size());++c)if(l.binding->spec.reads[c].level==StateLevel::Current && l.binding->spec.reads[c].field==trial.descriptor().name) {
                    const auto& basis=*l.binding->inputs[c];const auto* b=basis.basis().HostRead();
                    for(int q=0;q<np;++q)delta[c*np+q]=b[(q*basis.channels()+l.binding->input_channels[c])*nd+j];
                }
                localDirection(l);restrictRegion(l);
                const auto* output=l.state.output.HostRead();
                for(int e=0;e<ne;++e)for(int i=0;i<nt;++i) {
                    double sum=0;for(int q=0;q<nq;++q)for(int c=0;c<nc;++c) {
                        const int point=e*nq+q;sum+=weights[point]*test[(point*nc+c)*nt+i]*output[c*np+point];
                    }
                    elements[e](i,j)=sum;
                }
            }
    return elements;
}

const mfem::Operator& DiscretePlan::assembledTangent() {
    if(impl_->rollback_requires_base_)throw std::runtime_error("Restored plan requires a fresh Newton base before tangent assembly");
    ++impl_->calls_["assembled_tangent"];PerformanceContext context(impl_->identity_);PerformanceScope measured("assembled_tangent");
    auto& p=*impl_;
    if(p.layout_.parallel() || p.assembly_!="full")throw std::runtime_error("Assembled local tangent currently requires serial CPU/full");
    for(const auto* field:p.fields_)if(field->space().GetConformingProlongation())
        throw std::runtime_error("Assembled tangent does not support nonconforming DOF transformations");
    for(const auto& s:p.structured_)if(s.spec.fp32)
        throw std::runtime_error("Assembled tangent requires fp64 structured mixing");
    p.assembled_tangent_=std::make_unique<mfem::SparseMatrix>(p.size());
    const auto& offsets=p.layout_.algebraOffsets();
    for(const auto& n:p.native_)if(n.execute && n.op && n.column>=0) {
        const double scale=n.spec.scale*(n.spec.time_derivative?p.time_scale_:1.0);if(scale==0.0)continue;
        const auto& matrix=n.form?n.form->SpMat():n.mixed->SpMat();
        const auto* rows=matrix.HostReadI();const auto* columns=matrix.HostReadJ();const auto* values=matrix.HostReadData();
        for(int i=0;i<matrix.Height();++i)for(int k=rows[i];k<rows[i+1];++k) {
            const int row=n.spec.transpose?columns[k]:i,col=n.spec.transpose?i:columns[k];
            p.assembled_tangent_->Add(offsets[n.row]+row,offsets[n.column]+col,scale*values[k]);
        }
    }
    for(const auto& s:p.structured_) {
        const int groups=s.indices.size();
        for(int region=0;region<s.spec.regions;++region) {
            const auto& matrix=dynamic_cast<const mfem::SparseMatrix&>(*s.region_mass.at(region));
            const auto* rows=matrix.HostReadI();const auto* columns=matrix.HostReadJ();const auto* values=matrix.HostReadData();
            for(int i=0;i<groups;++i)for(int j=0;j<groups;++j) {
                const double coupling=s.spec.scale*(!s.spec.left.empty()?s.spec.left[region*groups+i]*s.spec.right[region*groups+j]:s.spec.coupling[(region*groups+i)*groups+j]);
                if(coupling==0.)continue;
                for(int row=0;row<matrix.Height();++row)for(int k=rows[row];k<rows[row+1];++k)
                    p.assembled_tangent_->Add(offsets[s.indices[i]]+row,offsets[s.indices[j]]+columns[k],coupling*values[k]);
            }
        }
    }
    for(auto& l:p.local_) {
        std::set<int> columns;
        for(const auto& read:l.binding->spec.reads)if(read.level==StateLevel::Current && p.optionalIndex(read.field)>=0)columns.insert(p.index(read.field));
        const int np=l.binding->test->points(),nq=l.binding->test->pointsPerElement(),nt=l.binding->test->dofsPerElement(),nc=l.binding->test->channels();
        const auto* test=l.binding->test->basis().HostRead();const auto* weights=l.binding->test->weights().HostRead();
        for(int column:columns) {
            auto& trial=*p.fields_[column];const int ne=l.binding->test->elements();
            const auto elements=p.localElementMatrices(l,column);
            mfem::Array<int> rows,cols;
            for(int e=0;e<ne;++e) {
                p.fields_[l.binding->row]->space().GetElementVDofs(l.binding->test->volumeElement(e),rows);trial.space().GetElementVDofs(l.binding->test->volumeElement(e),cols);
                for(int& d:rows)d=d>=0?d+offsets[l.binding->row]:d-offsets[l.binding->row];
                for(int& d:cols)d=d>=0?d+offsets[column]:d-offsets[column];
                p.assembled_tangent_->AddSubMatrix(rows,cols,elements[e]);
            }
        }
    }
    for(auto& st:p.stabilized_)for(int column=0;column<p.layout_.blocks();++column) {
        const auto elements=p.stabilizationElementMatrices(st,column);
        mfem::Array<int> rows,cols;
        for(int e=0;e<static_cast<int>(elements.size());++e) {
            p.fields_[st.row]->space().GetElementVDofs(e,rows);p.fields_[column]->space().GetElementVDofs(e,cols);
            for(int& d:rows)d=d>=0?d+offsets[st.row]:d-offsets[st.row];
            for(int& d:cols)d=d>=0?d+offsets[column]:d-offsets[column];
            p.assembled_tangent_->AddSubMatrix(rows,cols,elements[e]);
        }
    }
    p.assembled_tangent_->Finalize();
    p.assembled_action_=std::make_unique<ActionOperator>(p.size(),[&p](const auto& x,auto& y){
        y.SetSize(p.size());p.assembled_tangent_->Mult(x,y);p.gauges(x,y);
    });
    return *p.assembled_action_;
}
} // namespace Nexus
