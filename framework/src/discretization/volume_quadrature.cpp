#include "nexus/discretization/volume_quadrature.hpp"
#include <stdexcept>
#include <cstdlib>
#include <algorithm>
#include "nexus/runtime/performance.hpp"

namespace Nexus {
std::shared_ptr<const H1QuadratureData> VolumeQuadrature::sharedData(
    mfem::FiniteElementSpace& space, const mfem::IntegrationRule& rule, bool gradients) {
    if (std::getenv("NEXUS_DISABLE_COMPACT_H1") || !H1QuadratureData::supports(space)) return {};
    return std::make_shared<H1QuadratureData>(space, rule, gradients);
}

VolumeQuadrature::VolumeQuadrature(mfem::FiniteElementSpace& space,
    const mfem::IntegrationRule& rule, std::vector<TestChannel> channels,
    std::shared_ptr<const H1QuadratureData> data, bool boundary)
    : space_(space), prolongation_(space.GetProlongationMatrix()), channels_(std::move(channels)),
      nd_(space.GetTypicalFE()->GetDof()), nq_(rule.GetNPoints()),
      ne_(boundary ? space.GetMesh()->GetNBE() : space.GetNE()), boundary_(boundary) {
    if (channels_.empty() || space.GetVDim() != 1)
        throw std::runtime_error("Volume evaluation requires a scalar FE space or a native vector FE space");
    const int dim = space.GetMesh()->SpaceDimension();
    const bool vector = space.GetTypicalFE()->GetRangeType() == mfem::FiniteElement::VECTOR;
    if (boundary && (vector || space.GetMesh()->Dimension()!=dim ||
        (space.GetTypicalFE()->GetGeomType()!=mfem::Geometry::SQUARE &&
         space.GetTypicalFE()->GetGeomType()!=mfem::Geometry::CUBE)))
        throw std::runtime_error("Boundary responses require uniform scalar quadrilateral/hexahedral spaces");
    if (vector && space.GetTypicalFE()->GetGeomType() != mfem::Geometry::SQUARE &&
        space.GetTypicalFE()->GetGeomType() != mfem::Geometry::CUBE)
        throw std::runtime_error("Native vector volume evaluation currently supports tensor elements");
    const bool need_gradient=std::any_of(channels_.begin(),channels_.end(),[](const auto& c){return c.channel==EvaluationChannel::Gradient;});
    const bool need_value=std::any_of(channels_.begin(),channels_.end(),[](const auto& c){return c.channel==EvaluationChannel::Value || c.channel==EvaluationChannel::NormalValue;});
    const bool need_divergence=std::any_of(channels_.begin(),channels_.end(),[](const auto& c){return c.channel==EvaluationChannel::Divergence;});
    if (!boundary) h1_ = data ? std::move(data) : sharedData(space, rule, need_gradient);
    if (h1_) {
        if (!h1_->matches(space, rule)) throw std::runtime_error("Mismatched shared H1 volume data");
        if(need_gradient&&!h1_->hasGradients())throw std::runtime_error("Shared H1 data lacks required gradient channels");
        channel_indices_.SetSize(this->channels());
        for (int c = 0; c < this->channels(); ++c) {
            const auto channel = channels_[c];
            if (channel.component < 0 ||
                (channel.channel == EvaluationChannel::Value && channel.component != 0) ||
                (channel.channel == EvaluationChannel::Gradient && channel.component >= dim) ||
                (channel.channel != EvaluationChannel::Value && channel.channel != EvaluationChannel::Gradient))
                throw std::runtime_error("Unsupported scalar H1 volume channel/component");
            channel_indices_[c] = channel.channel == EvaluationChannel::Value ? -1 : channel.component;
        }
        local_.SetSize(space.GetVSize()); element_.SetSize(ne_ * nd_);
        local_.UseDevice(true); element_.UseDevice(true);
        return;
    }
    dofs_.SetSize(ne_ * nd_); attributes_.SetSize(ne_);
    basis_.SetSize(ne_ * nq_ * nd_ * this->channels()); weights_.SetSize(ne_ * nq_);
    auto* basis = basis_.HostWrite(); auto* weight = weights_.HostWrite();
    auto* dofs = dofs_.HostWrite(); auto* attributes = attributes_.HostWrite();
    std::vector<std::vector<int>> scatter(space.GetVSize());
    mfem::Vector shape(nd_), divshape(nd_); mfem::DenseMatrix grad(nd_,dim), vshape(nd_,dim);
    mfem::Array<int> indices;
    if (boundary) { volume_elements_.SetSize(ne_); boundary_attributes_.SetSize(ne_); }
    mfem::Vector normal(dim);
    for (int e=0;e<ne_;++e) {
        auto* face = boundary ? space.GetMesh()->GetBdrFaceTransformations(e) : nullptr;
        if (boundary && !face) throw std::runtime_error("Boundary trace requires an exterior face transformation");
        const int element = boundary ? face->Elem1No : e;
        const auto* fe = space.GetFE(element);
        if (fe->GetDof()!=nd_ || fe->GetGeomType()!=space.GetTypicalFE()->GetGeomType())
            throw std::runtime_error("Volume evaluation requires uniform element topology/order");
        if (space.GetElementVDofs(element,indices))
            throw std::runtime_error("Volume evaluation does not support nontrivial element DOF transformations");
        if (indices.Size()!=nd_) throw std::runtime_error("Volume evaluation DOF layout mismatch");
        attributes[e]=space.GetMesh()->GetAttribute(element);
        if (boundary) { volume_elements_[e]=element; boundary_attributes_[e]=space.GetMesh()->GetBdrAttribute(e); }
        for(int j=0;j<nd_;++j) {
            dofs[e*nd_+j]=indices[j];
            const int i=indices[j]>=0?indices[j]:-1-indices[j];
            scatter[i].push_back(indices[j]>=0?e*nd_+j:-1-(e*nd_+j));
        }
        auto* tr=boundary ? face->Elem1 : space.GetElementTransformation(element);
        for(int q=0;q<nq_;++q) {
            double measure;
            if (boundary) {
                face->SetAllIntPoints(&rule.IntPoint(q));
                mfem::CalcOrtho(face->Jacobian(),normal);
                measure=normal.Norml2();
                if (!(measure>0)) throw std::runtime_error("Degenerate exterior face");
                normal/=measure;
            } else { tr->SetIntPoint(&rule.IntPoint(q)); measure=tr->Weight(); }
            const int point=e*nq_+q;
            weight[point]=rule.IntPoint(q).weight*measure;
            if(vector) { if(need_value)fe->CalcVShape(*tr,vshape); if(need_divergence)fe->CalcPhysDivShape(*tr,divshape); }
            else { if(need_value)fe->CalcPhysShape(*tr,shape); if(need_gradient)fe->CalcPhysDShape(*tr,grad); }
            for(int c=0;c<this->channels();++c) {
                const auto channel=channels_[c];
                if(channel.component<0 || (channel.channel==EvaluationChannel::Divergence && channel.component!=0) || (channel.channel!=EvaluationChannel::Divergence &&
                   channel.component >= ((channel.channel==EvaluationChannel::Gradient || channel.channel==EvaluationChannel::NormalValue || vector)?dim:1)))
                    throw std::runtime_error("Invalid volume evaluation channel component");
                if((vector && channel.channel==EvaluationChannel::Gradient) ||
                   (!vector && channel.channel==EvaluationChannel::Divergence) ||
                   (channel.channel==EvaluationChannel::NormalValue && !boundary))
                    throw std::runtime_error("Unsupported channel for the requested finite element space");
                for(int j=0;j<nd_;++j) {
                    double value=channel.channel==EvaluationChannel::Divergence ? divshape[j]
                        :channel.channel==EvaluationChannel::Gradient ? grad(j,channel.component)
                        :channel.channel==EvaluationChannel::NormalValue ? shape[j]*normal[channel.component]
                        :vector ? vshape(j,channel.component):shape[j];
                    basis[(point*this->channels()+c)*nd_+j]=value;
                }
            }
        }
    }
    scatter_offsets_.SetSize(space.GetVSize()+1); scatter_indices_.SetSize(ne_*nd_);
    int k=0; for(int i=0;i<space.GetVSize();++i) {
        scatter_offsets_[i]=k; for(int j:scatter[i]) scatter_indices_[k++]=j;
    }
    scatter_offsets_[space.GetVSize()]=k;
    local_.SetSize(space.GetVSize()); element_.SetSize(ne_*nd_);
    local_.UseDevice(true); element_.UseDevice(true);
}

void VolumeQuadrature::interpolate(const mfem::Vector& state,mfem::Vector& values) const {
    PerformanceScope measured("quadrature.interpolate");
    if(state.Size()!=space_.GetTrueVSize()) throw std::runtime_error("Volume evaluation expects true DOFs");
    if(h1_) { interpolateH1(state, values); return; }
    if(prolongation_) prolongation_->Mult(state,local_); else local_=state;
    const auto* x=local_.Read(); const auto* dofs=dofs_.Read(); const auto* b=basis_.Read();
    const int nd=nd_,nq=nq_,nc=channels(),np=points();
    values.SetSize(np*nc);values.UseDevice(true);auto* y=values.Write();
    mfem::forall(np*nc,[=] MFEM_HOST_DEVICE(int i) {
        const int c=i/np,q=i%np,e=q/nq; double sum=0;
        for(int j=0;j<nd;++j) { const int d=dofs[e*nd+j];
            sum+=b[(q*nc+c)*nd+j]*(d>=0?x[d]:-x[-1-d]); }
        y[i]=sum;
    });
}

void VolumeQuadrature::integrate(const mfem::Vector& values,mfem::Vector& result) const {
    PerformanceScope measured("quadrature.integrate");
    if(values.Size()!=points()*channels()) throw std::runtime_error("Volume test data layout mismatch");
    if(h1_) { integrateH1(values, result); return; }
    const auto* f=values.Read();const auto* b=basis_.Read();const auto* w=weights_.Read();
    const int nd=nd_,nq=nq_,nc=channels(),np=points();auto* z=element_.Write();
    mfem::forall(ne_*nd,[=] MFEM_HOST_DEVICE(int i) {
        const int e=i/nd,j=i%nd;double sum=0;
        for(int q=0;q<nq;++q) for(int c=0;c<nc;++c) {
            const int p=e*nq+q;sum+=w[p]*b[(p*nc+c)*nd+j]*f[c*np+p]; }
        z[i]=sum;
    });
    const auto* off=scatter_offsets_.Read();const auto* idx=scatter_indices_.Read();
    const auto* e=element_.Read();auto* l=local_.Write();
    mfem::forall(local_.Size(),[=] MFEM_HOST_DEVICE(int i) {
        double sum=0;for(int k=off[i];k<off[i+1];++k){const int j=idx[k];sum+=j>=0?e[j]:-e[-1-j];}l[i]=sum;
    });
    result.SetSize(space_.GetTrueVSize());result.UseDevice(true);
    if(prolongation_) prolongation_->MultTranspose(local_,result);else result=local_;
}
} // namespace Nexus
