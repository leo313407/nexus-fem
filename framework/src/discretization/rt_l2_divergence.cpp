#include "nexus/discretization/rt_l2_divergence.hpp"
#include <cstdlib>
namespace Nexus {
void RtL2DivergenceIntegrator::AssemblePA(const mfem::FiniteElementSpace& trial,
                                        const mfem::FiniteElementSpace& test)
{
    mfem::VectorFEDivergenceIntegrator::AssemblePA(trial,test);
    split_ = false;
    const auto* rt = dynamic_cast<const mfem::VectorTensorFiniteElement*>(trial.GetTypicalFE());
    const auto* l2 = dynamic_cast<const mfem::NodalTensorFiniteElement*>(test.GetTypicalFE());
    // Reference switch is for reproducible paired profiling, not a different model.
    if (trial.GetNE() < 256 || !mfem::Device::Allows(mfem::Backend::CUDA_MASK) || std::getenv("NEXUS_REFERENCE_DIVERGENCE") || !rt || !l2 || rt->GetDim()!=2 ||
        l2->GetMapType()!=mfem::FiniteElement::VALUE || Q) return;
    const auto& rule = IntRule ? *IntRule : mfem::MassIntegrator::GetRule(
        *rt,*rt,*trial.GetMesh()->GetTypicalElementTransformation());
    const auto& closed=rt->GetDofToQuad(rule,mfem::DofToQuad::TENSOR);
    const auto& open=rt->GetDofToQuadOpen(rule,mfem::DofToQuad::TENSOR);
    const auto& pressure=l2->GetDofToQuad(rule,mfem::DofToQuad::TENSOR);
    const int d=closed.ndof, q=closed.nqpt, l=pressure.ndof;
    ne_=trial.GetNE(); nd_=2*d*(d-1); nq_=q*q; nl_=l*l;
    rt_basis_.SetSize(nq_*nd_); l2_basis_.SetSize(nq_*nl_); weights_.SetSize(nq_);
    auto* rb=rt_basis_.HostWrite(); auto* pb=l2_basis_.HostWrite(); auto* w=weights_.HostWrite();
    const auto* bo=open.B.HostRead(); const auto* gc=closed.G.HostRead(); const auto* lp=pressure.B.HostRead();
    for (int y=0;y<q;++y) for (int x=0;x<q;++x) {
        const int k=x+q*y; w[k]=rule.IntPoint(k).weight;
        for (int j=0;j<d-1;++j) for (int i=0;i<d;++i)
            rb[k+nq_*(i+d*j)]=gc[x+q*i]*bo[y+q*j];
        for (int j=0;j<d;++j) for (int i=0;i<d-1;++i)
            rb[k+nq_*(d*(d-1)+i+(d-1)*j)]=bo[x+q*i]*gc[y+q*j];
        for (int j=0;j<l;++j) for (int i=0;i<l;++i)
            pb[k+nq_*(i+l*j)]=lp[x+q*i]*lp[y+q*j];
    }
    work_.SetSize(ne_*nq_); work_.UseDevice(true); split_=true;
}
void RtL2DivergenceIntegrator::AddMultPA(const mfem::Vector& x,mfem::Vector& y) const
{
    if (!split_) { mfem::VectorFEDivergenceIntegrator::AddMultPA(x,y); return; }
    const int nq=nq_,nd=nd_,nl=nl_;
    const auto* input=x.Read(); auto* output=y.ReadWrite(); auto* work=work_.Write();
    const auto* rb=rt_basis_.Read(); const auto* pb=l2_basis_.Read(); const auto* w=weights_.Read();
    mfem::forall(ne_*nq,[=] MFEM_HOST_DEVICE(int index) {
        const int e=index/nq,k=index%nq; double sum=0;
        for(int j=0;j<nd;++j) sum+=rb[k+nq*j]*input[j+nd*e];
        work[index]=w[k]*sum;
    });
    mfem::forall(ne_*nl,[=] MFEM_HOST_DEVICE(int index) {
        const int e=index/nl,j=index%nl; double sum=0;
        for(int k=0;k<nq;++k) sum+=pb[k+nq*j]*work[k+nq*e];
        output[index]+=sum;
    });
}
void RtL2DivergenceIntegrator::AddMultTransposePA(const mfem::Vector& x,mfem::Vector& y) const
{
    if (!split_) { mfem::VectorFEDivergenceIntegrator::AddMultTransposePA(x,y); return; }
    const int nq=nq_,nd=nd_,nl=nl_;
    const auto* input=x.Read(); auto* output=y.ReadWrite(); auto* work=work_.Write();
    const auto* rb=rt_basis_.Read(); const auto* pb=l2_basis_.Read(); const auto* w=weights_.Read();
    mfem::forall(ne_*nq,[=] MFEM_HOST_DEVICE(int index) {
        const int e=index/nq,k=index%nq; double sum=0;
        for(int j=0;j<nl;++j) sum+=pb[k+nq*j]*input[j+nl*e];
        work[index]=w[k]*sum;
    });
    mfem::forall(ne_*nd,[=] MFEM_HOST_DEVICE(int index) {
        const int e=index/nd,j=index%nd; double sum=0;
        for(int k=0;k<nq;++k) sum+=rb[k+nq*j]*work[k+nq*e];
        output[index]+=sum;
    });
}
}
