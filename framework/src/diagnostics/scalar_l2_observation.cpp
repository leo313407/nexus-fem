#include "nexus/diagnostics/scalar_l2_observation.hpp"
#include "nexus/diagnostics/l2_error.hpp"
#include "nexus/runtime/performance.hpp"
#include <cmath>
#include <cstdlib>
namespace Nexus {
double ScalarL2Observation::evaluate(const mfem::GridFunction& field,
                                    mfem::Coefficient& exact, int requested, bool relative) {
    PerformanceScope scope("observation.scalar_l2");
    auto* space=field.FESpace();
    if(!space || field.VectorDim()!=1)throw std::runtime_error("Scalar L2 observation requires a scalar field");
    const int order=requested<0?2*space->GetMaxElementOrder()+3:requested;
    const mfem::IntegrationRule* rules[mfem::Geometry::NumGeom];
    for(int g=0;g<mfem::Geometry::NumGeom;++g)rules[g]=&mfem::IntRules.Get(g,order);
    bool supported=!space->IsVariableOrder() && space->GetNE()>0;
    for(int e=0;e<space->GetNE()&&supported;++e) {
        const auto* fe=space->GetFE(e);
        supported=(fe->GetGeomType()==mfem::Geometry::SQUARE || fe->GetGeomType()==mfem::Geometry::CUBE) && fe->GetRangeType()==mfem::FiniteElement::SCALAR && fe->GetMapType()==mfem::FiniteElement::VALUE;
        const auto& rule=*rules[fe->GetGeomType()];
        for(int q=0;q<rule.GetNPoints();++q)if(rule.IntPoint(q).weight<0)supported=false;
    }
    // Retain MFEM's elementwise absolute-value convention for negative rules,
    // and its exact per-element rule selection for hp spaces.
    if(!supported || std::getenv("NEXUS_DISABLE_BATCHED_OBSERVATIONS")) {
        const double error=field.ComputeL2Error(exact,requested<0?nullptr:rules);
        return relative?relativeL2Error(error,referenceL2Norm(*space,exact,requested)):error;
    }
    auto* mesh=space->GetMesh();
    if(space_!=space || space_sequence_!=space->GetSequence() ||
       mesh_sequence_!=mesh->GetSequence() || nodes_sequence_!=mesh->GetNodesSequence() || order_!=order) {
        values_.reset();reference_.reset();
        quadrature_=std::make_unique<mfem::QuadratureSpace>(mesh,order);
        values_=std::make_unique<mfem::QuadratureFunction>(*quadrature_);
        reference_=std::make_unique<mfem::QuadratureFunction>(*quadrature_);
        space_=space;space_sequence_=space->GetSequence();mesh_sequence_=mesh->GetSequence();
        nodes_sequence_=mesh->GetNodesSequence();order_=order;
    }
    values_->ProjectGridFunction(field);
    // MFEM's base Project writes host aliases without updating the parent
    // validity flags. Start with a writable host destination; a native override
    // may select device Write() instead. Neither discards data we need to keep.
    reference_->HostWrite();exact.Project(*reference_);
    *values_-=*reference_;*values_*=*values_;
    const double error=std::sqrt(std::abs(values_->Integrate()));
    if(!relative)return error;
    // Reuse the already projected reference and cached integration geometry.
    // Project() overwrites this scratch on the next observation/time point.
    *reference_*=*reference_;
    return relativeL2Error(error,std::sqrt(std::abs(reference_->Integrate())));
}
}
