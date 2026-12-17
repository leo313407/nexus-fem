#pragma once
#include <nexus/Boundary.hpp>
namespace SimplifiedPWR {
class MassOutflow final : public Nexus::BoundaryFluxKernel {
public:
    static Nexus::Parameters validParams();
    explicit MassOutflow(const Nexus::Parameters&);
    MFEM_HOST_DEVICE Nexus::PointVector value(Nexus::Point) const;
    MFEM_HOST_DEVICE Nexus::PointVector direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::GradientInput pressure_; Nexus::ScalarInput density_; double porosity_,resistance_,gravity_;
};
}
