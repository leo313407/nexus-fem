#pragma once
#include <nexus/Boundary.hpp>
namespace SimplifiedPWR {
class MassInlet final : public Nexus::BoundaryFluxKernel {
public:
    static Nexus::Parameters validParams();
    explicit MassInlet(const Nexus::Parameters&);
    MFEM_HOST_DEVICE Nexus::PointVector value(Nexus::Point) const;
    MFEM_HOST_DEVICE Nexus::PointVector direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput density_;
    double porosity_,speed_;
};
}
