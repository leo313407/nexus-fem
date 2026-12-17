#pragma once
#include <nexus/Boundary.hpp>
namespace SimplifiedPWR {
class ConductiveOutflow final : public Nexus::BoundaryFluxKernel {
public:
    static Nexus::Parameters validParams();
    explicit ConductiveOutflow(const Nexus::Parameters&);
    MFEM_HOST_DEVICE Nexus::PointVector value(Nexus::Point) const;
    MFEM_HOST_DEVICE Nexus::PointVector direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::GradientInput gradient_;Nexus::ScalarInput conductivity_;double fraction_;
};
}
