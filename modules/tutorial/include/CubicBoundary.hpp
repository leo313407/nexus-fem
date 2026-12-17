#pragma once
#include <nexus/Boundary.hpp>
class CubicBoundary final : public Nexus::BoundaryValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit CubicBoundary(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput u_;
};
