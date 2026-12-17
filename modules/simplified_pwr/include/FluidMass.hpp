#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class FluidMass final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit FluidMass(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput density_; double porosity_;
};
}
