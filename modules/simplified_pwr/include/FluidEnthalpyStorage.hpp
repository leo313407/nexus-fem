#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class FluidEnthalpyStorage final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit FluidEnthalpyStorage(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput density_,energy_;
    double porosity_;
};
}
