#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class EnthalpyFlux final : public Nexus::FluxKernel {
public:
    static Nexus::Parameters validParams();
    explicit EnthalpyFlux(const Nexus::Parameters&);
    MFEM_HOST_DEVICE Nexus::PointVector value(Nexus::Point) const;
    MFEM_HOST_DEVICE Nexus::PointVector direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::GradientInput pressure_,gradient_;
    Nexus::ScalarInput density_,energy_,conductivity_;
    double porosity_,resistance_,gravity_;
};
}
