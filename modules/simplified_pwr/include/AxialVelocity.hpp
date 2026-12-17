#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class AxialVelocity final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit AxialVelocity(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::GradientInput pressure_; Nexus::ScalarInput density_; double porosity_,resistance_,gravity_;
};
}
