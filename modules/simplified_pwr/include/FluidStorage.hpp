#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class FluidStorage final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit FluidStorage(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput temperature_,capacity_,density_; double porosity_,offset_;
};
}
