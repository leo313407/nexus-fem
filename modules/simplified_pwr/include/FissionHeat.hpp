#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class FissionHeat final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit FissionHeat(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput flux_,production_; double factor_;
};
}
