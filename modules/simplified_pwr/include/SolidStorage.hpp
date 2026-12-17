#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class SolidStorage final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit SolidStorage(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput temperature_,capacity_; double factor_,offset_;
};
}
