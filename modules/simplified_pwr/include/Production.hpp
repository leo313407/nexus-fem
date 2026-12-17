#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class Production final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit Production(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput flux_,section_;
};
}
