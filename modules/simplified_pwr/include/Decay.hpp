#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class Decay final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit Decay(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput concentration_; double lambda_;
};
}
