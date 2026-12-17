#pragma once
#include <nexus/Kernel.hpp>
namespace SimplifiedPWR {
class SolidSensibleStorage final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit SolidSensibleStorage(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput energy_;
    double factor_;
};
}
