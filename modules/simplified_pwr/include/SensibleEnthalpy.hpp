#pragma once
#include <nexus/Material.hpp>
namespace SimplifiedPWR {
class SensibleEnthalpy final : public Nexus::ScalarMaterial {
public:
    static Nexus::Parameters validParams();
    explicit SensibleEnthalpy(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput temperature_;
    double c0_,c1_,c2_,offset_,reference_,minimum_,maximum_;
};
}
