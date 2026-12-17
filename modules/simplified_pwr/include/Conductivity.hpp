#pragma once
#include <nexus/Material.hpp>
namespace SimplifiedPWR {
class Conductivity final : public Nexus::ScalarMaterial {
public:
    static Nexus::Parameters validParams();
    explicit Conductivity(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput temperature_;
    double c0_,c1_,c2_,offset_,minimum_,maximum_;
};
}
