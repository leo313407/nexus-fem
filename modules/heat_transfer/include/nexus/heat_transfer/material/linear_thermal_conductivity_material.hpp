#pragma once
#include "nexus/Material.hpp"
namespace Nexus::HeatTransfer {
class LinearConductivity final : public ScalarMaterial {
public:
    static Parameters validParams();
    explicit LinearConductivity(const Parameters&);
    MFEM_HOST_DEVICE double value(Point) const;
    MFEM_HOST_DEVICE double direction(Point,Point) const;
private:
    ScalarInput temperature_;
    double reference_, temperature0_, slope_, minimum_, maximum_;
};
}
