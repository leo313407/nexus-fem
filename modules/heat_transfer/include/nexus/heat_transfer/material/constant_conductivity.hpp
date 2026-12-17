#pragma once
#include "nexus/Material.hpp"
namespace Nexus::HeatTransfer {
class ConstantConductivity final : public ScalarMaterial {
public:
    static Parameters validParams();
    explicit ConstantConductivity(const Parameters&);
    MFEM_HOST_DEVICE double value(Point) const;
    MFEM_HOST_DEVICE double direction(Point,Point) const;
private:
    double value_;
};
}
