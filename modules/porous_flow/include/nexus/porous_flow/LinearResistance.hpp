#pragma once
#include <nexus/Material.hpp>
namespace Nexus::PorousFlow {
class LinearResistance : public ScalarMaterial {
public:
    static Parameters validParams();
    explicit LinearResistance(const Parameters&);
    MFEM_HOST_DEVICE double value(Point) const;
    MFEM_HOST_DEVICE double direction(Point,Point) const;
private:
    ScalarInput temperature_;
    double base_,slope_,reference_;
};
}
