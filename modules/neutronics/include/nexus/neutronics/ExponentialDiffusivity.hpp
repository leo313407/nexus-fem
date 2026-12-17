#pragma once
#include <nexus/Material.hpp>
namespace Nexus::Neutronics {
class ExponentialDiffusivity : public ScalarMaterial {
public:
    static Parameters validParams();
    explicit ExponentialDiffusivity(const Parameters&);
    MFEM_HOST_DEVICE double value(Point)const;
    MFEM_HOST_DEVICE double direction(Point,Point)const;
private:
    ScalarInput temperature_;
    double base_,slope_,reference_;
};
}
