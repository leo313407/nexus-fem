#pragma once
#include <nexus/Material.hpp>
namespace Nexus::Neutronics {
class FissionHeat : public ScalarMaterial {
public:
    static Parameters validParams();
    explicit FissionHeat(const Parameters&);
    MFEM_HOST_DEVICE double value(Point)const;
    MFEM_HOST_DEVICE double direction(Point,Point)const;
private:
    ScalarInput temperature_,flux_;
    double energy_,cross_section_,slope_,reference_;
};
}
