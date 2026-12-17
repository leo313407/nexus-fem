#pragma once
#include <nexus/Material.hpp>
namespace SimplifiedPWR {
class NeutronDiffusivity final : public Nexus::ScalarMaterial {
public:
    static Nexus::Parameters validParams();
    explicit NeutronDiffusivity(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput solid_,fluid_;
    double c0_,solid_slope_,fluid_slope_,offset_,s_min_,s_max_,f_min_,f_max_;
};
}
