#pragma once
#include "nexus/Material.hpp"
namespace Nexus::ApplicationMaterials {
class ExampleConductivity final : public ScalarMaterial {
public:
    static Parameters validParams();
    explicit ExampleConductivity(const Parameters&);
    MFEM_HOST_DEVICE double value(Point) const;
    MFEM_HOST_DEVICE double direction(Point,Point) const;
private:
    int formula_; ScalarInput temperature_;
};
}
