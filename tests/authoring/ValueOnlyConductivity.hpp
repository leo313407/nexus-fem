#pragma once
#include <nexus/Material.hpp>

class ValueOnlyConductivity : public Nexus::ScalarMaterial {
public:
    static Nexus::Parameters validParams() {
        Nexus::Parameters p;
        p.input("temperature", "temperature", "K").input("pressure", "pressure", "Pa");
        p.property("conductivity", "thermal_conductivity", "W/(m K)", true);
        return p;
    }
    explicit ValueOnlyConductivity(const Nexus::Parameters& p)
        : temperature_(p.input("temperature")), pressure_(p.input("pressure")) {}
    MFEM_HOST_DEVICE double value(Nexus::Point x) const {
        return 2*(1+.2*(x[temperature_]-1))*(1+.1*(x[pressure_]-2));
    }
private:
    Nexus::ScalarInput temperature_, pressure_;
};
