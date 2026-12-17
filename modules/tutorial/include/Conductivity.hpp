#pragma once
#include <nexus/Material.hpp>

class Conductivity final : public Nexus::ScalarMaterial {
  public:
    static Nexus::Parameters validParams();
    explicit Conductivity(const Nexus::Parameters &parameters);
    MFEM_HOST_DEVICE double value(Nexus::Point state) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point state, Nexus::Point delta) const;

  private:
    Nexus::ScalarInput temperature_, pressure_;
    double k0_, a_, b_, T0_, p0_;
};
