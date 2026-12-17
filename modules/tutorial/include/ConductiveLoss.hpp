#pragma once
#include <nexus/Kernel.hpp>

class ConductiveLoss final : public Nexus::ValueKernel {
  public:
    static Nexus::Parameters validParams();
    explicit ConductiveLoss(const Nexus::Parameters &parameters);
    MFEM_HOST_DEVICE double value(Nexus::Point state) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point state, Nexus::Point delta) const;

  private:
    Nexus::ScalarInput temperature_, conductivity_;
    double reference_, inverse_length_squared_;
};
