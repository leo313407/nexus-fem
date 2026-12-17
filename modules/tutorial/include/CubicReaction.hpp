#pragma once
#include <nexus/Kernel.hpp>

class CubicReaction final : public Nexus::ValueKernel {
  public:
    static Nexus::Parameters validParams();
    explicit CubicReaction(const Nexus::Parameters &parameters);
    MFEM_HOST_DEVICE double value(Nexus::Point state) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point state, Nexus::Point delta) const;

  private:
    Nexus::ScalarInput concentration_;
    double rate_;
};
