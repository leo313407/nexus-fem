#pragma once
#include <nexus/Kernel.hpp>

// Apply once per equation, reversing the two ports for the opposite exchange.
class Exchange final : public Nexus::ValueKernel {
  public:
    static Nexus::Parameters validParams();
    explicit Exchange(const Nexus::Parameters &);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point, Nexus::Point) const;

  private:
    Nexus::ScalarInput temperature_, other_;
    double coefficient_;
};
