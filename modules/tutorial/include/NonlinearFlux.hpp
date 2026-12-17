#pragma once
#include <nexus/Kernel.hpp>
class NonlinearFlux final : public Nexus::FluxKernel {
  public:
    static Nexus::Parameters validParams();
    explicit NonlinearFlux(const Nexus::Parameters &);
    MFEM_HOST_DEVICE Nexus::PointVector value(Nexus::Point) const;
    MFEM_HOST_DEVICE Nexus::PointVector direction(Nexus::Point, Nexus::Point) const;

  private:
    Nexus::GradientInput gradient_;
    Nexus::ScalarInput conductivity_;
};
