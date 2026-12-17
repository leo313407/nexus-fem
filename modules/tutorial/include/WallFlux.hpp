#pragma once
#include <nexus/Boundary.hpp>
class WallFlux : public Nexus::NeumannFlux {
  public:
    static Nexus::Parameters validParams();
    explicit WallFlux(const Nexus::Parameters &);
    MFEM_HOST_DEVICE double value(Nexus::FunctionPoint) const;

  private:
    double value_;
};
