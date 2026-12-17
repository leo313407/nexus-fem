#pragma once
#include <nexus/Boundary.hpp>
class WallExchange : public Nexus::RobinCoefficient {
  public:
    static Nexus::Parameters validParams();
    explicit WallExchange(const Nexus::Parameters &);
    MFEM_HOST_DEVICE double value(Nexus::FunctionPoint) const;

  private:
    double value_;
};
