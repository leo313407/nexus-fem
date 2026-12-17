#pragma once
#include <nexus/Boundary.hpp>
class WallTemperature : public Nexus::DirichletValue {
  public:
    static Nexus::Parameters validParams();
    explicit WallTemperature(const Nexus::Parameters &);
    MFEM_HOST_DEVICE double value(Nexus::FunctionPoint) const;

  private:
    double offset_, slope_;
};
