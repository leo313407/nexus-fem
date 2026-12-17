#pragma once
#include <nexus/Function.hpp>
class LinearTemperature final : public Nexus::ScalarFunction {
  public:
    static Nexus::Parameters validParams();
    explicit LinearTemperature(const Nexus::Parameters &);
    MFEM_HOST_DEVICE double value(Nexus::FunctionPoint) const;

  private:
    double offset_, slope_, rate_;
};
