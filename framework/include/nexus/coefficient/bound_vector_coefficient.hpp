#pragma once
#include "mfem.hpp"
#include <memory>
#include <string>
#include <vector>
namespace Nexus {
class CouplingGraph;
class BoundVectorCoefficient {
  public:
    BoundVectorCoefficient(const std::vector<double> &constant, CouplingGraph &, std::string source,
                           std::string target, std::string quantity);
    mfem::VectorCoefficient *coefficient();
    double norm() const;

  private:
    CouplingGraph &coupling_;
    std::string source_, target_, quantity_;
    mfem::Vector value_;
    std::unique_ptr<mfem::VectorCoefficient> coefficient_;
};
} // namespace Nexus
