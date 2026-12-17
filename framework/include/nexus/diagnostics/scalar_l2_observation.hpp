#pragma once
#include "mfem.hpp"
#include <memory>
namespace Nexus {
// Cached integration geometry only. Both the field and reference are evaluated
// on every call; trial/accepted values and coefficient revisions are not cached.
class ScalarL2Observation {
public:
    double evaluate(const mfem::GridFunction&, mfem::Coefficient&, int order = -1,
                    bool relative = false);
private:
    const mfem::FiniteElementSpace* space_ = nullptr;
    long space_sequence_ = -1, mesh_sequence_ = -1, nodes_sequence_ = -1;
    int order_ = -1;
    std::unique_ptr<mfem::QuadratureSpace> quadrature_;
    std::unique_ptr<mfem::QuadratureFunction> values_, reference_;
};
}
