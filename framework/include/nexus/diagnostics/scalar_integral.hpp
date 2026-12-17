#pragma once
#include "mfem.hpp"
namespace Nexus {
class ScalarIntegral {
public:
    double evaluate(const mfem::GridFunction&);
private:
    const mfem::FiniteElementSpace* space_=nullptr;
    long space_sequence_=-1,mesh_sequence_=-1,nodes_sequence_=-1;
    mfem::Vector weights_;
};
}
