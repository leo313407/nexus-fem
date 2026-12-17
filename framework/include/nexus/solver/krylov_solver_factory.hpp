#pragma once

#include "nexus/config/case_config.hpp"
#include "mfem.hpp"

#include <memory>

namespace Nexus {

class KrylovSolverFactory {
public:
    static std::unique_ptr<mfem::IterativeSolver> create(const SolverConfig& config,
                                                          bool parallel,
                                                          bool symmetric_operator,
                                                          MPI_Comm communicator = MPI_COMM_WORLD);
};

} // namespace Nexus
