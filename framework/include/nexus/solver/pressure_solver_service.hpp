#pragma once

#include "nexus/compat/hypre_compat.hpp"
#include "nexus/config/case_config.hpp"
#include "mfem.hpp"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace Nexus {

class AssemblyResult;
class Field;
class ComponentRegistry;

struct PressureCapability {
    std::string consumer;
    std::string model;
    bool exact_schur = false;
    bool lor_applicable = false;
    bool amg_applicable = false;
};

class PressurePreconditioner {
public:
    mfem::BlockDiagonalPreconditioner& op() { return *op_; }
    const std::string& name() const { return name_; }

private:
    friend class PressureSolverService;
    std::string name_;
    mfem::Array<int> offsets_;
    mfem::Array<int> essential_;
    mfem::Vector primary_diagonal_;
    std::vector<std::unique_ptr<mfem::Solver>> solvers_;
    std::unique_ptr<mfem::BlockDiagonalPreconditioner> op_;
};

class PressureSolverService {
public:
    static void validateCapability(const PressureCapability& capability);
    static std::map<std::string, double> metrics(const PressureCapability& capability,
                                                 bool policy_unchanged);
    static void invertDiagonal(const mfem::Vector& diagonal, mfem::Vector& inverse);
    static std::unique_ptr<PressurePreconditioner> createDiagonal(
        const SolverConfig& config, const mfem::Array<int>& offsets,
        mfem::Operator& primary_operator, const mfem::Vector& primary_diagonal,
        const mfem::Vector& schur_diagonal, bool parallel,
        const PressureCapability& capability);
    static std::unique_ptr<PressurePreconditioner> createAssembledSchur(
        const SolverConfig& config, AssemblyResult& assembly, Field& velocity, Field& pressure,
        mfem::Coefficient& mass_coefficient, const ComponentRegistry& registry,
        const mfem::Array<int>& essential, double divergence_scale,
        const PressureCapability& capability);
    static std::unique_ptr<PressurePreconditioner> createParallelFull(
        const SolverConfig& config, const mfem::Array<int>& offsets,
        mfem::HypreParMatrix& primary, mfem::HypreParMatrix& schur,
        const PressureCapability& capability);
};

} // namespace Nexus
