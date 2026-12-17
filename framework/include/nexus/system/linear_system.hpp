#pragma once

#include "nexus/state/state_transaction.hpp"
#include <map>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace Nexus {

class Field;

struct SolveStatistics {
    int calls = 0;
    int iterations = 0;
    bool converged = false;
    double final_norm = 0.0;
    double assembly_seconds = 0.0;
    double solve_seconds = 0.0;
};

struct SteadyAssessment { double residual=0.,balance=0.; };

class LinearSystem {
public:
    virtual ~LinearSystem() = default;

    virtual std::unique_ptr<StateSnapshot> checkpointState() { return {}; }
    virtual bool solve() = 0;
    virtual const std::string& name() const = 0;
    virtual const std::string& actualAssembly() const = 0;
    virtual const std::string& solverType() const = 0;
    virtual const std::string& preconditionerType() const = 0;
    virtual const SolveStatistics& statistics() const = 0;
    virtual std::vector<Field*> fields() const = 0;
    virtual std::map<std::string, double> diagnostics() const = 0;
    virtual std::map<std::string,std::string> planIdentities() const { return {}; }
    virtual void writeDiagnostics(const std::filesystem::path&) const {}
    virtual bool requiresOuterIteration() const { return false; }
    // Common equations publish candidate fields during a scan; observations
    // are taken after the platform has relaxed the complete scan.
    virtual void beginIteration() {}
    virtual void finishIteration() {}
    virtual std::optional<SteadyAssessment> assessSteadyState() { return std::nullopt; }
    // Temporarily publish this member's constrained fields before a complete
    // coupled residual is evaluated. The schedule restores all members together.
    virtual std::unique_ptr<StateSnapshot> prepareCouplingResidual() { return {}; }
    virtual std::optional<double> scaledCouplingResidual() { return std::nullopt; }
};

} // namespace Nexus
