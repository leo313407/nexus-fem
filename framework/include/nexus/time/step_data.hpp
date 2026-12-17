#pragma once
#include "mfem.hpp"
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>
namespace Nexus {
class TransientStepData {
  public:
    const mfem::Vector &oldSolution() const { return old_solution_; }
    const mfem::Vector &solution() const { return solution_; }
    // The derivative actually used by the time integrator, including its BDF
    // startup order and history. Observers must not reconstruct (u-u_old)/dt.
    const mfem::Vector &timeDerivative() const;
    mfem::Vector timeDerivativeAction(const std::string &name) const;
    const mfem::Array<int> &essentialDofs() const { return essential_dofs_; }
    double dt() const { return dt_; }
    const mfem::Operator *residualOperator(const std::string &name) const;
    const mfem::Vector *load(const std::string &name) const;
    TransientStepData member(const std::vector<std::string> &fields,
                             const std::string &prefix) const;
    void requireCompleteRoles(const std::set<std::string> &operators,
                              const std::set<std::string> &loads) const;
    bool hasResidualRole(const std::string &name) const {
        return residual_operators_.count(name) || row_operators_.count(name);
    }
    mfem::Vector residualAction(const std::string &name, bool old_state = false) const;
    const mfem::Vector &groupSolution() const {
        return group_solution_.Size() ? group_solution_ : solution_;
    }
    const mfem::Vector &groupOldSolution() const {
        return group_old_solution_.Size() ? group_old_solution_ : old_solution_;
    }
    const std::map<std::string, std::pair<int, int>> &fieldRanges() const { return field_ranges_; }

  private:
    friend class DiscretePlan;
    std::map<std::string, std::pair<int, int>> field_ranges_;
    std::map<std::string, std::set<std::string>> operator_fields_;
    std::set<std::string> unrepresented_fields_;
    std::map<std::string, std::set<std::string>> operator_rows_, load_rows_;
    std::set<std::string> cross_operators_;
    std::map<std::string, mfem::Operator *> row_operators_;
    mfem::Vector action(const std::string &name, const mfem::Vector &local,
                        const mfem::Vector &group) const;
    bool has_time_derivative_ = false;
    mfem::Vector time_derivative_, group_time_derivative_;
    mfem::Vector group_solution_, group_old_solution_;
    std::vector<std::shared_ptr<mfem::Operator>> owned_operators_;
    double dt_ = 0.0;
    mfem::Vector old_solution_;
    mfem::Vector solution_;
    mfem::Array<int> essential_dofs_;
    std::map<std::string, mfem::Operator *> residual_operators_;
    std::map<std::string, mfem::Vector> loads_;
};

} // namespace Nexus
