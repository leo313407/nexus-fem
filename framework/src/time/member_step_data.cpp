#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/step_data.hpp"
#include <algorithm>
#include <stdexcept>
namespace Nexus {
const mfem::Operator *TransientStepData::residualOperator(const std::string &name) const {
    if (cross_operators_.count(name))
        throw std::runtime_error("Cross-member role requires residualAction: " + name);
    const auto found = residual_operators_.find(name);
    return found == residual_operators_.end() ? nullptr : found->second;
}

const mfem::Vector *TransientStepData::load(const std::string &name) const {
    const auto found = loads_.find(name);
    return found == loads_.end() ? nullptr : &found->second;
}

namespace {
class MemberOperator final : public mfem::Operator {
  public:
    MemberOperator(const mfem::Operator &op, const std::vector<int> &indices, bool columns)
        : mfem::Operator(indices.size(), columns ? indices.size() : op.Width()), op_(op),
          columns_(columns), map_(indices.size()) {
        std::copy(indices.begin(), indices.end(), map_.HostWrite());
    }
    void Mult(const mfem::Vector &x, mfem::Vector &y) const override {
        mfem::Vector input(op_.Width()), output(op_.Height());
        input.UseDevice(true);
        output.UseDevice(true);
        const int n = map_.Size();
        const auto *map = map_.Read();
        if (columns_) {
            input = 0.0;
            auto *p = input.ReadWrite();
            const auto *v = x.Read();
            mfem::forall(n, [=] MFEM_HOST_DEVICE(int i) { p[map[i]] = v[i]; });
        } else
            input = x;
        op_.Mult(input, output);
        y.SetSize(n);
        y.UseDevice(true);
        auto *v = y.Write();
        const auto *p = output.Read();
        mfem::forall(n, [=] MFEM_HOST_DEVICE(int i) { v[i] = p[map[i]]; });
    }

  private:
    const mfem::Operator &op_;
    bool columns_;
    mfem::Array<int> map_;
};
} // namespace
TransientStepData TransientStepData::member(const std::vector<std::string> &fields,
                                            const std::string &prefix) const {
    if (fields.empty())
        throw std::runtime_error("Member step data requires declared fields");
    TransientStepData out;
    out.dt_ = dt_;
    out.group_solution_ = group_solution_.Size() ? group_solution_ : solution_;
    out.group_old_solution_ = group_old_solution_.Size() ? group_old_solution_ : old_solution_;
    out.has_time_derivative_ = has_time_derivative_;
    out.group_time_derivative_ =
        group_time_derivative_.Size() ? group_time_derivative_ : time_derivative_;
    out.owned_operators_ = owned_operators_;
    std::vector<int> indices;
    std::set<std::string> names;
    for (const auto &field : fields) {
        if (!names.insert(field).second)
            throw std::runtime_error("Duplicate member field: " + field);
        auto r = field_ranges_.find(field);
        if (r == field_ranges_.end())
            throw std::runtime_error("Unknown member field: " + field);
        if (unrepresented_fields_.count(field))
            out.unrepresented_fields_.insert(field);
        const int begin = indices.size();
        for (int i = r->second.first; i < r->second.second; ++i)
            indices.push_back(i);
        out.field_ranges_[field] = {begin, static_cast<int>(indices.size())};
    }
    mfem::Array<int> map(indices.size());
    std::copy(indices.begin(), indices.end(), map.HostWrite());
    solution_.GetSubVector(map, out.solution_);
    old_solution_.GetSubVector(map, out.old_solution_);
    if (has_time_derivative_)
        time_derivative_.GetSubVector(map, out.time_derivative_);
    std::vector<int> essential;
    const auto *original_essential = essential_dofs_.HostRead();
    const auto *selected = map.HostRead();
    for (int i = 0; i < map.Size(); ++i)
        for (int j = 0; j < essential_dofs_.Size(); ++j)
            if (selected[i] == original_essential[j])
                essential.push_back(i);
    out.essential_dofs_.SetSize(essential.size());
    std::copy(essential.begin(), essential.end(), out.essential_dofs_.HostWrite());
    auto selectedRole = [&](const auto &rows, const std::string &role) {
        auto found = rows.find(role);
        return found == rows.end() || std::any_of(found->second.begin(), found->second.end(),
                                                  [&](const auto &f) { return names.count(f); });
    };
    for (const auto &item : residual_operators_)
        if (item.first.rfind(prefix, 0) == 0 && selectedRole(operator_rows_, item.first)) {
            const auto name = item.first.substr(prefix.size());
            const auto existing_row = row_operators_.find(item.first);
            auto local = std::make_shared<MemberOperator>(*item.second, indices, true),
                 row = std::make_shared<MemberOperator>(
                     existing_row == row_operators_.end() ? *item.second : *existing_row->second,
                     indices, false);
            if (operator_rows_.count(item.first))
                out.operator_rows_[name] = operator_rows_.at(item.first);
            out.residual_operators_[name] = local.get();
            out.row_operators_[name] = row.get();
            out.owned_operators_.push_back(local);
            out.owned_operators_.push_back(row);
            const auto columns = operator_fields_.find(item.first);
            if (columns != operator_fields_.end())
                out.operator_fields_[name] = columns->second;
            if (columns != operator_fields_.end())
                for (const auto &f : columns->second)
                    if (!names.count(f))
                        out.cross_operators_.insert(name);
        }
    for (const auto &item : loads_)
        if (item.first.rfind(prefix, 0) == 0 && selectedRole(load_rows_, item.first)) {
            const auto name = item.first.substr(prefix.size());
            item.second.GetSubVector(map, out.loads_[name]);
            if (load_rows_.count(item.first))
                out.load_rows_[name] = load_rows_.at(item.first);
        }
    return out;
}
void TransientStepData::requireCompleteRoles(const std::set<std::string> &operators,
                                             const std::set<std::string> &loads) const {
    if (!unrepresented_fields_.empty())
        throw std::runtime_error(
            "Equation balance requires a complete native role decomposition; use integral "
            "conservation and residual checks for local/structured terms");
    for (const auto &term : residual_operators_)
        if (!operators.count(term.first))
            throw std::runtime_error("Equation balance has an unaccounted residual role: " +
                                     term.first);
    for (const auto &term : loads_)
        if (!loads.count(term.first))
            throw std::runtime_error("Equation balance has an unaccounted load role: " +
                                     term.first);
    if (residual_operators_.empty())
        throw std::runtime_error("Equation balance has no residual roles");
}
mfem::Vector TransientStepData::action(const std::string &name, const mfem::Vector &local,
                                       const mfem::Vector &group) const {
    auto row = row_operators_.find(name);
    const auto *op = row == row_operators_.end() ? residualOperator(name) : row->second;
    if (!op)
        throw std::runtime_error("Unknown member residual role: " + name);
    mfem::Vector result;
    op->Mult(row == row_operators_.end() ? local : group, result);
    return result;
}
mfem::Vector TransientStepData::residualAction(const std::string &name, bool old) const {
    return action(name, old ? old_solution_ : solution_,
                  old ? group_old_solution_ : group_solution_);
}
const mfem::Vector &TransientStepData::timeDerivative() const {
    if (!has_time_derivative_)
        throw std::runtime_error("Step data has no time-integrator derivative");
    return time_derivative_;
}
mfem::Vector TransientStepData::timeDerivativeAction(const std::string &name) const {
    return action(name, timeDerivative(), group_time_derivative_);
}
void CompositeEquationLifecycle::add(std::string name, std::shared_ptr<EquationLifecycle> value,
                                     std::vector<std::string> fields, bool equation_view) {
    if (!value)
        return;
    for (const auto &e : entries_)
        if (e.name == name)
            throw std::runtime_error("Duplicate lifecycle member: " + name);
    entries_.push_back({std::move(name), std::move(value), std::move(fields), equation_view});
}
void CompositeEquationLifecycle::each(const std::function<void(const Entry &)> &fn,
                                      bool reverse) const {
    std::string failures;
    for (std::size_t j = 0; j < entries_.size(); ++j) {
        const auto &e = entries_[reverse ? entries_.size() - 1 - j : j];
        bool ok = true;
        try {
            fn(e);
        } catch (const std::exception &error) {
            ok = false;
            failures += e.name + ": " + error.what() + "; ";
        }
        if (!(runtime_ ? runtime_->allTrue(ok) : ok)) {
            if (!reverse)
                throw std::runtime_error("Lifecycle member failed collectively: " + e.name + " " +
                                         failures);
            failures += e.name + " recovery failed on a rank; ";
        }
    }
    if (!failures.empty())
        throw std::runtime_error("Lifecycle recovery incomplete: " + failures);
}
void CompositeEquationLifecycle::invalidateObservations() { for(const auto& entry:entries_)entry.lifecycle->invalidateObservations(); }
bool CompositeEquationLifecycle::requiresStepData() const {
    return std::any_of(entries_.begin(), entries_.end(),
                       [](const auto &entry) { return entry.lifecycle->requiresStepData(); });
}
std::unique_ptr<StateSnapshot> CompositeEquationLifecycle::checkpointState() {
    auto tx = std::make_unique<StateTransaction>();
    each([&](const auto &e) {
        auto s = e.lifecycle->checkpointState();
        if (!s)
            throw std::runtime_error("Lifecycle member has no reversible state contract");
        tx->add(e.name, std::move(s));
    });
    return tx;
}
void CompositeEquationLifecycle::setup(const TimeState &t) {
    each([&](const auto &e) { e.lifecycle->setup(t); });
}
bool CompositeEquationLifecycle::begin(const TimeState &t) {
    each([&](const auto &e) {
        if (!e.lifecycle->begin(t))
            throw std::runtime_error("begin rejected");
    });
    return true;
}
bool CompositeEquationLifecycle::prepare(const TimeState &t) {
    each([&](const auto &e) {
        if (!e.lifecycle->prepare(t))
            throw std::runtime_error("prepare rejected");
    });
    return true;
}
void CompositeEquationLifecycle::before(const TimeState &t) {
    each([&](const auto &e) { e.lifecycle->before(t); });
}
void CompositeEquationLifecycle::after(const TimeState &t, const TransientStepData &d) {
    each([&](const auto &e) {
        if (!e.lifecycle->requiresStepData() || (e.fields.empty() && entries_.size() == 1) ||
            (e.equation_view && e.fields.size() == d.fieldRanges().size() &&
             std::all_of(e.fields.begin(), e.fields.end(),
                         [&](const auto &f) { return d.fieldRanges().count(f); })))
            e.lifecycle->after(t, d);
        else
            e.lifecycle->after(
                t,
                d.member(e.fields, e.equation_view ? std::string{} : memberIdentity(e.name) + "."));
    });
}
void CompositeEquationLifecycle::accept(const TimeState &t) {
    each([&](const auto &e) { e.lifecycle->accept(t); });
}
void CompositeEquationLifecycle::commit(const TimeState &t) {
    each([&](const auto &e) { e.lifecycle->commit(t); });
}
void CompositeEquationLifecycle::resetTrial(const TimeState &t) {
    each([&](const auto &e) { e.lifecycle->resetTrial(t); });
}
void CompositeEquationLifecycle::reject(const TimeState &t) {
    each([&](const auto &e) { e.lifecycle->reject(t); }, true);
}
void CompositeEquationLifecycle::rollback(const TimeState &t) {
    each([&](const auto &e) { e.lifecycle->rollback(t); }, true);
}
void CompositeEquationLifecycle::save(const std::filesystem::path &path) const {
    each([&](const auto &e) {
        auto p = e.name.empty() ? path : path / memberIdentity(e.name);
        std::filesystem::create_directories(p);
        e.lifecycle->save(p);
    });
}
void CompositeEquationLifecycle::load(const std::filesystem::path &path, const TimeState &t) {
    each([&](const auto &e) {
        e.lifecycle->load(e.name.empty() ? path : path / memberIdentity(e.name), t);
    });
}
std::map<std::string, std::string> CompositeEquationLifecycle::checkpointIdentity() const {
    std::map<std::string, std::string> result;
    for (const auto &e : entries_)
        for (const auto &item : e.lifecycle->checkpointIdentity())
            result.emplace((e.name.empty() ? std::string{} : memberIdentity(e.name) + ".") +
                               item.first,
                           item.second);
    return result;
}
std::map<std::string, std::string> CompositeEquationLifecycle::checkpointMetadata() const {
    std::map<std::string, std::string> result;
    for (const auto &e : entries_)
        for (const auto &item : e.lifecycle->checkpointMetadata())
            result.emplace((e.name.empty() ? std::string{} : memberIdentity(e.name) + ".") +
                               item.first,
                           item.second);
    return result;
}
} // namespace Nexus
