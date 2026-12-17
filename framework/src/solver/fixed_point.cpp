#include "nexus/solver/fixed_point.hpp"

#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace Nexus {
namespace {

mfem::Vector block(const mfem::Vector& vector, const mfem::Array<int>& offsets, int index)
{
    mfem::Vector view;
    view.MakeRef(const_cast<mfem::Vector&>(vector), offsets[index],
                 offsets[index + 1] - offsets[index]);
    view.UseDevice(true);
    return view;
}

double normSquared(const RuntimeContext& runtime, const Field& field, const mfem::Vector& vector)
{
    const double local = vector * vector;
    return field.isParallel() ? runtime.sum(local) : local;
}

} // namespace

FixedPointControl::FixedPointControl(RuntimeContext& runtime, const CouplingConfig& config,
                                     const std::vector<Field*>& fields)
    : runtime_(runtime), config_(config), relaxation_(config.relaxation)
{
    for (auto* field : fields) {
        if (index_.emplace(field, static_cast<int>(fields_.size())).second) {
            fields_.push_back(field);
        }
    }
    offsets_.SetSize(static_cast<int>(fields_.size()) + 1);
    offsets_[0] = 0;
    for (int i = 0; i < static_cast<int>(fields_.size()); ++i) {
        offsets_[i + 1] = offsets_[i] + fields_[i]->space().GetTrueVSize();
    }
    state_.SetSize(offsets_.Last(), runtime.memoryType());
    state_.UseDevice(true);
}

void FixedPointControl::gather(mfem::Vector& state) const
{
    for (int i = 0; i < static_cast<int>(fields_.size()); ++i) {
        auto view = block(state, offsets_, i);
        fields_[i]->solution().GetTrueDofs(view);
        view.SyncAliasMemory(state);
    }
}

void FixedPointControl::scatter(const mfem::Vector& state) const
{
    for (int i = 0; i < static_cast<int>(fields_.size()); ++i) {
        const auto view = block(state, offsets_, i);
        fields_[i]->solution().SetFromTrueDofs(view);
    }
}

void FixedPointControl::beginSweep()
{
    gather(state_);
    update_ = 0.0;
    defect_ = 0.0;
}

void FixedPointControl::measure(const mfem::Vector& current, int field, double& maximum) const
{
    mfem::Vector delta(current);
    delta -= block(state_, offsets_, field);
    const double numerator = std::sqrt(normSquared(runtime_, *fields_[field], delta));
    const auto scale=config_.field_scales.find(fields_[field]->descriptor().name);
    const double count=fields_[field]->isParallel()?runtime_.sum(double(current.Size())):current.Size();
    const double denominator = scale==config_.field_scales.end() ?
        std::sqrt(normSquared(runtime_, *fields_[field], current)) : scale->second*std::sqrt(count);
    const double relative = numerator / (denominator + 1.0e-30);
    maximum = std::isfinite(relative) ? std::max(maximum, relative)
                                      : std::numeric_limits<double>::infinity();
}

void FixedPointControl::finishFields(const std::vector<Field*>& fields)
{
    if (config_.relaxation_method != "fixed") { return; }
    for (auto* field : fields) {
        const int index = index_.at(field);
        mfem::Vector current;
        field->solution().GetTrueDofs(current);
        measure(current, index, defect_);
        if (relaxation_ != 1.0) {
            current *= relaxation_;
            current.Add(1.0 - relaxation_, block(state_, offsets_, index));
            field->solution().SetFromTrueDofs(current);
        }
        measure(current, index, update_);
    }
}

double FixedPointControl::dot(const mfem::Vector& a, const mfem::Vector& b) const
{
    if(config_.field_scales.empty())return runtime_.sum(a*b);
    double result=0;
    for(int i=0;i<static_cast<int>(fields_.size());++i) {
        const auto found=config_.field_scales.find(fields_[i]->descriptor().name);
        const double scale=found==config_.field_scales.end()?1.:found->second;
        auto x=block(a,offsets_,i),y=block(b,offsets_,i);result+=(x*y)/(scale*scale);
    }
    return runtime_.sum(result);
}

void FixedPointControl::accelerate(const mfem::Vector& defect, mfem::Vector& next)
{
    // Type-II Anderson solves min ||defect - (difference of defects) * gamma||.
    // Orthogonalization drops dependent history without solving a singular system.
    std::vector<mfem::Vector> basis;
    std::vector<mfem::Vector> corrections;
    std::vector<std::vector<double>> triangular;
    for (std::size_t i = 0; i < history_.size(); ++i) {
        const auto& old = history_[i];
        const bool last = i + 1 == history_.size();
        const auto& newer_state = last ? state_ : history_[i + 1].state;
        const auto& newer_defect = last ? defect : history_[i + 1].defect;
        mfem::Vector column(newer_defect);
        column -= old.defect;
        const double initial = std::sqrt(dot(column, column));
        mfem::Vector correction(newer_state);
        correction -= old.state;
        correction.Add(relaxation_, column);
        std::vector<double> coefficients;
        for (const auto& q : basis) {
            const double value = dot(q, column);
            coefficients.push_back(value);
            column.Add(-value, q);
        }
        const double length = std::sqrt(dot(column, column));
        if (!std::isfinite(length) || length <= 1.0e-12 * initial || length == 0.0) {
            continue;
        }
        coefficients.push_back(length);
        triangular.push_back(std::move(coefficients));
        column /= length;
        basis.push_back(std::move(column));
        corrections.push_back(std::move(correction));
    }

    std::vector<double> weights(basis.size());
    for (int i = static_cast<int>(basis.size()) - 1; i >= 0; --i) {
        double value = dot(basis[i], defect);
        for (int j = i + 1; j < static_cast<int>(basis.size()); ++j) {
            value -= triangular[j][i] * weights[j];
        }
        weights[i] = value / triangular[i][i];
        if (!std::isfinite(weights[i]) || std::abs(weights[i]) > 100.0) { return; }
    }
    for (std::size_t i = 0; i < weights.size(); ++i) {
        next.Add(-weights[i], corrections[i]);
    }
}

void FixedPointControl::finishSweep()
{
    if (config_.relaxation_method != "fixed") {
        mfem::Vector current(state_.Size(), runtime_.memoryType());
        current.UseDevice(true);
        gather(current);
        for (int i = 0; i < static_cast<int>(fields_.size()); ++i) {
            measure(block(current, offsets_, i), i, defect_);
        }
        mfem::Vector defect(current);
        defect -= state_;
        if (config_.relaxation_method == "aitken" && !history_.empty()) {
            mfem::Vector change(defect);
            change -= history_.back().defect;
            const double denominator = dot(change, change);
            if (denominator > 1.0e-30) {
                relaxation_ = std::clamp(
                    -relaxation_ * dot(history_.back().defect, change) / denominator, 0.05, 1.0);
            }
        }
        current = state_;
        current.Add(relaxation_, defect);
        if (config_.relaxation_method == "anderson" &&
            runtime_.max(defect_) >= config_.relative_tolerance) {
            accelerate(defect, current);
        }
        for (int i = 0; i < static_cast<int>(fields_.size()); ++i) {
            measure(block(current, offsets_, i), i, update_);
        }
        scatter(current);
        // fixed_sweep shares the unrelaxed sweep map and fixed mixing above,
        // but neither consumes nor retains acceleration history.
        if (config_.relaxation_method != "fixed_sweep") {
            history_.push_back({state_, std::move(defect)});
            const auto depth = config_.relaxation_method == "anderson" ? config_.anderson_depth : 1;
            if (history_.size() > static_cast<std::size_t>(depth)) { history_.pop_front(); }
        }
    }
    defect_ = runtime_.max(defect_);
}

bool FixedPointControl::converged() const
{
    const double error = std::max(defect_, runtime_.max(update_));
    return error < config_.relative_tolerance;
}

} // namespace Nexus
