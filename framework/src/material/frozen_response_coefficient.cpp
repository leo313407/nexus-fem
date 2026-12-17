#include "nexus/material/frozen_response_coefficient.hpp"
#include "nexus/config/case_config.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
namespace Nexus {
namespace {
std::unique_ptr<mfem::QuadratureSpace> quadrature(mfem::FiniteElementSpace &space) {
    auto *mesh = space.GetMesh();
    if (!mesh->GetNE())
        return std::make_unique<mfem::QuadratureSpace>(mesh, 2);
    return std::make_unique<mfem::QuadratureSpace>(
        *mesh, mfem::MassIntegrator::GetRule(*space.GetTypicalFE(), *space.GetTypicalFE(),
                                             *mesh->GetTypicalElementTransformation()));
}
} // namespace
FrozenResponseCoefficient::FrozenResponseCoefficient(
    mfem::FiniteElementSpace &target, std::shared_ptr<const LocalResponse> response,
    std::vector<const mfem::GridFunction *> sources)
    : space_(quadrature(target)), data_(*space_), coefficient_(data_),
      batch_(std::make_shared<LocalPropertyBatch>(std::move(response), std::move(sources), 1)) {
    update({0., 1});
}
void FrozenResponseCoefficient::update(const CoefficientUpdateContext &context) {
    setTime(context.time);
    if (context.revision != 0 && context.revision <= revision_)
        return;
    batch_->capture();
    batch_->project(0, data_);
    revision_ = context.revision;
    ++refresh_count_;
}
std::unique_ptr<StateSnapshot> FrozenResponseCoefficient::checkpointState() {
    auto point = std::make_unique<StateTransaction>();
    const auto revision = revision_;
    const double time = coefficient_.GetTime();
    const mfem::Vector data(data_);
    const auto *mesh = space_->GetMesh();
    const auto sequence = mesh->GetSequence(), nodes = mesh->GetNodesSequence();
    point->add("property", batch_->checkpointState());
    point->add("projection", stateSnapshot([this, revision, time, data, mesh, sequence, nodes] {
                   if (space_->GetMesh() != mesh || mesh->GetSequence() != sequence ||
                       mesh->GetNodesSequence() != nodes || data_.Size() != data.Size())
                       throw std::runtime_error(
                           "Frozen response layout changed during transaction");
                   revision_ = revision;
                   setTime(time);
                   data_ = data;
               }));
    return point;
}
} // namespace Nexus

namespace Nexus {
std::unique_ptr<ScalarCoefficient>
bindFrozenCoefficient(const CoefficientConfig &config, mfem::FiniteElementSpace &space,
                      Field &field, CouplingGraph &coupling, const std::string &target,
                      std::vector<FrozenCoefficientInput> inputs,
                      std::shared_ptr<const LocalResponse> response) {
    std::vector<const mfem::GridFunction *> values;
    for (const auto &input : inputs) {
        if (input.dependency.empty()) {
            values.push_back(&field.solution());
            continue;
        }
        const auto found = config.dependencies.find(input.dependency);
        if (found == config.dependencies.end() || found->second.empty())
            throw std::runtime_error("Coefficient " + config.type +
                                     " requires dependency: " + input.dependency);
        values.push_back(input.quantity.empty()
                             ? &coupling.buffer(found->second, target)
                             : &coupling.buffer(found->second, target, input.quantity));
    }
    return std::make_unique<FrozenResponseCoefficient>(space, std::move(response),
                                                       std::move(values));
}
} // namespace Nexus
