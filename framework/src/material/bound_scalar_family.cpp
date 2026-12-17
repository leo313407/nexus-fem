#include "nexus/material/bound_scalar_family.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/equation/scalar_product.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
namespace Nexus {
BoundScalarFamily::BoundScalarFamily(const KernelConfig &k, const ContributionContext &c,
                                     std::string input, double uniform,
                                     std::shared_ptr<const LocalResponse> response,
                                     std::vector<std::shared_ptr<ScalarMaterialResponse>> materials)
    : config_(k), fields_(c.fields), runtime_(c.runtime),
      uniform_(uniform), response_(std::move(response)), materials_(std::move(materials)) {
    const auto binding = k.bindings.find(input);
    const mfem::GridFunction *transferred = nullptr;
    DependencyDescriptor dependency;
    dependency.target_system = c.system.name;
    dependency.input = input;
    dependency.origin = "material";
    dependency.term = k.name;

    if (binding != k.bindings.end()) {
        const auto& source = binding->second;
        if (source.value) uniform_ = *source.value;
        else if (!source.coupling.empty()) {
            if (source.time_level != "snapshot")
                throw std::runtime_error("Transferred property families require an explicit Snapshot input");
            transferred = &c.coupling.buffer(source.coupling, c.system.name, source.source);
            int found = 0;
            for (const auto& edge : c.coupling.edges()) if (edge.target_buffer.get() == transferred) {
                ++found;
                dependency.source_system = edge.source_system;
                dependency.source_field = edge.source_field;
                dependency.target_field = edge.target_field;
                dependency.refresh = edge.frequency;
            }
            if (found != 1) throw std::runtime_error("Frozen input requires one unambiguous transfer edge");
            dependency.level = StateLevel::Snapshot;
        } else {
            const auto read = contributionRead(k, input);
            field_ = &c.fields.get(read.field);
            level_ = read.level;
            dependency.source_field = read.field;
            dependency.level = level_;
            dependency.refresh = read.refresh;
        }
    }
    if (field_ && level_ != StateLevel::Current)
        batch_ = std::make_shared<LocalPropertyBatch>(
            response_, std::vector<FieldRead>{contributionRead(k, input)}, c.fields,
            materials_.size());
    else if (transferred)
        batch_ = std::make_shared<LocalPropertyBatch>(
            response_, std::vector<const mfem::GridFunction *>{transferred}, materials_.size());
    if (field_ || transferred)
        dependencies_.push_back(std::move(dependency));
}
const mfem::GridFunction *BoundScalarFamily::source() const {
    if (field_ && level_ == StateLevel::Current)
        return &field_->solution();
    return batch_ ? &batch_->source(0) : nullptr;
}
std::pair<double, double> BoundScalarFamily::bounds() const {
    const auto *value = source();
    return value ? std::make_pair(runtime_.min(value->Min()), runtime_.max(value->Max()))
                 : std::make_pair(uniform_, uniform_);
}
void BoundScalarFamily::capture() {
    if (batch_)
        batch_->capture();
    if (validate_range) {
        const auto range = bounds();
        validate_range(range.first, range.second);
    }
}
void BoundScalarFamily::attach(EquationPiece &p) {
    const auto self = shared_from_this();
    if (batch_) {
        p.defer_compilation = true;
        p.prepare = [self](double) { self->capture(); };
        p.checkpoint = [self] { return self->batch_->checkpointState(); };
    }
    p.dependencies.insert(p.dependencies.end(), dependencies_.begin(), dependencies_.end());
}
void BoundScalarFamily::append(EquationPiece &p, std::string name, std::string test,
                               std::string trial, NumericalTerm kind, int output, double scale) {
    if (output < 0 || output >= int(materials_.size()) ||
        (kind != NumericalTerm::Diffusion && kind != NumericalTerm::Mass))
        throw std::runtime_error("Unsupported scalar property family term");
    if (field_ && level_ == StateLevel::Current) {
        LocalContribution term;
        term.name = std::move(name);
        term.test_field = test;
        term.affine = true;
        term.materials = {bindScalarMaterial("coefficient", materials_[output], config_.bindings,
                                             fields_)};
        const int count = kind == NumericalTerm::Diffusion
                              ? fields_.get(test).space().GetMesh()->SpaceDimension()
                              : 1;
        const auto channel = kind == NumericalTerm::Diffusion ? EvaluationChannel::Gradient
                                                              : EvaluationChannel::Value;
        for (int d = 0; d < count; ++d) {
            FieldRead read;
            read.field = trial;
            read.channel = channel;
            read.component = d;
            term.reads.push_back(read);
            term.tests.push_back({channel, d});
        }
        term.response = scalarGradientProductResponse(count);
        if (scale != 1.)
            term.response = std::make_shared<ScaledLocalResponse>(term.response, scale, count);
        p.local_contributions.push_back(std::move(term));
    } else {
        Contribution term;
        term.name = std::move(name);
        term.test_field = test;
        term.trial_field = trial;
        term.kind = kind;
        term.scale = scale;
        if (batch_) {
            term.coefficient = batch_->coefficient(output);
            term.refresh_on_snapshot = true;
        } else {
            std::vector<double> values(materials_.size());
            response_->evaluatePoint(&uniform_, 0, 1, values.data());
            term.attribute_values.assign(fields_.get(test).space().GetMesh()->attributes.Max(),
                                         values[output]);
        }
        p.contributions.push_back(std::move(term));
    }
}
} // namespace Nexus
