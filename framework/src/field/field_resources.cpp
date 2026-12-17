#include "nexus/field/field_resources.hpp"
#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <fstream>
#include <iomanip>
#include <sstream>
namespace Nexus {
FieldResources::FieldResources(SystemConfig config, Field &field, FieldRegistry &fields,
                               RuntimeContext &runtime, ComponentRegistry &registry,
                               CouplingGraph &coupling, CoefficientRegistry &coefficients)
    : config_(std::move(config)), field_(field), runtime_(runtime), registry_(registry),
      coupling_(coupling), coefficients_(coefficients) {
    if (!config_.material_map.empty()) {
        if (!registry_.materialRuntime())
            throw std::runtime_error("Material runtime is not initialized");
        materials_ = std::make_shared<AcceptedMaterialSet>(
            config_, field_, fields, coupling_, *registry_.materialRuntime(), runtime_,
            config_.assembly == "partial" || (config_.assembly == "auto" && runtime_.usesDevice()));
    }
}
ScalarCoefficient &FieldResources::scalar(const std::string &name, double fallback) {
    if (!name.empty()) {
        auto &value =
            coefficients_.scalar(name, field_.space(), field_, coupling_, config_.name, registry_);
        requireCoefficientExecution(value.executionKind(), runtime_.usesDevice(),
                                    config_.assembly != "full", "Field coefficient " + name);
        return value;
    }
    scalars_.push_back(std::make_shared<ConstantScalarCoefficient>(fallback));
    return *scalars_.back();
}
std::shared_ptr<ScalarCoefficient> FieldResources::expression(const std::string &text) {
    auto value = std::make_shared<ExpressionScalarCoefficient>(
        text, std::map<std::string, double>{}, field_.space().GetMesh()->SpaceDimension());
    scalars_.push_back(value);
    return value;
}
std::shared_ptr<QuadratureDataCoefficient>
FieldResources::transferred(const std::string &source, const std::string &quantity) {
    auto &buffer = coupling_.buffer(source, config_.name, quantity);
    auto value = std::make_shared<QuadratureDataCoefficient>(field_.space(), buffer);
    transfers_.push_back(value);
    return value;
}
void FieldResources::attach(EquationPiece &piece) {
    auto self = shared_from_this();
    piece.lifecycle = self;
    piece.lifecycle_equation_view = true;
    piece.prepare = [self](double time) { self->refresh(time); };
    if (materials_)
        piece.dependencies = materials_->dependencies();
}
void FieldResources::attachDiagnostics(EquationPiece &piece,
                                       std::map<PropertyKey, std::string> aliases, StateKey state,
                                       std::string prepared_alias,
                                       std::map<PropertyKey, std::string> output_files) {
    auto self = shared_from_this();
    Observation o;
    o.name = "resources";
    o.result_prefix = "";
    o.event = ObservationEvent::Output;
    o.evaluate = [self, aliases, state, prepared_alias, output_files](double, const FieldRegistry &,
                                                                      const TransientStepData *) {
        std::map<std::string, double> result;
        if (!self->materials_)
            return result;
        auto &materials = *self->materials_;
        result["material_state_generation"] = materials.states().generation();
        result["material_state_revision"] =
            materials.states().has(state) ? materials.states().scalar(state).revision : 0.;
        result["material_" + prepared_alias + "_state_revision"] = self->preparedRevision(state);
        result["material_restart_rebuild_count"] = self->rebuilds();
        result["material_pending"] = materials.pending() ? 1. : 0.;
        for (const auto &alias : aliases) {
            const auto found = materials.acquired().find(alias.first);
            if (found == materials.acquired().end())
                continue;
            const auto &property = *found->second;
            const auto &m = property.metrics();
            const auto prefix = "material_" + alias.second;
            result[prefix + ".property_batch_evaluations"] = m.property_batch_evaluations;
            result[prefix + ".property_evaluated_points"] = m.property_evaluated_points;
            result[prefix + ".state_projection_count"] = m.state_projection_count;
            result[prefix + ".qdata_cache_hits"] = m.qdata_cache_hits;
            result[prefix + ".qdata_cache_misses"] = m.qdata_cache_misses;
            result[prefix + ".qdata_bytes_peak"] = m.qdata_bytes_peak;
            result[prefix + ".host_staging_count"] = m.host_staging_count;
            result[prefix + ".device_parameter_uploads"] = m.device_parameter_uploads;
            result[prefix + ".device_state_uploads"] = m.device_state_uploads;
            result[prefix + ".device_control_flag_downloads"] = m.device_control_flag_downloads;
            result[prefix + "_execution"] =
                property.execution() == PropertyExecution::DeviceNative ? 0.
                : property.execution() == PropertyExecution::HostStaged ? 1.
                                                                        : 2.;
            if (output_files.count(alias.first))
                result[prefix + "_qdata_l2"] = property.data().Norml2();
        }
        return result;
    };
    piece.observations.push_back(std::move(o));
    piece.write = [self, output_files](const std::filesystem::path &component) {
        if (!self->materials_)
            return;
        for (const auto &output : output_files) {
            const auto found = self->materials_->acquired().find(output.first);
            if (found == self->materials_->acquired().end())
                continue;
            std::ostringstream filename;
            filename << self->config_.name << '.' << output.second << ".rank" << std::setfill('0')
                     << std::setw(6) << self->runtime_.rank() << ".qdata";
            std::ofstream stream(component.parent_path() / filename.str());
            stream << std::setprecision(17);
            const auto &data = found->second->data();
            const auto *values = data.HostRead();
            for (int i = 0; i < data.Size(); ++i)
                stream << values[i] << '\n';
            if (!stream)
                throw std::runtime_error("Cannot write property observation data");
        }
    };
}
void FieldResources::refresh(double time) {
    coefficients_.setTime(config_.name, time);
    for (auto &value : scalars_)
        value->setTime(time);
    for (auto &value : transfers_)
        value->refresh();
}
std::unique_ptr<StateSnapshot> FieldResources::checkpointState() {
    auto point = std::make_unique<StateTransaction>();
    const auto revisions = prepared_;
    const auto rebuilds = rebuilds_;
    point->add("resource_metadata", stateSnapshot([this, revisions, rebuilds] {
                   prepared_ = revisions;
                   rebuilds_ = rebuilds;
               }));
    if (materials_)
        point->add("materials", materials_->checkpointState());
    for (auto &v : scalars_)
        point->add("coefficient", v->checkpointState());
    for (auto &v : transfers_)
        point->add("transfer", v->checkpointState());
    return point;
}
void FieldResources::setup(const TimeState &t) {
    coefficients_.setTime(config_.name, t.time);
    if (materials_)
        materials_->initialize();
}
bool FieldResources::prepare(const TimeState &) {
    if (materials_) {
        materials_->prepare();
        for (const auto &b : config_.material_state) {
            StateKey key{b.first, 1};
            if (materials_->states().has(key))
                prepared_[key] = materials_->states().scalar(key).revision;
        }
    }
    return true;
}
void FieldResources::commit(const TimeState &) {
    if (materials_)
        materials_->commit();
}
void FieldResources::rollback(const TimeState &) {
    if (materials_)
        materials_->rollback();
}
std::uint64_t FieldResources::preparedRevision(const StateKey &key) const {
    auto v = prepared_.find(key);
    return v == prepared_.end() ? 0 : v->second;
}
void FieldResources::save(const std::filesystem::path &directory) const {
    std::ofstream field(directory / "field.gf");
    field.precision(17);
    field_.solution().Save(field);
    std::ofstream meta(directory / "state.meta");
    meta << (materials_ ? std::string("NEXUS_FIELD_MATERIAL_V1") : std::string("NEXUS_FIELD_V1")) << '\n'
         << field_.descriptor().order << ' ' << field_.solution().Size() << '\n';
    if (materials_)
        meta << materials_->states().generation() << '\n';
    if (!field || !meta)
        throw std::runtime_error("Cannot save field resource state");
}
void FieldResources::load(const std::filesystem::path &directory, const TimeState &t) {
    coefficients_.setTime(config_.name, t.time);
    std::ifstream input(directory / "field.gf");
    if (!input)
        throw std::runtime_error("Cannot read field checkpoint");
    mfem::GridFunction loaded(field_.space().GetMesh(), input);
    if (loaded.Size() != field_.solution().Size())
        throw std::runtime_error("Field checkpoint size mismatch");
    field_.solution() = loaded;
    std::ifstream meta(directory / "state.meta");
    std::string magic;
    int order = -1, size = -1;
    meta >> magic >> order >> size;
    if (magic != (materials_ ? "NEXUS_FIELD_MATERIAL_V1" : "NEXUS_FIELD_V1") ||
        order != field_.descriptor().order || size != field_.solution().Size())
        throw std::runtime_error("Incompatible field checkpoint metadata");
    if (materials_) {
        std::uint64_t generation = 0;
        if (magic == std::string("NEXUS_FIELD_MATERIAL_V1")) {
            meta >> generation;
            if (!meta || !generation)
                throw std::runtime_error("Invalid material checkpoint generation");
        }
        materials_->rebuild(generation);
        ++rebuilds_;
    }
}
std::map<std::string, std::string> FieldResources::checkpointIdentity() const {
    return materials_ ? materials_->checkpointIdentity() : std::map<std::string, std::string>{};
}
std::map<std::string, std::string> FieldResources::checkpointMetadata() const {
    if (!materials_)
        return {};
    auto values = registry_.materialRuntime()->checkpointMetadata();
    values["state_generation"] = std::to_string(materials_->states().generation());
    values["material_map"] = config_.material_map;
    for (const auto &b : config_.material_state) {
        std::ostringstream source;
        source << std::setprecision(17);
        if (b.second.value)
            source << "uniform:" << *b.second.value;
        else if (!b.second.coupling.empty())
            source << "coupling:" << b.second.coupling << ":" << b.second.source;
        else
            source << b.second.field;
        values["state_source." + b.first] = source.str();
        values["state_unit." + b.first] = b.second.unit;
        values["state_time_level." + b.first] = b.second.time_level;
    }
    for (const auto& property : materials_->acquired()) {
        const auto name = property.first.name + "@" + std::to_string(property.first.version);
        values[name + ".execution"] = toString(property.second->execution());
        values[name + ".staging"] = toString(property.second->stagingPoint());
    }
    return values;
}
} // namespace Nexus
