#include "nexus/config/case_fingerprint.hpp"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <type_traits>

namespace Nexus {
namespace {

class Fingerprint {
public:
    template <typename T>
    void add(const T& value)
    {
        std::ostringstream text;
        text << std::setprecision(17) << value << '\n';
        addBytes(text.str());
    }

    void addFile(const std::string& path)
    {
        if (path.empty()) { add("procedural-mesh"); return; }
        std::ifstream input(path, std::ios::binary);
        if (!input) { throw std::runtime_error("Cannot fingerprint mesh file: " + path); }
        char buffer[8192];
        while (input) {
            input.read(buffer, sizeof(buffer));
            addBytes(std::string(buffer, static_cast<std::size_t>(input.gcount())));
        }
    }

    std::string value() const
    {
        std::ostringstream output;
        output << std::hex << std::setfill('0') << std::setw(16) << hash_;
        return output.str();
    }

private:
    void addBytes(const std::string& bytes)
    {
        for (const unsigned char byte : bytes) {
            hash_ ^= static_cast<std::uint64_t>(byte);
            hash_ *= 1099511628211ULL;
        }
    }

    std::uint64_t hash_ = 14695981039346656037ULL;
};

bool alternativeLocalILU(const SolverConfig& solver)
{
    const auto& c = solver.local_ilu;
    return solver.preconditioner == "local_ilu" &&
        (c.fill_level != 1 || c.reordering != "rcm" || c.triangular_solve != "direct");
}

void addLocalILU(Fingerprint& fingerprint, const SolverConfig& solver)
{
    if (!alternativeLocalILU(solver)) return;
    const auto& c = solver.local_ilu;
    fingerprint.add("local_ilu_controls_v1");
    fingerprint.add(c.fill_level);
    fingerprint.add(c.reordering);
    fingerprint.add(c.triangular_solve);
    if (c.triangular_solve == "iterative") {
        fingerprint.add(c.lower_iterations);
        fingerprint.add(c.upper_iterations);
    }
}

template <typename T>
void addVector(Fingerprint& fingerprint, const std::vector<T>& values)
{
    fingerprint.add(values.size());
    for (const auto& value : values) { fingerprint.add(value); }
}

void addParameters(Fingerprint& fingerprint, const ComponentParameters& parameters)
{
    fingerprint.add(parameters.size());
    for (const auto& [name, value] : parameters) {
        fingerprint.add(name);
        fingerprint.add(value.index());
        std::visit([&](const auto& typed_value) {
            using Value = std::decay_t<decltype(typed_value)>;
            if constexpr (std::is_same_v<Value, std::vector<double>>) {
                addVector(fingerprint, typed_value);
            } else {
                fingerprint.add(typed_value);
            }
        }, value);
    }
}

void addBinding(Fingerprint& f, const MaterialStateConfig& b)
{
    f.add(bool(b.value)); if(b.value) f.add(*b.value);
    f.add(b.field); f.add(b.source); f.add(b.coupling); f.add(b.unit);
    f.add(b.time_level); f.add(b.component); f.add(b.refresh);
}

void addCoefficient(Fingerprint& f, const CoefficientConfig& c)
{
    f.add(c.name); f.add(c.type); f.add(c.expression); f.add(c.value);
    f.add(c.file); f.add(c.table_reference); addVector(f,c.axes);
    f.add(c.interpolation); f.add(c.extrapolation); f.addFile(c.file);
    f.add(c.table_axis_values.size());
    for(const auto& axis:c.table_axis_values) addVector(f,axis);
    addVector(f,c.table_values);
    f.add(c.dependencies.size());
    for(const auto& [key,value]:c.dependencies){f.add(key);f.add(value);}
    f.add(c.field_dependencies.size());
    for(const auto& [key,value]:c.field_dependencies){
        f.add(key);f.add(value.system);f.add(value.field);f.add(value.purpose);
        f.add(value.time_level);f.add(value.input);
    }
    f.add(c.parameters.size());
    for(const auto& [key,value]:c.parameters){f.add(key);f.add(value);}
    addVector(f,c.depends_on);
}

void addForm(Fingerprint& f, const EquationConfig& e)
{
    f.add(e.local_algebra); addVector(f,e.fields); addVector(f,e.zero_mean_fields);
    f.add(e.saddle_blocks.size());
    for(const auto& b:e.saddle_blocks){f.add(b.first);f.add(b.second);}
    auto item=[&](const KernelConfig& k){
        f.add(k.name);f.add(k.type);f.add(k.test_field);f.add(k.output_field);f.add(k.trial_field);f.add(k.trial_state);
        f.add(k.coefficient_name);addCoefficient(f,k.coefficient);
        f.add(k.scale);f.add(k.transpose);f.add(k.time_derivative);f.add(k.diagnostic_group);
        f.add(k.representation);f.add(k.mixing_precision);f.add(k.preconditioning);f.add(k.integration_order);f.add(k.integration_rule);
        addVector(f,k.fields);addVector(f,k.attributes);addParameters(f,k.parameters);f.add(k.material_map);
        f.add(k.bindings.size());for(const auto& [name,b]:k.bindings){f.add(name);addBinding(f,b);}
        f.add(k.material_state.size());for(const auto& [name,b]:k.material_state){f.add(name);addBinding(f,b);}
    };
    f.add(e.kernels.size());for(const auto& k:e.kernels)item(k);
    f.add(e.observables.size());for(const auto& k:e.observables)item(k);
    f.add(e.boundary_conditions.size());
    for(const auto& b:e.boundary_conditions){
        f.add(b.name);f.add(b.type);f.add(b.field);addVector(f,b.fields);f.add(b.coefficient);
        addVector(f,b.attributes);f.add(b.value);f.add(b.h);f.add(b.exterior_value);
        f.add(b.unit);f.add(b.exterior_unit);addVector(f,b.vector_value);addParameters(f,b.parameters);
        f.add(b.material_map);f.add(b.integration_order);f.add(b.integration_rule);
        f.add(b.bindings.size());for(const auto& [name,v]:b.bindings){f.add(name);addBinding(f,v);}
        f.add(b.material_state.size());for(const auto& [name,v]:b.material_state){f.add(name);addBinding(f,v);}
    }
}

} // namespace

std::string physicsFingerprint(const CaseConfig& config)
{
    Fingerprint fingerprint;
    fingerprint.add("NEXUS_PHYSICS_FINGERPRINT_V3");
    fingerprint.add(config.version);
    addVector(fingerprint, config.modules);
    fingerprint.add(config.meshes.size());
    for (const auto& mesh : config.meshes) {
        fingerprint.add(mesh.name);
        fingerprint.add(mesh.file.empty() ? std::string("procedural") : std::filesystem::path(mesh.file).filename().string());
        fingerprint.add(mesh.nx);
        fingerprint.add(mesh.ny);
        fingerprint.add(mesh.lx);
        fingerprint.add(mesh.ly);
        fingerprint.add(mesh.refinement_steps);
        fingerprint.add(mesh.parallel);
        fingerprint.addFile(mesh.file);
    }
    fingerprint.add(config.fields.size());
    for (const auto& field : config.fields) {
        fingerprint.add(field.name);
        fingerprint.add(field.mesh);
        fingerprint.add(field.family);
        fingerprint.add(field.order);
        fingerprint.add(field.components);
        fingerprint.add(field.initial_value);
        if(!field.initial_function.empty()){fingerprint.add("initial_function_v1");fingerprint.add(field.initial_function);}
        if(!field.quantity.empty()||!field.unit.empty()){fingerprint.add("field_quantity_v1");fingerprint.add(field.quantity);fingerprint.add(field.unit);}
    }
    fingerprint.add("MATERIALS_V1");
    fingerprint.add(config.materials.size());
    for (const auto& material : config.materials) {
        fingerprint.add(material.id);
        fingerprint.add(material.name);
        fingerprint.add(material.model);
        fingerprint.add(material.phase);
        addVector(fingerprint, material.allowed_phases);
        fingerprint.add(material.composition_basis); fingerprint.add(material.composition_source);
        for (const auto& [name, fraction] : material.composition) { fingerprint.add(name); fingerprint.add(fraction); }
        for (const auto& [key, value] : material.metadata) { fingerprint.add(key); fingerprint.add(value); }
        fingerprint.add(material.properties.size());
        for (const auto& [key, property] : material.properties) {
            fingerprint.add(key);
            fingerprint.add(property.provider);
            fingerprint.add(property.unit);
            fingerprint.add(property.value);
            fingerprint.add(property.execution);
            fingerprint.add(property.staging);
            fingerprint.add(property.provider_version);
            fingerprint.add(property.has_value);
            if (property.valid_range) {fingerprint.add(property.valid_range->first);fingerprint.add(property.valid_range->second);}
            for (const auto& [parameter,unit] : property.parameter_units) {fingerprint.add(parameter);fingerprint.add(unit);}
            fingerprint.add(property.parameters.size());
            for (const auto& [parameter, value] : property.parameters) {
                fingerprint.add(parameter);
                fingerprint.add(value);
            }
            for (const auto& [parameter, value] : property.string_parameters) {
                fingerprint.add(parameter);
                fingerprint.add(value);
            }
        }
    }
    fingerprint.add(config.material_maps.size());
    for (const auto& map : config.material_maps) {
        fingerprint.add(map.name);
        fingerprint.add(map.mesh);
        fingerprint.add(map.assignments.size());
        for (const auto& assignment : map.assignments) {
            fingerprint.add(assignment.material);
            addVector(fingerprint, assignment.attributes);
        }
    }
    fingerprint.add(config.coefficients.size());
    for (const auto& coefficient : config.coefficients) addCoefficient(fingerprint,coefficient);
    fingerprint.add(config.systems.size());
    for (const auto& system : config.systems) {
        fingerprint.add(system.name);
        fingerprint.add(system.type);
        fingerprint.add(system.assembly);
        fingerprint.add(system.material_map);
        fingerprint.add(system.source_unit);
        fingerprint.add(system.material_state.size());
        for(const auto& [name,b]:system.material_state){fingerprint.add(name);addBinding(fingerprint,b);}
        fingerprint.add(system.bindings.size());
        for(const auto& [name,b]:system.bindings){fingerprint.add(name);addBinding(fingerprint,b);}
        fingerprint.add(system.solver.type);
        fingerprint.add(system.solver.preconditioner);
        fingerprint.add(system.solver.relative_tolerance);
        fingerprint.add(system.solver.absolute_tolerance);
        fingerprint.add(system.solver.mass_relative_tolerance);
        fingerprint.add(system.solver.pressure_relative_tolerance);
        fingerprint.add(system.solver.helmholtz_relative_tolerance);
        fingerprint.add(system.solver.max_iterations);
        fingerprint.add(system.solver.krylov_dimension);
        fingerprint.add(system.solver.chebyshev_order);
        addLocalILU(fingerprint, system.solver);
        addForm(fingerprint,system.equation);
        if (!system.parameters.empty()) { fingerprint.add("equation_parameters_v1"); addParameters(fingerprint, system.parameters); }
        addParameters(fingerprint, system.execution);
        if(system.composition){fingerprint.add("DECLARATIVE_COMPOSITION_V1");const auto& c=*system.composition;fingerprint.add(c.eigenproblem);fingerprint.add(c.initial_state);addForm(fingerprint,c.left);addForm(fingerprint,c.right);addForm(fingerprint,c.normalization);fingerprint.add(c.normalization_value);addParameters(fingerprint,c.eigen_options);addVector(fingerprint,c.audit_combination);addForm(fingerprint,c.equilibrium);addVector(fingerprint,c.scale_by_eigenvalue);addVector(fingerprint,c.equilibrium_scale_by_eigenvalue);}
    }
    fingerprint.add(config.coupling.scheme);
    fingerprint.add(config.coupling.max_iterations);
    fingerprint.add(config.coupling.relative_tolerance);
    fingerprint.add(config.coupling.relaxation);
    fingerprint.add(config.coupling.relaxation_method);
    if (config.coupling.relaxation_method == "anderson") {
        fingerprint.add(config.coupling.anderson_depth);
    }
    fingerprint.add(config.coupling.field_scales.size());
    for(const auto& scale:config.coupling.field_scales){fingerprint.add(scale.first);fingerprint.add(scale.second);}
    addVector(fingerprint,config.solve.initialize);
    fingerprint.add(config.coupling.mesh_relation);
    fingerprint.add(config.coupling.transfers.size());
    for (const auto& transfer : config.coupling.transfers) {
        fingerprint.add(transfer.source);
        fingerprint.add(transfer.target);
        fingerprint.add(transfer.source_field);
        fingerprint.add(transfer.target_field);
        if(!transfer.input.empty()){fingerprint.add("transfer_input_v1");fingerprint.add(transfer.input);}
        fingerprint.add(transfer.purpose);
        fingerprint.add(transfer.frequency);
        fingerprint.add(transfer.method);
        fingerprint.add(transfer.conservation);
        fingerprint.add(transfer.outside_policy);
        fingerprint.add(transfer.outside_value);
        addVector(fingerprint, transfer.source_boundary_attributes);
        addVector(fingerprint, transfer.target_boundary_attributes);
    }
    fingerprint.add(config.solve.mode);
    if (config.solve.initial_state != "none") {
        fingerprint.add("solve_initial_state_v1");
        fingerprint.add(config.solve.initial_state);
    }
    for (const auto& group : config.solve.groups) {
        if (group.solver && alternativeLocalILU(*group.solver)) {
            fingerprint.add("group_local_ilu." + group.name);
            addLocalILU(fingerprint, *group.solver);
        }
        const std::string forcing = group.newton.forcing_term.value_or("constant");
        const int reuse = group.newton.preconditioner_reuse_solves.value_or(1);
        if (forcing != "constant" || reuse > 1) {
            fingerprint.add("group_newton_p2_v1");
            fingerprint.add(group.name);
            fingerprint.add(forcing);
            if (forcing == "eisenstat_walker") {
                fingerprint.add(group.newton.forcing_eta_initial.value_or(0.1));
                fingerprint.add(group.newton.forcing_eta_max.value_or(0.9));
                fingerprint.add(group.newton.forcing_gamma.value_or(0.9));
                fingerprint.add(group.newton.forcing_alpha.value_or(2.0));
            }
            fingerprint.add(reuse);
        }
    }
    fingerprint.add(config.solve.eigenvalue.method);
    fingerprint.add(config.solve.eigenvalue.max_iterations);
    fingerprint.add(config.solve.eigenvalue.eigenvalue_tolerance);
    fingerprint.add(config.solve.eigenvalue.residual_tolerance);
    fingerprint.add(config.solve.eigenvalue.initial_eigenvalue);
    fingerprint.add(config.solve.eigenvalue.print_level);
    fingerprint.add(config.time.dt);
    const auto& pseudo=config.time.pseudo;fingerprint.add(pseudo.enabled);
    if(pseudo.enabled) {
        fingerprint.add(pseudo.residual_tolerance);fingerprint.add(pseudo.update_tolerance);fingerprint.add(pseudo.balance_tolerance);
        fingerprint.add(pseudo.min_dt);fingerprint.add(pseudo.max_dt);fingerprint.add(pseudo.growth);fingerprint.add(pseudo.shrink);fingerprint.add(pseudo.max_retries);
    }
    return fingerprint.value();
}

} // namespace Nexus
