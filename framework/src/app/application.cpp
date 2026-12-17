#include "nexus/runtime/performance.hpp"
#include "nexus/app/application.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/config/case_fingerprint.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/discretization/discrete_plan.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <stdexcept>

namespace Nexus {
namespace {

std::string escape(const std::string& value)
{
    std::string result;
    for (char c : value) {
        if (c == '\\' || c == '"') { result.push_back('\\'); }
        result.push_back(c);
    }
    return result;
}

double globalTrueDofNorm(const Field& field, const RuntimeContext& runtime)
{
    if (!field.isParallel()) { return field.solution().Norml2(); }
    mfem::Vector true_dofs;
    field.parSolution().GetTrueDofs(true_dofs);
    return std::sqrt(runtime.sum(true_dofs * true_dofs));
}

long long globalTrueDofs(const Field& field, const RuntimeContext& runtime)
{
    const long long local = field.space().GetTrueVSize();
    return field.isParallel() ? runtime.sum(local) : local;
}

struct AggregatedSystemMetrics {
    long long local_dofs = 0;
    long long local_dofs_min = 0;
    long long local_dofs_max = 0;
    long long global_true_dofs = 0;
    long long local_total_dofs = 0;
    long long local_total_dofs_min = 0;
    long long local_total_dofs_max = 0;
    long long global_total_true_dofs = 0;
    double field_global_true_l2_norm = 0.0;
    long long solve_calls = 0;
    long long linear_iterations = 0;
    double assembly_seconds = 0.0;
    double solve_seconds = 0.0;
    double final_norm = 0.0;
    std::map<std::string, double> diagnostics;
};

} // namespace

Application::Application(CaseConfig config, RuntimeContext& runtime, std::string case_path,
                         ModuleRegistrar registrar)
    : config_(std::move(config)), runtime_(runtime), case_path_(std::move(case_path)),
      coefficients_(config_.coefficients)
{
    if (!registrar) { throw std::runtime_error("Application requires an explicit module registrar"); }
    components_.setMaterialRuntime(&material_runtime_);
    registrar(components_);
}

const SystemConfig& Application::systemConfig(const std::string& name) const
{
    for (const auto& system : config_.systems) { if (system.name == name) { return system; } }
    throw std::runtime_error("Unknown system: " + name);
}

void Application::setup()
{
    PerformanceScope data_setup("setup.data");
    for (const auto& module : config_.modules) { components_.requireModule(module); }
    for (const auto& mesh : config_.meshes) { meshes_.create(mesh, runtime_.communicator()); }
    material_runtime_.initialize(config_, meshes_.entries(), runtime_.communicator());
    for (const auto& field : config_.fields) { fields_.create(field, meshes_); }
    std::map<std::string,std::map<std::string,std::string>> initial_revisions;
    for(const auto& descriptor:config_.fields)if(!descriptor.initial_function.empty()) {
        auto& field=fields_.get(descriptor.name);
        if(descriptor.components!=1||(descriptor.family!="H1"&&descriptor.family!="L2"))throw std::runtime_error("initial_function requires a scalar H1 or L2 field");
        auto found=std::find_if(config_.coefficients.begin(),config_.coefficients.end(),[&](const auto& value){return value.name==descriptor.initial_function;});
        if(found==config_.coefficients.end()||!found->dependencies.empty()||!found->depends_on.empty()||!found->field_dependencies.empty())
            throw std::runtime_error("initial_function must name a prescribed Function without field dependencies");
        auto value=components_.buildCoefficient(*found,field.space(),field,coupling_,"initial:"+descriptor.name);
        if(!value->prescribedFunction())throw std::runtime_error("initial_function requires a registered ScalarFunction");
        value->setTime(config_.time.initial);field.solution().ProjectCoefficient(value->coefficient());
        field.acceptCurrent(); // Prescribed initial state initializes both Current and Accepted.
        initial_revisions[descriptor.name]=value->formulaRevisions();
    }
    for (const auto& system : config_.systems) {
        system_fields_.emplace(system.name, system.equation.fields.front());
    }
    coupling_.bindFields(fields_);
    setupCoupling();
    data_setup.stop();
    // Declare every common equation exactly once. No numerical plan exists yet.
    std::map<std::string, EquationDefinition> declarations;
    std::map<std::string,std::string> parent;
    std::map<std::string,const SolveConfig::Group*> explicit_members;
    for(const auto& system:config_.systems) {
        PerformanceScope declaration("setup.declaration");
        parent[system.name]=system.name;
        if(components_.hasEquation(system.type)) {
            auto d=components_.declareEquation(system,fields_,runtime_,coupling_,coefficients_);
            if(std::set<std::string>(d.fields.begin(),d.fields.end())!=std::set<std::string>(system.equation.fields.begin(),system.equation.fields.end()))
                throw std::runtime_error("Declared equation fields differ from configured ownership: "+system.name);
            for(const auto& field:d.fields)for(const auto& v:initial_revisions[field]) {
                const auto added=d.formula_revisions.emplace(v);if(!added.second&&added.first->second!=v.second)throw std::runtime_error("Conflicting initial function revision");
            }
            declarations.emplace(system.name,std::move(d));
        }
    }
    // Workflow roles come from declarations, including explicit initialization roles.
    // No module or problem name is a numerical role selector.
    const SystemConfig* eigen_config=nullptr;const EigenProblemDefinition* eigen_definition=nullptr;
    for(const auto& system:config_.systems){auto d=declarations.find(system.name);if(d!=declarations.end()&&d->second.eigenproblem){eigen_config=&system;eigen_definition=d->second.eigenproblem.get();break;}}
    if (config_.solve.initial_state == "steady") {
        for (const auto& [name, decl] : declarations) {
            if (decl.initial_state) {
                throw std::runtime_error(
                    "solve.initial_state=steady cannot be combined with equation initial_state: " + name);
            }
        }
    }
    if(config_.solve.automatic_mode&&std::any_of(declarations.begin(),declarations.end(),[](const auto& d){return d.second.preferred_workflow=="eigenvalue";})){config_.solve.mode="eigenvalue";config_.time.enabled=false;}
    if(eigen_config&&eigen_definition){auto explicit_option=[&](const char* name){return std::find(config_.solve.explicit_eigen_options.begin(),config_.solve.explicit_eigen_options.end(),name)!=config_.solve.explicit_eigen_options.end();};
        auto declared=[&](const char* name){return std::find(eigen_definition->configured_options.begin(),eigen_definition->configured_options.end(),name)!=eigen_definition->configured_options.end();};
        auto& options=config_.solve.eigenvalue;const auto& values=eigen_definition->options;
        if(!explicit_option("max_iterations"))options.max_iterations=declared("max_iterations")?values.max_iterations:systemInteger(*eigen_config,"eigen_max_iterations",options.max_iterations);
        if(!explicit_option("eigenvalue_tolerance"))options.eigenvalue_tolerance=declared("eigenvalue_tolerance")?values.eigenvalue_tolerance:systemReal(*eigen_config,"eigenvalue_tolerance",options.eigenvalue_tolerance);
        if(!explicit_option("residual_tolerance"))options.residual_tolerance=declared("residual_tolerance")?values.residual_tolerance:systemReal(*eigen_config,"eigen_residual_tolerance",options.residual_tolerance);
        if(!explicit_option("initial_eigenvalue"))options.initial_eigenvalue=declared("initial_eigenvalue")?values.initial_eigenvalue:systemReal(*eigen_config,"eigen_initial_value",options.initial_eigenvalue);
        if(!explicit_option("print_level"))options.print_level=declared("print_level")?values.print_level:eigen_config->solver.print_level;
        if(options.max_iterations<=0||options.eigenvalue_tolerance<=0||options.residual_tolerance<=0||options.initial_eigenvalue<=0||!std::isfinite(options.eigenvalue_tolerance)||!std::isfinite(options.residual_tolerance)||!std::isfinite(options.initial_eigenvalue))throw std::runtime_error("Invalid declared eigenproblem convergence controls");
    }
    collectDependencies();
    // A prescribed initial field may be read without being an equation row.
    // Its Function formula still contributes to the consuming checkpoint identity.
    for (const auto& dependency : dependencies_) {
        const auto target = declarations.find(dependency.target_system);
        const auto source = initial_revisions.find(dependency.source_field);
        if (target == declarations.end() || source == initial_revisions.end()) continue;
        for (const auto& revision : source->second) {
            const auto added = target->second.formula_revisions.emplace(revision);
            if (!added.second && added.first->second != revision.second)
                throw std::runtime_error("Conflicting input initial Function revision");
        }
    }
    if(!config_.solve.initialize.empty()) {
        PerformanceScope consistency("setup.initial_consistency");
        StateTransaction transaction;
        for(const auto& field:fields_.entries())transaction.add(field.first,field.second->checkpointState());
        // Impose every prescribed boundary before evaluating any material or
        // algebraic initial equation. Interior user values remain untouched.
        EquationDefinition boundary;
        for(const auto& field:fields_.entries())boundary.fields.push_back(field.first);
        for(const auto& item:declarations)boundary.essential.insert(boundary.essential.end(),item.second.essential.begin(),item.second.essential.end());
        DiscretePlan constraints(boundary,fields_,runtime_,runtime_.usesDevice()?"partial":"full",{},"initial_boundaries");
        mfem::Vector state,values;constraints.gather(state);constraints.prescribed().GetSubVector(constraints.essential(),values);
        state.SetSubVector(constraints.essential(),values);constraints.publish(state);
        for(const auto& name:config_.solve.initialize) {
            const auto found=declarations.find(name);
            if(found==declarations.end()||found->second.lifecycle||found->second.eigenproblem)
                throw std::runtime_error("Initial consistency requires a stateless common equation: "+name);
            auto definition=found->second;
            definition.accepted_metrics.clear();definition.integral_observables.clear();
            definition.observe_accepted={};definition.observe_values={};definition.write_diagnostics={};
            definition.contributions.erase(std::remove_if(definition.contributions.begin(),definition.contributions.end(),[](const auto& c){return c.time_derivative;}),definition.contributions.end());
            definition.local_contributions.erase(std::remove_if(definition.local_contributions.begin(),definition.local_contributions.end(),[](const auto& c){return c.time_derivative;}),definition.local_contributions.end());
            const std::set<std::string> owned(definition.fields.begin(),definition.fields.end());
            auto freeze=[&](FieldRead& read){if(read.level==StateLevel::Current&&!owned.count(read.field)){read.level=StateLevel::Snapshot;read.refresh="subsolve";}};
            for(auto& c:definition.local_contributions) {
                for(auto& r:c.reads)freeze(r);
                for(auto& material:c.materials)for(auto& input:material.inputs)freeze(input.second.read);
            }
            for(auto& c:definition.contributions)if(!c.trial_field.empty()&&!owned.count(c.trial_field)&&c.trial_state==StateLevel::Current)c.trial_state=StateLevel::Snapshot;
            auto config=systemConfig(name);config.name=name+".initial_consistency";
            auto system=buildEquationSystem(config,std::move(definition),fields_,runtime_,false);
            if(!system->solve())throw std::runtime_error("Initial consistency solve failed: "+name);
            found->second.constant_metrics["initial_consistency.solve_calls"]=system->statistics().calls;
            found->second.constant_metrics["initial_consistency.final_linear_norm"]=system->statistics().final_norm;
        }
        for(const auto& field:fields_.entries())field.second->acceptCurrent();
        transaction.release();
    }
    std::vector<ScheduleNode> declared_nodes;
    for(const auto& system:config_.systems)declared_nodes.push_back({system.name,{system.name},false});
    declaration_graph_=DependencySchedule::build(std::move(declared_nodes),dependencies_);
    std::function<std::string(const std::string&)> root=[&](const auto& name)->std::string {
        auto it=parent.find(name);if(it==parent.end())throw std::runtime_error("Unknown solve-group equation: "+name);
        return it->second==name?name:it->second=root(it->second);
    };
    for(const auto& group:config_.solve.groups) {
        if(config_.solve.mode!="steady" && config_.solve.mode!="transient")throw std::runtime_error("Explicit solve groups require a steady or transient workflow");
        for(const auto& name:group.equations) {
            if(!explicit_members.emplace(name,&group).second)throw std::runtime_error("Equation belongs to multiple solve groups: "+name);
            parent[root(name)]=root(group.equations.front());
        }
    }
    // Required Current material inputs cannot be silently turned into partition
    // snapshots. Select a common group before its weak forms are compiled.
    for(const auto& d:dependencies_)if(d.phase=="solve" && d.require_current_owner && d.level==StateLevel::Current && !d.source_system.empty() && root(d.source_system)!=root(d.target_system)) {
        if(explicit_members.count(d.source_system)||explicit_members.count(d.target_system))
            throw std::runtime_error("Current material dependency crosses an explicit solve-group boundary; include both equations in one group: "+d.source_system+" -> "+d.target_system);
        parent[root(d.target_system)]=root(d.source_system);
    }
    std::vector<SolveConfig::Group> groups;
    std::map<std::string,std::size_t> selected;
    for(const auto& system:config_.systems) {
        const auto r=root(system.name);auto found=selected.find(r);
        if(found==selected.end()){selected[r]=groups.size();SolveConfig::Group group;group.name=system.name;groups.push_back(std::move(group));}
        groups[selected[r]].equations.push_back(system.name);
    }
    std::vector<ScheduleNode> nodes;
    std::set<std::string> names;
    for(auto& group:groups) {
        const auto explicit_group=explicit_members.find(group.equations.front());
        if(explicit_group!=explicit_members.end())group=*explicit_group->second;
        else if(group.equations.size()>1) {
            group.name="group";for(const auto& member:group.equations)group.name+="/"+member;
        }
        if(!names.insert(group.name).second)throw std::runtime_error("Duplicate compiled solve-group name: "+group.name);
        ScheduleNode node;node.name=group.name;node.members=group.equations;
        nodes.push_back(std::move(node));
    }
    for(const auto& edge:coupling_.edges())if(root(edge.source_system)==root(edge.target_system)) {
        const bool single_self=edge.source_system==edge.target_system&&groups[selected.at(root(edge.source_system))].equations.size()==1;
        if(!single_self)throw std::runtime_error("Transfer derivatives inside a monolithic solve group are unsupported: "+edge.identity());
    }
    schedule_=DependencySchedule::build(std::move(nodes),dependencies_);
    // Initial-state numerical work also respects declared producer order; an
    // initialization cycle has no supported fixed-point lifecycle in this batch.
    auto initialization_dependencies=dependencies_;
    for(auto& d:initialization_dependencies)d.phase=d.phase=="initialization"?"solve":"observation";
    const auto initialization_schedule=DependencySchedule::build(schedule_.nodes,initialization_dependencies);
    if(initialization_schedule.hasCycle())throw std::runtime_error("Cyclic initialization dependencies require an explicit whole-group initial state");
    // Compile only after ownership, grouping and scheduling have been fixed.
    systems_.resize(groups.size());
    for(const auto& block:initialization_schedule.blocks)for(auto index:block.nodes) {
        PerformanceScope compilation("setup.compilation");
        const auto& group=groups[index];
        if(group.equations.size()==1 && !explicit_members.count(group.equations.front())) {
            const auto& config=systemConfig(group.equations.front());
            auto d=declarations.find(config.name);
            if(d==declarations.end())systems_[index]=components_.buildSystem(config,fields_,runtime_,coupling_,coefficients_);
            else {const bool transient=components_.equationTransient(config.type)||hasTimeStorage(d->second);systems_[index]=buildEquationSystem(config,std::move(d->second),fields_,runtime_,transient);}
        } else {
            std::vector<const SystemConfig*> configs;std::vector<EquationDefinition> definitions;bool transient=false;
            for(const auto& name:group.equations) {
                const auto& config=systemConfig(name);auto d=declarations.find(name);
                if(d==declarations.end())throw std::runtime_error("Solve group requires common equation declarations: "+name);
                transient=transient||components_.equationTransient(config.type)||hasTimeStorage(d->second);configs.push_back(&config);definitions.push_back(std::move(d->second));
            }
            systems_[index]=buildEquationGroup(group,configs,std::move(definitions),fields_,runtime_,transient);
        }
    }
    // Retained Navier/Stokes builders can register coefficient metadata during numerical
    // construction. Their graph coverage was conservatively supplied by transfers.
    collectDependencies();
    const auto verified=DependencySchedule::build(schedule_.nodes,dependencies_);
    for(const auto& edge:verified.edges)if(std::find(schedule_.edges.begin(),schedule_.edges.end(),edge)==schedule_.edges.end())
        throw std::runtime_error("Opaque system introduced an undeclared scheduling dependency; declare its transfer before compilation");
    if (config_.output.file_visualization.interval == 0) {
        config_.output.file_visualization.interval = config_.time.output_interval;
    }
    paraview_writer_ = std::make_unique<ParaViewWriter>(
        config_.output.file_visualization, config_.output.directory,
        runtime_, meshes_, fields_);
}

void Application::setupCoupling()
{
    auto addEdge = [&](const std::string& source_system, const std::string& target_system,
                       std::string source_field_name, std::string target_field_name,
                       const std::string& purpose, const std::string& frequency,
                       std::string method, std::string conservation,
                       std::string outside_policy, double outside_value,
                       const std::vector<int>& target_boundary_attributes,
                       const std::vector<int>& source_boundary_attributes,
                       bool explicit_rule, const std::string& input) {

        const auto source_found = system_fields_.find(source_system);
        const auto target_found = system_fields_.find(target_system);
        if (source_found == system_fields_.end()) { throw std::runtime_error("Unknown coupling source system: " + source_system); }
        if (target_found == system_fields_.end()) { throw std::runtime_error("Unknown coupling target system: " + target_system); }
        if (source_field_name.empty()) {
            if(systemConfig(source_system).equation.fields.size()!=1)throw std::runtime_error("Multi-field transfer requires source_field: "+source_system);
            source_field_name = source_found->second;
        }
        if (target_field_name.empty()) {
            if(systemConfig(target_system).equation.fields.size()!=1)throw std::runtime_error("Multi-field transfer requires target_field: "+target_system);
            target_field_name = target_found->second;
        }
        const auto& owned=systemConfig(source_system).equation.fields;
        if(std::find(owned.begin(),owned.end(),source_field_name)==owned.end())throw std::runtime_error("Transfer source field is not owned by source system: "+source_field_name);
        // The target field chooses the consumer space; it may be an auxiliary input field.
        Field& source = fields_.get(source_field_name);
        Field& target = fields_.get(target_field_name);
        const bool same = meshes_.sameTopology(source.descriptor().mesh, target.descriptor().mesh);
        if (method == "auto") {
            if (explicit_rule) { method = same ? "same_topology" : "gslib_nodal"; }
            else if (config_.coupling.mesh_relation == "nonmatching") { method = "gslib_nodal"; }
            else if (config_.coupling.mesh_relation == "same_topology") { method = "same_topology"; }
            else { method = same ? "same_topology" : "gslib_nodal"; }
        }
        if (method == "same_topology" && !same) {
            throw std::runtime_error("Coupling declared same_topology but meshes differ: " +
                                     source.descriptor().mesh + " -> " + target.descriptor().mesh);
        }
        const ConservationMode conservation_mode = conservation == "global_integral"
            ? ConservationMode::GlobalIntegral : conservation == "interface_flux"
            ? ConservationMode::InterfaceFlux : ConservationMode::None;
        std::unique_ptr<TransferOperator> transfer;
        if (method == "same_topology") {
            transfer = std::make_unique<SameTopologyTransfer>(conservation_mode);
        } else if (method == "boundary_trace") {
            if (conservation_mode != ConservationMode::None) {
                throw std::runtime_error(
                    "boundary_trace does not implement flux conservation; conservation must be none");
            }
            transfer = std::make_unique<BoundaryTraceTransfer>(
                target_boundary_attributes);
        } else if (method == "interface_flux") {
            if (conservation_mode != ConservationMode::InterfaceFlux) {
                throw std::runtime_error(
                    "interface_flux requires conservation=interface_flux");
            }
            transfer = std::make_unique<InterfaceFluxTransfer>(
                source_boundary_attributes, target_boundary_attributes);
        } else {
            const OutsidePolicy policy = outside_policy == "zero" ? OutsidePolicy::Zero
                : outside_policy == "constant" ? OutsidePolicy::Constant
                : OutsidePolicy::Error;
            transfer = std::make_unique<FindPointsTransfer>(conservation_mode, policy,
                                                            outside_value);
        }
        // Every edge materializes values in its consumer's space. This keeps
        // coefficient and PA quadrature lifetimes independent of the source FE order.
        mfem::FiniteElementSpace& buffer_space = target.space();
        transfer->setup(source.space(), buffer_space);
        auto buffer = std::make_unique<mfem::GridFunction>(&buffer_space);
        *buffer = 0.0;
        CouplingEdge edge{source_system, target_system, source.descriptor().name,
                       target.descriptor().name, purpose, frequency,
                       std::move(transfer), std::move(buffer)};
        edge.input=input;coupling_.add(std::move(edge));
    };

    for (const auto& rule : config_.coupling.transfers) {
        addEdge(rule.source, rule.target, rule.source_field, rule.target_field,
                rule.purpose, rule.frequency, rule.method, rule.conservation,
                rule.outside_policy, rule.outside_value,
                rule.target_boundary_attributes, rule.source_boundary_attributes, true, rule.input);
    }
}

void Application::collectDependencies()
{
    PerformanceScope measured("dependency.bind");
    dependencies_=components_.dependencyDescriptors();
    for(const auto& edge:coupling_.edges()) {
        DependencyDescriptor r;r.source_system=edge.source_system;r.target_system=edge.target_system;
        r.source_field=edge.source_field;r.target_field=edge.target_field;r.input=edge.input.empty()?edge.purpose:edge.input;
        r.origin="transfer";r.term=edge.identity();r.transfer_identity=edge.identity();r.level=StateLevel::Snapshot;r.refresh=edge.frequency;dependencies_.push_back(std::move(r));
    }
    for(const auto& system:config_.systems)for(const auto& item:system.material_state) {
        const auto& binding=item.second;if(binding.value)continue;
        DependencyDescriptor r;r.target_system=system.name;r.source_field=binding.field;r.input=item.first;
        r.origin="material_state";r.term=system.material_map;r.level=dependencyStateLevel(binding.time_level);
        r.refresh=binding.refresh.empty()?(r.level==StateLevel::Accepted?"accepted":r.level==StateLevel::Current?"evaluation":"subsolve"):binding.refresh;
        if(!binding.coupling.empty()) {
            const CouplingEdge* found=nullptr;
            for(const auto& edge:coupling_.edges())if(edge.target_system==system.name&&edge.source_system==binding.coupling&&edge.purpose==binding.source) {
                if(found)throw std::runtime_error("Ambiguous material dependency input: "+system.name+"."+item.first);found=&edge;
            }
            if(found){r.source_system=found->source_system;r.source_field=found->source_field;r.target_field=found->target_field;r.refresh=found->frequency;}
        }
        dependencies_.push_back(std::move(r));
    }
    for(auto entry:material_runtime_.property_cache.dependencyDescriptors()) {
        auto read=std::move(entry.second);
        for(const auto& f:fields_.entries())if(&f.second->space()==entry.first){read.target_field=f.first;break;}
        for(const auto& system:config_.systems)if(std::find(system.equation.fields.begin(),system.equation.fields.end(),read.target_field)!=system.equation.fields.end()) {
            read.target_system=system.name;
            const auto binding=system.material_state.find(read.input);
            if(binding!=system.material_state.end()&&!binding->second.coupling.empty()) {
                for(const auto& edge:coupling_.edges())if(edge.source_system==binding->second.coupling&&edge.target_system==system.name&&edge.purpose==binding->second.source){read.source_system=edge.source_system;read.source_field=edge.source_field;read.target_field=edge.target_field;read.transfer_identity=edge.identity();read.refresh=edge.frequency;}
            }
        }
        dependencies_.push_back(std::move(read));
    }
    std::map<std::string,std::string> owners;
    for(const auto& system:config_.systems)for(const auto& name:system.equation.fields) {
        auto inserted=owners.emplace(name,system.name);
        if(!inserted.second&&inserted.first->second!=system.name)throw std::runtime_error("Field has multiple equation owners: "+name);
    }
    for(auto& r:dependencies_)if(r.origin=="coefficient"&&!r.source_field.empty()&&!fields_.entries().count(r.source_field)) {
        for(const auto& system:config_.systems)if(system.name==r.source_field){r.source_system=system.name;r.source_field=system.equation.fields.size()==1?system.equation.fields.front():"";break;}
    }
    for(auto& r:dependencies_)if(r.source_system.empty()&&!r.source_field.empty()) {
        const auto found=owners.find(r.source_field);if(found!=owners.end())r.source_system=found->second;
    }
    for(auto& d:dependencies_) {
        if(!d.source_field.empty() && !fields_.entries().count(d.source_field))throw std::runtime_error("Dependency source field does not exist: "+d.source_field);
        if(!d.source_system.empty()) {
            const auto& config=systemConfig(d.source_system);
            if(!d.source_field.empty() && std::find(config.equation.fields.begin(),config.equation.fields.end(),d.source_field)==config.equation.fields.end())
                throw std::runtime_error("Dependency source system does not own field: "+d.source_system+"."+d.source_field);
        }
    }
    for(auto& d:dependencies_)if(d.origin=="transfer") {
        bool consumed=false,live=false;
        for(const auto& read:dependencies_)if(read.origin!="transfer" && read.transfer_identity==d.transfer_identity) {
            consumed=true;live=live||(read.level!=StateLevel::Accepted && read.level!=StateLevel::History);
        }
        if(consumed && !live)d.level=StateLevel::Accepted;
    }

}

void Application::refreshInputs(const std::string& system,const std::string& frequency) {
    for(const auto& node:schedule_.nodes)if(node.name==system) {
        for(const auto& member:node.members)coupling_.applyIncoming(member,fields_,frequency);
        return;
    }
    throw std::runtime_error("Unknown scheduled participant: "+system);
}

bool Application::solve()
{
    solve_mode_ = config_.solve.mode;
    if (solve_mode_ == "steady") { return solveSteady(); }
    if (solve_mode_ == "transient") { return solveTransient(); }
    if (solve_mode_ == "eigenvalue") { return solveEigenvalue(); }
    throw std::runtime_error("Unsupported resolved solve mode: " + solve_mode_);
}

bool Application::solveSteady()
{
    AcceptedFieldScope accepted(fields_);
    StateTransaction transaction(true);
    transaction.add("materials",material_runtime_.checkpointState());transaction.add("coefficients",coefficients_.checkpointState());
    transaction.add("transfers",coupling_.checkpointState());
    for(const auto& f:fields_.entries())transaction.add(f.first,f.second->checkpointState());
    for(const auto& s:systems_)transaction.add(s->name(),s->checkpointState());
    std::vector<LinearSystem*> participants;
    for (const auto& system : systems_) { participants.push_back(system.get()); }
    SteadyDriver driver(
        runtime_, config_.coupling, std::move(participants),
        [&](const std::string& system, const std::string& frequency) {
            refreshInputs(system, frequency);
        }, &schedule_);
    const bool success = driver.run();
    if(success){accepted.publish();transaction.release();}else transaction.restore();
    picard_iterations_ = driver.couplingIterations();
    picard_error_ = driver.couplingRelativeError();
    picard_defect_ = driver.couplingDefect();
    coupling_scheme_ = driver.couplingScheme();
    return success;
}

bool Application::solveEigenvalue()
{
    AcceptedFieldScope accepted(fields_);
    StateTransaction transaction(true);
    transaction.add("materials",material_runtime_.checkpointState());transaction.add("coefficients",coefficients_.checkpointState());
    transaction.add("transfers",coupling_.checkpointState());
    for(const auto& f:fields_.entries())transaction.add(f.first,f.second->checkpointState());
    for(const auto& s:systems_)transaction.add(s->name(),s->checkpointState());
    std::vector<LinearSystem*> participants;
    for (const auto& system : systems_) { participants.push_back(system.get()); }
    EigenvalueDriver driver(
        runtime_, config_.solve.eigenvalue, config_.coupling,
        std::move(participants),
        [&](const std::string& system, const std::string& frequency) {
            refreshInputs(system, frequency);
        }, &schedule_);
    const bool success = driver.run();
    if(success){accepted.publish();transaction.release();}else transaction.restore();
    picard_iterations_ = driver.couplingIterations();
    picard_error_ = driver.couplingRelativeError();
    picard_defect_ = driver.couplingDefect();
    coupling_scheme_ = driver.couplingScheme();
    return success;
}

bool Application::solveInitialSteady(std::vector<LinearSystem*>& participants)
{
    const auto steady_start = std::chrono::steady_clock::now();
    PerformanceScope measured("solve.initial_steady");
    initial_steady_executed_ = true;
    AcceptedFieldScope accepted(fields_);
    StateTransaction transaction(true);
    transaction.add("materials", material_runtime_.checkpointState());
    transaction.add("coefficients", coefficients_.checkpointState());
    transaction.add("transfers", coupling_.checkpointState());
    for (const auto& f : fields_.entries()) {
        transaction.add(f.first, f.second->checkpointState());
    }
    for (const auto& s : systems_) {
        transaction.add(s->name(), s->checkpointState());
    }
    for (auto* participant : participants) {
        if (auto* transient = dynamic_cast<TransientSystem*>(participant)) {
            transient->prepareSteadyState(config_.time.initial);
        }
    }
    StationaryDriver driver(
        runtime_, config_.coupling, participants,
        [&](const std::string& system, const std::string& frequency) {
            refreshInputs(system, frequency);
        },
        [&](LinearSystem& system) {
            if (auto* transient = dynamic_cast<TransientSystem*>(&system)) {
                return transient->solveSteadyState(config_.time.initial);
            }
            return system.solve();
        },
        "initial_steady", &schedule_);
    const bool success = driver.run();
    if (success) {
        accepted.publish();
        transaction.release();
        initial_steady_converged_ = true;
    } else {
        transaction.restore();
        initial_steady_converged_ = false;
    }
    initial_steady_iterations_ = driver.couplingIterations();
    const double local_steady = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - steady_start).count();
    initial_steady_seconds_ = runtime_.max(local_steady);
    return success;
}

bool Application::solveTransient()
{
    AcceptedFieldScope accepted(fields_);
    std::vector<LinearSystem*> participants;
    int transient_count = 0;
    for (const auto& system : systems_) {
        if (auto* candidate = dynamic_cast<TransientSystem*>(system.get())) {
            ++transient_count;
        }
        participants.push_back(system.get());
    }
    if (transient_count == 0) {
        throw std::runtime_error(
            "case.solve.mode=transient requires a transient system");
    }
    if (config_.solve.initial_state == "steady" && config_.time.restart_from.empty()) {
        if (!solveInitialSteady(participants)) {
            coupling_scheme_ = schedule_.scheme(config_.coupling.scheme);
            return false;
        }
    }
    CouplingConfig transient_coupling = config_.coupling;
    transient_coupling.scheme=schedule_.scheme(transient_coupling.scheme);
    coupling_scheme_ = transient_coupling.scheme;
    if (runtime_.isRoot()) {
        std::cout << "Transient coupling scheme: " << coupling_scheme_ << std::endl;
    }
    TimeDriver driver(runtime_, config_.time, transient_coupling, participants,
        [&](const std::string& system, const std::string& frequency) {
            refreshInputs(system, frequency);
        }, physicsFingerprint(config_),
        [&](const TimeState& state) {
            if (runtime_.isRoot() && state.accepted_steps > 0) {
                std::cout << "Time step " << state.step << ": time=" << state.time
                          << ", dt=" << state.dt << std::endl;
            }
            if (paraview_writer_) { paraview_writer_->writeAcceptedStep(state); }
        }, &schedule_, [&]{auto tx=std::make_unique<StateTransaction>();tx->add("materials",material_runtime_.checkpointState());tx->add("transfers",coupling_.checkpointState());tx->add("coefficients",coefficients_.checkpointState());
            std::set<Field*> owned;for(const auto& s:systems_)for(auto* f:s->fields())owned.insert(f);
            for(const auto& f:fields_.entries())if(!owned.count(f.second.get()))tx->add(f.first,f.second->checkpointState());return tx;}, [&]{accepted.publish();});
    const bool success = driver.run();
    time_state_ = driver.state();
    pseudo_metrics_ = driver.steadyMetrics();
    picard_iterations_ = driver.couplingIterations();
    picard_error_ = driver.couplingRelativeError();
    picard_defect_ = driver.couplingDefect();
    picard_iteration_metrics_ = driver.iterationMetrics();
    picard_failure_location_ = driver.failureLocation();
    return success;
}

int Application::run()
{
    const auto start = std::chrono::steady_clock::now();
    { PerformanceScope scope("setup"); setup(); }
    const double local_setup = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    setup_seconds_ = runtime_.max(local_setup);
    if (runtime_.isRoot()) {
        std::cout << "Solve workflow: " << config_.solve.mode << std::endl;
        for (const auto& system : systems_) {
            std::cout << "System " << system->name() << ": assembly=" << system->actualAssembly()
                      << ", solver=" << system->solverType()
                      << ", preconditioner=" << system->preconditionerType()
                      << std::endl;
        }
        for (const auto& edge : coupling_.edges()) {
            std::cout << "Coupling " << edge.source_system << " -> " << edge.target_system
                      << ": transfer=" << edge.transfer->type()
                      << ", conservation=" << edge.transfer->conservation() << std::endl;
        }
    }
    const auto solve_start = std::chrono::steady_clock::now();
    bool converged;{PerformanceScope measured("solve");converged=solve();}
    const auto solve_end = std::chrono::steady_clock::now();
    const double local_solve_wall = std::chrono::duration<double>(
        solve_end - solve_start).count();
    const double total_solve_wall = runtime_.max(local_solve_wall);
    solve_seconds_ = std::max(0.0, total_solve_wall - initial_steady_seconds_);
    const double local_total = std::chrono::duration<double>(
        solve_end - start).count();
    const double total = runtime_.max(local_total);
    {PerformanceScope measured("output");writeOutputs(converged ? 0 : 2, total);}
    if(Performance::enabled()) {
        const auto local_performance=Performance::samples();
        std::ostringstream filename;filename<<"performance-rank-"<<std::setw(8)<<std::setfill('0')<<runtime_.rank()<<".json";
        std::ofstream raw(std::filesystem::path(config_.output.directory)/filename.str());raw<<std::setprecision(17)<<"{";bool first=true;
        for(const auto& entry:local_performance){if(!first)raw<<",";first=false;raw<<"\""<<escape(entry.first)<<"\":{\"seconds\":"<<entry.second.seconds<<",\"exclusive_seconds\":"<<entry.second.exclusive_seconds<<",\"calls\":"<<entry.second.calls<<"}";}raw<<"}";
    }
    return converged ? 0 : 2;
}

void Application::inspect()
{
    { PerformanceScope scope("setup"); setup(); }
    std::cout << "case_version=" << config_.version << ", meshes=" << config_.meshes.size()
              << ", fields=" << config_.fields.size() << ", systems=" << config_.systems.size()
              << ", materials=" << material_runtime_.catalog.size()
              << ", material_maps=" << material_runtime_.maps.size()
              << ", solve_mode=" << config_.solve.mode << std::endl;
    std::cout << "physics_fingerprint=" << physicsFingerprint(config_) << std::endl;
    for (const auto& material : config_.materials) {
        std::cout << "material " << material.name << " id=" << material.id
                  << " model=" << material.model << " properties=" << material_runtime_.catalog.get(material.name).properties.size() << std::endl;
        for (const auto& [key,b] : material_runtime_.catalog.get(material.name).properties) {
            const auto provider=material_runtime_.providers.resolve(b.provider);
            const auto execution=b.preferred_execution.value_or(provider->supports(PropertyExecution::DeviceNative)?PropertyExecution::DeviceNative:provider->supports(PropertyExecution::HostStaged)?PropertyExecution::HostStaged:PropertyExecution::HostOnly);
            std::cout << "  property "<<key.name<<"@"<<key.version<<" unit="<<b.unit.text
                <<" provider="<<provider->name()<<"@"<<provider->version()<<" data_hash="<<provider->dataHash()
                <<" execution="<<toString(execution)<<" staging="<<(execution==PropertyExecution::HostStaged?toString(b.host_staging.value_or(provider->dependencies().empty()?HostStagingPoint::Setup:HostStagingPoint::AcceptedStep)):"none")<<std::endl;
        }
    }
    for (const auto& map : config_.material_maps) {
        const auto& resolved = material_runtime_.map(map.name);
        std::cout << "material_map " << map.name << " mesh=" << map.mesh
                  << " elements=" << resolved.size()
                  << " materials=" << resolved.materialNames().size()
                  << " fingerprint=" << resolved.fingerprint() << std::endl;
    }
    std::cout<<"composition=";components_.writeComposition(std::cout);std::cout<<std::endl;
    std::cout<<"quantity_contracts=";writeQuantityContracts(std::cout,components_.quantityContracts());std::cout<<std::endl;
    std::cout<<"declared_dependency_graph=";declaration_graph_.write(std::cout);std::cout<<std::endl;
    std::cout<<"dependency_schedule=";schedule_.write(std::cout);std::cout<<std::endl;
    std::cout<<"unified_dependencies=";writeDependencies(std::cout,dependencies_);std::cout<<std::endl;
    std::cout << "material_fingerprint="<<material_runtime_.fingerprint()<<" global_coverage=validated cuda_allows="<<mfem::Device::Allows(mfem::Backend::CUDA)<<" mpi_size="<<runtime_.size()<<std::endl;
    for (const auto& system : config_.systems) {
        if (const auto* schema=components_.equationSchema(system.type))
            for(const auto& [name,d]:schema->definitions())
                std::cout<<"equation_parameter "<<system.type<<"."<<name<<" kind="<<static_cast<int>(d.kind)
                         <<" required="<<d.required<<" unit="<<d.unit<<" description="<<d.description<<std::endl;
        for (const auto& [key,b] : system.material_state)
            std::cout<<"material_state "<<system.name<<":"<<key<<"@1 unit="<<b.unit<<" time_level="<<b.time_level
                <<" field="<<b.field<<" coupling="<<b.coupling<<" uniform="<<(b.value?std::to_string(*b.value):"none")<<std::endl;
    }
    for (const auto& field : config_.fields) {
        std::cout << "field " << field.name << ": family=" << field.family
                  << ", order=" << field.order << ", components=" << field.components
                  << ", dofs=" << fields_.get(field.name).space().GetVSize() << std::endl;
    }
}

void Application::writeOutputs(int exit_code, double total_seconds)
{
    if (runtime_.isRoot()) { std::filesystem::create_directories(config_.output.directory); }
    runtime_.barrier();
    // Derived fields must be refreshed from the final published state before
    // any field or visualization writer consumes them.
    for(const auto& system:systems_) {
        const auto path=systems_.size()>1?std::filesystem::path(config_.output.directory)/memberIdentity(system->name()):std::filesystem::path(config_.output.directory);
        if(runtime_.isRoot())std::filesystem::create_directories(path);runtime_.barrier();system->writeDiagnostics(path);
    }
    for (const auto& [name, field] : fields_.entries()) {
        if (!field->isParallel() && !runtime_.isRoot()) { continue; }
        std::ostringstream suffix;
        if (field->isParallel()) {
            suffix << ".rank" << std::setfill('0') << std::setw(6) << runtime_.rank();
        }
        std::ofstream stream(config_.output.directory + "/" + name + suffix.str() + ".gf");
        stream << std::setprecision(17);
        field->solution().Save(stream);
        if (field->isParallel()) {
            std::ofstream mesh_stream(config_.output.directory + "/" + name + suffix.str() + ".mesh");
            mesh_stream << std::setprecision(17);
            field->space().GetMesh()->Print(mesh_stream);
        }
    }
    if (paraview_writer_) { paraview_writer_->writeFinal(time_state_); }

    std::vector<AggregatedSystemMetrics> aggregated_systems;
    aggregated_systems.reserve(systems_.size());
    for (const auto& system : systems_) {
        AggregatedSystemMetrics aggregate;
        const auto system_fields = system->fields();
        aggregate.local_dofs = system_fields.front()->space().GetVSize();
        aggregate.local_dofs_min = runtime_.min(aggregate.local_dofs);
        aggregate.local_dofs_max = runtime_.max(aggregate.local_dofs);
        aggregate.global_true_dofs = globalTrueDofs(*system_fields.front(), runtime_);
        aggregate.field_global_true_l2_norm = globalTrueDofNorm(*system_fields.front(), runtime_);
        for (const auto* field : system_fields) {
            aggregate.local_total_dofs += field->space().GetVSize();
            aggregate.global_total_true_dofs += globalTrueDofs(*field, runtime_);
        }
        aggregate.local_total_dofs_min = runtime_.min(aggregate.local_total_dofs);
        aggregate.local_total_dofs_max = runtime_.max(aggregate.local_total_dofs);
        const auto& statistics = system->statistics();
        aggregate.solve_calls = runtime_.max(static_cast<long long>(statistics.calls));
        aggregate.linear_iterations = runtime_.max(static_cast<long long>(statistics.iterations));
        aggregate.assembly_seconds = runtime_.max(statistics.assembly_seconds);
        aggregate.solve_seconds = runtime_.max(statistics.solve_seconds);
        aggregate.final_norm = runtime_.max(statistics.final_norm);
        for (const auto& [key, value] : system->diagnostics()) {
            aggregate.diagnostics.emplace(key, runtime_.max(value));
        }
        aggregated_systems.push_back(std::move(aggregate));
    }
    // Freeze before aggregation: diagnostics collectives must not mutate the measured sample set.
    const auto local_performance=Performance::samples();
    struct Pause { bool old=Performance::suspended();Pause(){Performance::suspended()=true;}~Pause(){Performance::suspended()=old;} } pause;
    std::set<std::string> profile_keys;
    if(Performance::enabled()) {
        std::string local_keys;for(const auto& entry:local_performance){local_keys+=entry.first;local_keys+='\0';}
        int length=local_keys.size();std::vector<int> lengths(runtime_.size()),offsets(runtime_.size());
        MPI_Allgather(&length,1,MPI_INT,lengths.data(),1,MPI_INT,runtime_.communicator());
        int total=0;for(int rank=0;rank<runtime_.size();++rank){offsets[rank]=total;total+=lengths[rank];}
        std::vector<char> keys(total);MPI_Allgatherv(local_keys.data(),length,MPI_CHAR,keys.data(),lengths.data(),offsets.data(),MPI_CHAR,runtime_.communicator());
        for(int index=0;index<total;){std::string key(keys.data()+index);index+=key.size()+1;profile_keys.insert(std::move(key));}

    }
    std::map<std::string, Performance::Sample> performance;
    for (const auto& key : profile_keys) {
        const auto found=local_performance.find(key);const auto sample=found==local_performance.end()?Performance::Sample{}:found->second;
        performance[key] = {runtime_.max(sample.seconds),
                            runtime_.max(sample.calls),runtime_.max(sample.exclusive_seconds)};
    }
    std::vector<double> coupling_apply_seconds;
    std::vector<double> coupling_conservation_errors;
    coupling_apply_seconds.reserve(coupling_.edges().size());
    coupling_conservation_errors.reserve(coupling_.edges().size());
    for (const auto& edge : coupling_.edges()) {
        coupling_apply_seconds.push_back(runtime_.max(edge.apply_seconds));
        coupling_conservation_errors.push_back(runtime_.max(edge.conservation_error));
    }

    const long long visualization_logical_windows = config_.visualization.enabled
        ? static_cast<long long>(fields_.entries().size()) : 0;
    long long visualization_rank_streams = 0;
    if (config_.visualization.enabled) {
        for (const auto& [name, field] : fields_.entries()) {
            (void)name;
            visualization_rank_streams += field->isParallel() ? runtime_.size() : 1;
        }
    }

    if (config_.visualization.enabled) {
        for (const auto& [name, field] : fields_.entries()) {
            const bool parallel = field->isParallel();
            const bool participates = parallel || runtime_.isRoot();
            std::unique_ptr<mfem::socketstream> socket;
            if (participates) {
                socket = std::make_unique<mfem::socketstream>(
                    config_.visualization.host.c_str(), config_.visualization.port);
            }
            const bool opened = !participates || socket->is_open();
            if (!runtime_.allTrue(opened)) {
                throw std::runtime_error("Cannot connect to GLVis at " + config_.visualization.host + ":" +
                                         std::to_string(config_.visualization.port));
            }
            if (participates) {
                socket->precision(8);
                if (parallel) {
                    *socket << "parallel " << runtime_.size() << " " << runtime_.rank() << "\n";
                }
                *socket << "solution\n" << *field->space().GetMesh() << field->solution()
                        << "window_title 'NEXUS " << name << "'\n" << std::flush;
            }
            runtime_.barrier();
        }
    }
    if (!runtime_.isRoot()) { return; }
    std::filesystem::path metrics_path(config_.output.metrics);
    if (!metrics_path.is_absolute()) { metrics_path = std::filesystem::path(config_.output.directory) / metrics_path; }
    if (metrics_path.has_parent_path()) { std::filesystem::create_directories(metrics_path.parent_path()); }
    std::ofstream out(metrics_path);
    if (!out) { throw std::runtime_error("Cannot write metrics: " + metrics_path.string()); }
    out << std::setprecision(17);
    out << "{\n  \"case\": \"" << escape(case_path_) << "\",\n"
        << "  \"device\": \"" << escape(runtime_.deviceConfiguration()) << "\",\n"
        << "  \"runtime\": {\"mpi_size\": " << runtime_.size()
        << ", \"mpi_library\": \"" << escape(runtime_.mpiLibraryVersion())
        << "\", \"processor\": \"" << escape(runtime_.processorName())
        << "\", \"local_rank\": " << runtime_.localRank()
        << ", \"local_size\": " << runtime_.localSize()
        << ", \"device_policy\": \"" << escape(runtime_.devicePolicy())
        << "\", \"device_id\": " << runtime_.deviceId()
        << ", \"visible_devices\": " << runtime_.visibleDeviceCount()
        << ", \"ranks_per_device\": " << runtime_.ranksPerDevice() << "},\n"
        << "  \"visualization_enabled\": " << (config_.visualization.enabled ? "true" : "false") << ",\n"
        << "  \"visualization_logical_windows\": " << visualization_logical_windows << ",\n"
        << "  \"visualization_rank_streams\": " << visualization_rank_streams << ",\n"
        << "  \"visualization_protocol\": \""
        << (config_.visualization.enabled
            ? (std::any_of(fields_.entries().begin(), fields_.entries().end(),
                           [](const auto& entry) { return entry.second->isParallel(); })
                ? "parallel_collective" : "root_serial")
            : "disabled") << "\",\n"
        << "  \"file_visualization_enabled\": "
        << (config_.output.file_visualization.enabled ? "true" : "false") << ",\n"
        << "  \"file_visualization_format\": \""
        << escape(config_.output.file_visualization.format) << "\",\n"
        << "  \"file_visualization_interval\": "
        << config_.output.file_visualization.interval << ",\n"
        << "  \"solve_mode\": \"" << escape(solve_mode_) << "\",\n"
        << "  \"exit_code\": " << exit_code << ",\n"
        << "  \"total_seconds\": " << total_seconds << ",\n"
        << "  \"phase_seconds\": {\"setup\": " << setup_seconds_
        << ", \"initial_steady\": " << initial_steady_seconds_
        << ", \"solve\": " << solve_seconds_ << "},\n"
        << "  \"initial_steady\": {\"mode\": \"" << escape(config_.solve.initial_state)
        << "\", \"executed\": " << (initial_steady_executed_ ? "true" : "false")
        << ", \"converged\": " << (initial_steady_converged_ ? "true" : "false")
        << ", \"coupling_iterations\": " << initial_steady_iterations_
        << ", \"seconds\": " << initial_steady_seconds_ << "},\n";
    out << "  \"composition\": ";components_.writeComposition(out);out<<",\n";
    out << "  \"quantities\": "; writeQuantityContracts(out,components_.quantityContracts()); out << ",\n";
    out << "  \"dependencies\": "; writeDependencies(out,dependencies_); out << ",\n";
    out << "  \"declared_dependency_graph\": "; declaration_graph_.write(out); out << ",\n";
    out << "  \"dependency_schedule\": "; schedule_.write(out); out << ",\n";
    out << "  \"performance_profiled\": " << (Performance::enabled() ? "true" : "false") << ",\n";
    out << "  \"performance\": {";
    bool first_performance = true;
    for (const auto& [key, sample] : performance) {
        if (!first_performance) out << ",";
        first_performance = false;
        out << "\"" << escape(key) << "\": {\"seconds\": " << sample.seconds
            << ", \"calls\": " << sample.calls << ", \"exclusive_seconds\": " << sample.exclusive_seconds << "}";
    }
    out << "},\n"
        << "  \"picard_iterations\": " << picard_iterations_ << ",\n"
        << "  \"picard_relative_error\": " << picard_error_ << ",\n"
        << "  \"picard_fixed_point_defect\": " << picard_defect_ << ",\n"
        << "  \"picard_relaxation_method\": \""
        << escape(config_.coupling.relaxation_method) << "\",\n"
        << "  \"picard_failure_location\": \""
        << escape(picard_failure_location_) << "\",\n"
        << "  \"coupling_scheme\": \"" << escape(coupling_scheme_) << "\",\n"
        << "  \"time\": {\"time\": " << time_state_.time
        << ", \"dt\": " << time_state_.dt << ", \"step\": " << time_state_.step
        << ", \"attempted_steps\": " << time_state_.attempted_steps
        << ", \"accepted_steps\": " << time_state_.accepted_steps << "},\n"
        << "  \"pseudo_steady\": {";
    bool first_pseudo=true;
    for(const auto& item:pseudo_metrics_) {
        if(!first_pseudo)out<<',';first_pseudo=false;
        out<<'"'<<escape(item.first)<<"\":";
        if(std::isfinite(item.second))out<<item.second;else out<<"null";
    }
    out<<"},\n  \"picard_iteration_metrics\": [";
    for (std::size_t i = 0; i < picard_iteration_metrics_.size(); ++i) {
        const auto& metric = picard_iteration_metrics_[i];
        if (i) { out << ","; }
        out << "\n    {\"step\": " << metric.step
            << ", \"block\": " << metric.block
            << ", \"iteration\": " << metric.iteration
            << ", \"relaxation\": " << metric.relaxation
            << ", \"fixed_point_defect\": " << metric.fixed_point_defect
            << ", \"update_min\": " << metric.update_min
            << ", \"update_max\": " << metric.update_max
            << ", \"update_mean\": " << metric.update_mean
            << ", \"residual_min\": " << metric.residual_min
            << ", \"residual_max\": " << metric.residual_max
            << ", \"residual_mean\": " << metric.residual_mean
            << ", \"has_residual_monitor\": " << (metric.has_residual_monitor?"true":"false")
            << ", \"residual_l2\": " << metric.residual_l2
            << ", \"initial_residual_l2\": " << metric.initial_residual_l2
            << ", \"normalized_residual_l2\": " << metric.normalized_residual_l2 << "}";
    }
    out << "\n  ],\n  \"systems\": {";
    for (std::size_t i = 0; i < systems_.size(); ++i) {
        const auto& system = *systems_[i];
        const auto& aggregate = aggregated_systems[i];
        if (i) { out << ","; }
        out << "\n    \"" << escape(system.name()) << "\": {"
            << "\"assembly\": \"" << system.actualAssembly() << "\", "
            << "\"solver\": \"" << escape(system.solverType()) << "\", "
            << "\"preconditioner\": \"" << escape(system.preconditionerType()) << "\", "
            << "\"dofs\": " << aggregate.global_true_dofs << ", "
            << "\"total_dofs\": " << aggregate.global_total_true_dofs << ", "
            << "\"local_dofs\": " << aggregate.local_dofs << ", "
            << "\"local_dofs_min\": " << aggregate.local_dofs_min << ", "
            << "\"local_dofs_max\": " << aggregate.local_dofs_max << ", "
            << "\"global_true_dofs\": " << aggregate.global_true_dofs << ", "
            << "\"local_total_dofs\": " << aggregate.local_total_dofs << ", "
            << "\"local_total_dofs_min\": " << aggregate.local_total_dofs_min << ", "
            << "\"local_total_dofs_max\": " << aggregate.local_total_dofs_max << ", "
            << "\"global_total_true_dofs\": " << aggregate.global_total_true_dofs << ", "
            << "\"field_discrete_l2_norm\": " << aggregate.field_global_true_l2_norm << ", "
            << "\"field_global_true_l2_norm\": " << aggregate.field_global_true_l2_norm << ", "
            << "\"solve_calls\": " << aggregate.solve_calls << ", "
            << "\"linear_iterations\": " << aggregate.linear_iterations << ", "
            << "\"assembly_seconds\": " << aggregate.assembly_seconds << ", "
            << "\"solve_seconds\": " << aggregate.solve_seconds << ", "
            << "\"final_norm\": " << aggregate.final_norm;
        out<<", \"plan_identities\": {";bool first_plan=true;
        for(const auto& plan:system.planIdentities()){if(!first_plan)out<<",";first_plan=false;out<<"\""<<escape(plan.first)<<"\":\""<<escape(plan.second)<<"\"";}out<<"}";
        for (const auto& [key, value] : aggregate.diagnostics) {
            out << ", \"" << escape(key) << "\": " << value;
        }
        out << "}";
    }
    out << "\n  },\n  \"coupling\": [";
    for (std::size_t i = 0; i < coupling_.edges().size(); ++i) {
        const auto& edge = coupling_.edges()[i];
        if (i) { out << ","; }
        out << "\n    {\"source\": \"" << escape(edge.source_system)
            << "\", \"target\": \"" << escape(edge.target_system)
            << "\", \"source_field\": \"" << escape(edge.source_field)
            << "\", \"target_field\": \"" << escape(edge.target_field)
            << "\", \"purpose\": \"" << escape(edge.purpose)
            << "\", \"input\": \"" << escape(edge.input)
            << "\", \"identity\": \"" << escape(edge.identity())
            << "\", \"frequency\": \"" << escape(edge.frequency)
            << "\", \"transfer\": \"" << edge.transfer->type()
            << "\", \"conservation\": \"" << edge.transfer->conservation()
            << "\", \"apply_seconds\": " << coupling_apply_seconds[i]
            << ", \"conservation_error\": " << coupling_conservation_errors[i];
        for (const auto& [key, value] : edge.transfer->diagnostics()) {
            out << ", \"" << escape(key) << "\": " << value;
        }
        out << "}";
    }
    out << "\n  ]\n}\n";
}

} // namespace Nexus
