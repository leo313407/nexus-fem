#include "nexus/config/system_settings.hpp"
#include "nexus/config/case_loader.hpp"
#include "nexus/material/material.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <set>
#include <filesystem>
#include <sstream>
#include <functional>
#include <stdexcept>
#include <cerrno>
#include <cstdlib>

namespace Nexus {
namespace {

template <typename T>
T required(const YAML::Node& node, const char* key, const std::string& path)
{
    if (!node[key]) { throw std::runtime_error(path + "." + key + " is required"); }
    try { return node[key].as<T>(); }
    catch (const YAML::Exception& error) {
        throw std::runtime_error(path + "." + key + ": " + error.what());
    }
}

template <typename T>
T optional(const YAML::Node& node, const char* key, T fallback, const std::string& path)
{
    if (!node[key]) { return fallback; }
    try { return node[key].as<T>(); }
    catch (const YAML::Exception& error) {
        throw std::runtime_error(path + "." + key + ": " + error.what());
    }
}

void allowedKeys(const YAML::Node& node, const std::set<std::string>& keys, const std::string& path)
{
    if(!node.IsMap())throw std::runtime_error(path+" must be a mapping");
    for(const auto& item:node)if(!keys.count(item.first.as<std::string>()))
        throw std::runtime_error("Unknown "+path+" setting: "+item.first.as<std::string>());
}

void requireSequence(const YAML::Node& node, const char* key)
{
    if (!node[key] || !node[key].IsSequence()) {
        throw std::runtime_error(std::string("case.") + key + " must be a sequence");
    }
}

std::vector<int> attributes(const YAML::Node& node, const std::string& path)
{
    const YAML::Node attrs = node["attributes"];
    if (!attrs) { return {}; }
    if (!attrs.IsSequence()) { throw std::runtime_error(path + ".attributes must be a sequence"); }
    return attrs.as<std::vector<int>>();
}

CoefficientConfig parseCoefficientFields(const YAML::Node& node, const std::string& path)
{
    CoefficientConfig result;
    result.file = optional<std::string>(node, "file", "", path);
    result.interpolation = optional<std::string>(node, "interpolation", "linear", path);
    result.extrapolation = optional<std::string>(node, "extrapolation", "error", path);
    if (node["axes"]) {
        if (!node["axes"].IsSequence()) {
            throw std::runtime_error(path + ".axes must be a sequence");
        }
        result.axes = node["axes"].as<std::vector<std::string>>();
    }
    const YAML::Node table = node["table"];
    if (table && table.IsScalar()) result.table_reference = table.as<std::string>();
    if (table) {
        if (!table.IsMap()) { throw std::runtime_error(path + ".table must be a mapping"); }
        const YAML::Node table_axes = table["axes"];
        if (table_axes) {
            if (table_axes.IsSequence()) {
                result.table_axis_values.clear();
                for (std::size_t i = 0; i < table_axes.size(); ++i) {
                    const auto item = table_axes[i];
                    if (!item.IsMap() || !item["name"] || !item["values"]) {
                        throw std::runtime_error(path + ".table.axes entries require name and values");
                    }
                    const std::string name = item["name"].as<std::string>();
                    if (result.axes.empty()) result.axes.push_back(name);
                    else if (result.axes[i] != name) throw std::runtime_error(path + ".table axis order disagrees with axes");
                    result.table_axis_values.push_back(item["values"].as<std::vector<double>>());
                }
            } else if (table_axes.IsMap()) {
                if (result.axes.empty()) {
                    for (const auto& entry : table_axes) result.axes.push_back(entry.first.as<std::string>());
                }
                for (const auto& name : result.axes) {
                    if (!table_axes[name]) throw std::runtime_error(path + ".table.axes is missing axis " + name);
                    result.table_axis_values.push_back(table_axes[name].as<std::vector<double>>());
                }
            } else throw std::runtime_error(path + ".table.axes must be a sequence or mapping");
        }
        if (table["values"]) {
            std::function<void(const YAML::Node&)> flatten_inline = [&](const YAML::Node& values) {
                if (values.IsSequence()) { for (const auto& value : values) flatten_inline(value); return; }
                if (!values.IsScalar()) throw std::runtime_error(path + ".table.values must be numeric");
                const double value = values.as<double>();
                if (!std::isfinite(value)) throw std::runtime_error(path + ".table.values must be finite");
                result.table_values.push_back(value);
            };
            flatten_inline(table["values"]);
        }
    }
    result.expression = optional<std::string>(node, "expression", "", path);
    result.value = optional<double>(node, "value", 0.0, path);
    if (node["dependencies"]) {
        if (!node["dependencies"].IsMap()) {
            throw std::runtime_error(path + ".dependencies must be a mapping");
        }
        for (const auto& entry : node["dependencies"]) {
            const std::string alias = entry.first.as<std::string>();
            if (entry.second.IsScalar()) {
                result.dependencies.emplace(alias, entry.second.as<std::string>());
                continue;
            }
            if (!entry.second.IsMap()) {
                throw std::runtime_error(path + ".dependencies." + alias +
                                         " must be a system string or mapping");
            }
            CoefficientConfig::FieldDependency dependency;
            dependency.system = required<std::string>(entry.second, "system",
                                                       path + ".dependencies." + alias);
            dependency.field = optional<std::string>(entry.second, "field", "", path + ".dependencies." + alias);
            dependency.purpose = optional<std::string>(entry.second, "purpose", "", path + ".dependencies." + alias);
            dependency.input = optional<std::string>(entry.second, "input", "", path + ".dependencies." + alias);
            dependency.time_level = optional<std::string>(entry.second, "time_level", "accepted", path + ".dependencies." + alias);
            result.field_dependencies.emplace(alias, std::move(dependency));
        }
    }
    if (node["parameters"]) {
        if (!node["parameters"].IsMap()) {
            throw std::runtime_error(path + ".parameters must be a mapping");
        }
        for (const auto& entry : node["parameters"]) {
            const std::string name = entry.first.as<std::string>();
            const double value = entry.second.as<double>();
            if (!std::isfinite(value)) {
                throw std::runtime_error(
                    path + ".parameters." + name + " must be finite");
            }
            result.parameters.emplace(name, value);
        }
    }
    if (node["depends_on"]) {
        if (!node["depends_on"].IsSequence()) {
            throw std::runtime_error(path + ".depends_on must be a sequence");
        }
        result.depends_on = node["depends_on"].as<std::vector<std::string>>();
    }
    return result;
}

bool blank(const std::string& value)
{
    return std::all_of(value.begin(), value.end(), [](char character) {
        return std::isspace(static_cast<unsigned char>(character));
    });
}

void validateCoefficient(const CoefficientConfig& result, const YAML::Node& node,
                         const std::string& path)
{
    if (result.type == "value") {
        if (!node["value"]) {
            throw std::runtime_error(path + ".value is required for coefficient type value");
        }
        if (node["expression"]) {
            throw std::runtime_error(
                path + ".expression is not allowed for coefficient type value");
        }
    }
    if (result.type == "expression" &&
        (result.expression.empty() || blank(result.expression))) {
        throw std::runtime_error(
            path + ".expression is required for coefficient type expression");
    }
    if (result.type == "coupled_expression" &&
        (result.expression.empty() || blank(result.expression))) {
        throw std::runtime_error(
            path + ".expression is required for coefficient type coupled_expression");
    }
    if (result.type == "table") {
        if (result.file.empty() && result.table_axis_values.empty()) {
            throw std::runtime_error(path + ".file is required for coefficient type table");
        }
        if (result.axes.empty()) {
            throw std::runtime_error(path + ".axes is required for coefficient type table");
        }
        if (!result.table_axis_values.empty() && result.table_axis_values.size() != result.axes.size()) {
            throw std::runtime_error(path + ".table.axes count must match axes");
        }
        if (!result.table_axis_values.empty() && result.table_values.empty() && result.file.empty()) {
            throw std::runtime_error(path + ".table.values is required for an inline table");
        }
        if (!result.table_axis_values.empty() && !result.file.empty()) {
            throw std::runtime_error(path + " cannot combine table block with file");
        }
        if (result.interpolation != "linear") {
            throw std::runtime_error(path + ".interpolation must be linear");
        }
        if (result.extrapolation != "error" && result.extrapolation != "clamp") {
            throw std::runtime_error(path + ".extrapolation must be error or clamp");
        }
    }
}

ComponentParameterValue scalarParameter(const YAML::Node& node,
                                        const std::string& path)
{
    if (!node.IsScalar()) { throw std::runtime_error(path + " must be a scalar"); }
    const std::string text = node.Scalar();
    char* end = nullptr;
    errno = 0;
    const double number = std::strtod(text.c_str(), &end);
    if (end != text.c_str() && *end == '\0' && errno != ERANGE) { return number; }
    if (text == "true") { return true; }
    if (text == "false") { return false; }
    return text;
}

ComponentParameters componentParameters(const YAML::Node& node,
                                        const std::string& path, bool skip_type = true)
{
    ComponentParameters result;
    for (const auto& entry : node) {
        const std::string name = entry.first.as<std::string>();
        if (skip_type && name == "type") { continue; }
        const std::string parameter_path = path + "." + name;
        if (entry.second.IsScalar()) {
            if(!skip_type&&(entry.second.Tag()=="!"||entry.second.Tag()=="tag:yaml.org,2002:str"))result.emplace(name,entry.second.Scalar());
            else result.emplace(name, scalarParameter(entry.second, parameter_path));
        } else if (entry.second.IsSequence()) {
            try {
                result.emplace(name, entry.second.as<std::vector<double>>());
            } catch (const YAML::Exception& error) {
                throw std::runtime_error(parameter_path +
                                         " must be a numeric sequence: " + error.what());
            }
        } else {
            throw std::runtime_error(
                parameter_path + " must be a typed scalar or numeric vector; "
                "complex coefficient definitions belong under case.coefficients");
        }
    }
    return result;
}

MaterialStateConfig compositionBinding(const YAML::Node& n,const std::string& path,bool material=false) {
    if(!n.IsMap())throw std::runtime_error(path+" must be a binding map");
    const std::set<std::string> keys={"field","source","unit","time_level","value","coupling","component","refresh"};
    for(const auto& x:n)if(!keys.count(x.first.as<std::string>()))throw std::runtime_error("Unknown binding setting: "+path+"."+x.first.as<std::string>());
    if(int(bool(n["field"]))+int(bool(n["value"]))+int(bool(n["coupling"]))!=1)throw std::runtime_error(path+" requires exactly one field/value/coupling");
    MaterialStateConfig b;b.field=optional<std::string>(n,"field","",path);b.source=optional<std::string>(n,"source",b.field,path);
    b.coupling=optional<std::string>(n,"coupling","",path);b.unit=optional<std::string>(n,"unit","",path);
    b.time_level=optional<std::string>(n,"time_level",material?"accepted":"current",path);b.component=optional<int>(n,"component",0,path);b.refresh=optional<std::string>(n,"refresh","",path);
    if(n["value"]){b.value=n["value"].as<double>();if(!std::isfinite(*b.value))throw std::runtime_error(path+" has non-finite value");}return b;
}
using FieldSets=std::map<std::string,std::vector<std::string>>;
std::vector<std::string> compositionFields(const YAML::Node& n,const FieldSets& sets,const std::set<std::string>& names,const std::string& path) {
    std::vector<std::string> result;
    if(n.IsSequence())result=n.as<std::vector<std::string>>();
    else if(n.IsScalar()){const auto s=n.as<std::string>();auto f=sets.find(s);result=f==sets.end()?std::vector<std::string>{s}:f->second;}
    else if(n.IsMap()&&n["name"]){const auto s=n["name"].as<std::string>();auto f=sets.find(s);if(f==sets.end())throw std::runtime_error("Unknown field set: "+s);result=f->second;}
    else throw std::runtime_error(path+" requires fields or a named field set");
    std::set<std::string> unique;for(const auto& f:result)if(!names.count(f)||!unique.insert(f).second)throw std::runtime_error(path+" has unknown or duplicate field: "+f);return result;
}
KernelConfig compositionItem(const YAML::Node& n,const FieldSets& sets,const std::set<std::string>& names,const std::string& path) {
    const std::set<std::string> keys={"type","name","test_field","trial_field","output_field","trial_state","fields","coefficient","scale","transpose","attributes","bindings","parameters","material_map","material_state","time_derivative","diagnostic_group","representation","preconditioning","integration_order","integration_rule","mixing_precision"};
    for(const auto& x:n)if(!keys.count(x.first.as<std::string>()))throw std::runtime_error("Unknown contribution setting: "+path+"."+x.first.as<std::string>());
    KernelConfig k;k.type=required<std::string>(n,"type",path);k.name=required<std::string>(n,"name",path);if(k.name.empty())throw std::runtime_error(path+".name must not be empty");
    k.output_field=optional<std::string>(n,"output_field","",path);k.test_field=optional<std::string>(n,"test_field","",path);k.trial_field=optional<std::string>(n,"trial_field","",path);k.trial_state=optional<std::string>(n,"trial_state","current",path);
    if(k.trial_state!="current"&&k.trial_state!="snapshot"&&k.trial_state!="accepted")throw std::runtime_error(path+".trial_state must be current, snapshot or accepted");k.attributes=attributes(n,path);
    for(const auto& f:{k.test_field,k.trial_field,k.output_field})if(!f.empty()&&!names.count(f))throw std::runtime_error(path+" references unknown field: "+f);
    k.scale=optional<double>(n,"scale",1.,path);if(!std::isfinite(k.scale))throw std::runtime_error(path+" has non-finite scale");k.transpose=optional<bool>(n,"transpose",false,path);k.time_derivative=optional<bool>(n,"time_derivative",false,path);
    k.mixing_precision=optional<std::string>(n,"mixing_precision","fp64",path);if(k.mixing_precision!="fp64"&&k.mixing_precision!="fp32")throw std::runtime_error(path+" has unknown mixing precision");
    k.representation=optional<std::string>(n,"representation","auto",path);if(k.representation!="auto"&&k.representation!="native"&&k.representation!="structured")throw std::runtime_error(path+" has unknown representation");k.preconditioning=optional<bool>(n,"preconditioning",true,path);k.integration_order=optional<int>(n,"integration_order",-1,path);if(k.integration_order< -1)throw std::runtime_error(path+".integration_order must be -1 or nonnegative");
    k.diagnostic_group=optional<std::string>(n,"diagnostic_group","",path);k.material_map=optional<std::string>(n,"material_map","",path);
    if(n["fields"])k.fields=compositionFields(n["fields"],sets,names,path+".fields");
    if(n["coefficient"]){auto c=scalarParameter(n["coefficient"],path+".coefficient");if(std::holds_alternative<double>(c)){k.coefficient.type="constant";k.coefficient.value=std::get<double>(c);}else if(std::holds_alternative<std::string>(c))k.coefficient_name=std::get<std::string>(c);else throw std::runtime_error(path+".coefficient requires a number or named coefficient");}
    if(n["parameters"]){if(!n["parameters"].IsMap())throw std::runtime_error(path+".parameters requires a map");k.parameters=componentParameters(n["parameters"],path+".parameters",false);}
    for(const auto* section:{"bindings","material_state"})if(n[section]){if(!n[section].IsMap())throw std::runtime_error(path+"."+section+" requires a map");auto& dest=std::string(section)=="bindings"?k.bindings:k.material_state;for(const auto& x:n[section])dest.emplace(x.first.as<std::string>(),compositionBinding(x.second,path+"."+section+"."+x.first.as<std::string>(),std::string(section)=="material_state"));}
    k.integration_rule=optional<std::string>(n,"integration_rule","gauss",path);
    if(k.integration_rule!="gauss"&&k.integration_rule!="nodal")throw std::runtime_error(path+" invalid integration_rule");
    if(k.integration_rule=="nodal"&&k.integration_order!=-1)throw std::runtime_error(path+" nodal rule does not accept integration_order");
    return k;
}
EquationConfig compositionForm(const YAML::Node& n,const std::vector<std::string>& fallback,const FieldSets& sets,const std::set<std::string>& names,const std::string& path) {
    if(!n.IsMap())throw std::runtime_error(path+" requires an equation map");
    const std::set<std::string> keys={"fields","kernels","boundary_conditions","observables","zero_mean_fields","saddle_blocks","local_algebra"};for(const auto& x:n)if(!keys.count(x.first.as<std::string>()))throw std::runtime_error("Unknown equation setting: "+path+"."+x.first.as<std::string>());
    EquationConfig e;e.local_algebra=optional<bool>(n,"local_algebra",false,path);e.fields=n["fields"]?compositionFields(n["fields"],sets,names,path+".fields"):fallback;
    if(e.fields.empty())throw std::runtime_error(path+" has no unknown fields");
    for(const auto* section:{"kernels","observables"})if(n[section]){if(!n[section].IsSequence())throw std::runtime_error(path+"."+section+" requires a sequence");auto& dest=std::string(section)=="kernels"?e.kernels:e.observables;for(std::size_t i=0;i<n[section].size();++i)dest.push_back(compositionItem(n[section][i],sets,names,path+"."+section+"["+std::to_string(i)+"]"));}
    if(n["zero_mean_fields"])e.zero_mean_fields=compositionFields(n["zero_mean_fields"],sets,names,path+".zero_mean_fields");
    if(n["saddle_blocks"]){if(!n["saddle_blocks"].IsSequence())throw std::runtime_error(path+".saddle_blocks requires a sequence");for(const auto& b:n["saddle_blocks"])e.saddle_blocks.emplace_back(required<std::string>(b,"primary",path),required<std::string>(b,"multiplier",path));}
    if(n["boundary_conditions"]){if(!n["boundary_conditions"].IsSequence())throw std::runtime_error(path+".boundary_conditions requires a sequence");for(std::size_t i=0;i<n["boundary_conditions"].size();++i){const auto b=n["boundary_conditions"][i];const auto bp=path+".boundary_conditions["+std::to_string(i)+"]";BoundaryConfig c;
        const std::set<std::string> allowed={"name","type","field","fields","attributes","value","h","exterior_value","unit","exterior_unit","parameters","vector_value","bindings","material_state","material_map","integration_order","integration_rule"};for(const auto& x:b)if(!allowed.count(x.first.as<std::string>()))throw std::runtime_error("Unknown boundary setting: "+bp+"."+x.first.as<std::string>());
        c.name=required<std::string>(b,"name",bp);c.type=required<std::string>(b,"type",bp);c.field=optional<std::string>(b,"field","",bp);if(b["fields"])c.fields=compositionFields(b["fields"],sets,names,bp+".fields");c.attributes=attributes(b,bp);
        const auto value=b[c.type=="robin"||c.type=="convective"?"h":"value"];if(value){auto v=scalarParameter(value,bp);if(std::holds_alternative<double>(v)){c.value=std::get<double>(v);c.h=c.value;}else if(std::holds_alternative<std::string>(v))c.coefficient=std::get<std::string>(v);else throw std::runtime_error(bp+" requires a scalar value or named coefficient");}
        if(b["vector_value"]) c.vector_value=b["vector_value"].as<std::vector<double>>();
        c.exterior_value=optional<double>(b,"exterior_value",0,bp);c.unit=optional<std::string>(b,"unit","",bp);c.exterior_unit=optional<std::string>(b,"exterior_unit","",bp);
        if(b["parameters"])c.parameters=componentParameters(b["parameters"],bp+".parameters",false);
        c.material_map=optional<std::string>(b,"material_map","",bp);
        c.integration_rule=optional<std::string>(b,"integration_rule","gauss",bp);
        if(c.integration_rule!="gauss"&&c.integration_rule!="nodal")throw std::runtime_error(bp+" invalid integration_rule");
        c.integration_order=optional<int>(b,"integration_order",-1,bp);
        if(c.integration_rule=="nodal"&&c.integration_order!=-1)throw std::runtime_error(bp+" nodal rule does not accept integration_order");
        if(c.integration_order < -1) throw std::runtime_error(bp+" invalid integration_order");
        for(const auto* section:{"bindings","material_state"})if(b[section]){
            if(!b[section].IsMap())throw std::runtime_error(bp+"."+section+" requires a map");
            auto& dest=std::string(section)=="bindings"?c.bindings:c.material_state;
            for(const auto& x:b[section])dest.emplace(x.first.as<std::string>(),compositionBinding(x.second,bp+"."+section+"."+x.first.as<std::string>(),std::string(section)=="material_state"));
        }
        e.boundary_conditions.push_back(std::move(c));}}
    return e;
}

void resolveCompositionFiles(SystemConfig& system,const std::filesystem::path& parent) {
    auto form=[&](EquationConfig& equation){for(auto* items:{&equation.kernels,&equation.observables})for(auto& k:*items)for(auto& x:k.parameters)if(x.first.size()>=5&&x.first.substr(x.first.size()-5)=="_file")if(auto value=std::get_if<std::string>(&x.second);value&&!value->empty()){std::filesystem::path file=*value;if(file.is_relative())*value=(parent/file).lexically_normal().string();}};
    form(system.equation);if(system.composition)for(auto* equation:{&system.composition->left,&system.composition->right,&system.composition->normalization,&system.composition->equilibrium})form(*equation);
}

std::shared_ptr<EquationCompositionConfig> compositionSpec(const YAML::Node& node,const SystemConfig& system,const FieldSets& field_sets,const std::set<std::string>& field_names,const std::string& p) {
            auto spec=std::make_shared<EquationCompositionConfig>();
            if(node["eigenproblem"]){const auto e=node["eigenproblem"];spec->eigenproblem=true;
                const std::set<std::string> keys={"left","right","normalization","normalization_value","options","audit_combination"};for(const auto& x:e)if(!keys.count(x.first.as<std::string>()))throw std::runtime_error("Unknown eigenproblem setting");
                spec->left=compositionForm(e["left"],system.equation.fields,field_sets,field_names,p+".eigenproblem.left");
                spec->right=compositionForm(e["right"],spec->left.fields,field_sets,field_names,p+".eigenproblem.right");
                if(e["normalization"])spec->normalization=compositionForm(e["normalization"],spec->left.fields,field_sets,field_names,p+".eigenproblem.normalization");else spec->normalization.fields=spec->left.fields;
                spec->normalization_value=optional<double>(e,"normalization_value",1.,p);
                if(e["audit_combination"]){spec->audit_combination=e["audit_combination"].as<std::vector<double>>();if(spec->audit_combination.size()!=2)throw std::runtime_error("Eigen audit combination requires two scalars");}
                if(e["options"])spec->eigen_options=componentParameters(e["options"],p+".eigenproblem.options",false);
            }
            if(node["initial_state"]){const auto i=node["initial_state"];spec->initial_state=true;
                const std::set<std::string> keys={"scale_by_eigenvalue","equilibrium","equilibrium_scale_by_eigenvalue"};for(const auto& x:i)if(!keys.count(x.first.as<std::string>()))throw std::runtime_error("Unknown initial_state setting");
                if(i["scale_by_eigenvalue"])spec->scale_by_eigenvalue=i["scale_by_eigenvalue"].as<std::vector<std::string>>();
                if(i["equilibrium"])spec->equilibrium=compositionForm(i["equilibrium"],{},field_sets,field_names,p+".initial_state.equilibrium");
                if(i["equilibrium_scale_by_eigenvalue"])spec->equilibrium_scale_by_eigenvalue=i["equilibrium_scale_by_eigenvalue"].as<std::vector<std::string>>();
            }
            return spec;
}

CoefficientConfig parseNamedCoefficient(const YAML::Node& node, const std::string& path)
{
    CoefficientConfig result = parseCoefficientFields(node, path);
    result.name = required<std::string>(node, "name", path);
    result.type = required<std::string>(node, "type", path);
    validateCoefficient(result, node, path);
    return result;
}

SolverConfig readSolver(const YAML::Node& solver, SolverConfig result, const std::string& path)
{
    if (solver) {
        allowedKeys(solver, {"type", "preconditioner", "relative_tolerance", "absolute_tolerance",
            "mass_relative_tolerance", "pressure_relative_tolerance", "helmholtz_relative_tolerance",
            "max_iterations", "print_level", "krylov_dimension", "chebyshev_order", "local_ilu"}, path);
        result.type = optional<std::string>(solver, "type", result.type, path);
        result.preconditioner = optional<std::string>(solver, "preconditioner", result.preconditioner, path);
        result.relative_tolerance = optional<double>(
            solver, "relative_tolerance", result.relative_tolerance, path);
        result.absolute_tolerance = optional<double>(
            solver, "absolute_tolerance", result.absolute_tolerance, path);
        result.mass_relative_tolerance = optional<double>(
            solver, "mass_relative_tolerance", result.mass_relative_tolerance,
            path);
        result.pressure_relative_tolerance = optional<double>(
            solver, "pressure_relative_tolerance", result.pressure_relative_tolerance,
            path);
        result.helmholtz_relative_tolerance = optional<double>(
            solver, "helmholtz_relative_tolerance", result.helmholtz_relative_tolerance,
            path);
        result.max_iterations = optional<int>(
            solver, "max_iterations", result.max_iterations, path);
        result.print_level = optional<int>(solver, "print_level", result.print_level, path);
        result.krylov_dimension = optional<int>(solver, "krylov_dimension", result.krylov_dimension, path);
        result.chebyshev_order = optional<int>(solver, "chebyshev_order", result.chebyshev_order, path);
        if (const auto ilu = solver["local_ilu"]) {
            const auto ip = path + ".local_ilu";
            if (result.preconditioner != "local_ilu")
                throw std::runtime_error(ip + " requires preconditioner: local_ilu");
            allowedKeys(ilu, {"fill_level", "reordering", "triangular_solve", "lower_iterations", "upper_iterations"}, ip);
            auto& c = result.local_ilu;
            c.fill_level = optional<int>(ilu, "fill_level", c.fill_level, ip);
            c.reordering = optional<std::string>(ilu, "reordering", c.reordering, ip);
            c.triangular_solve = optional<std::string>(ilu, "triangular_solve", c.triangular_solve, ip);
            c.lower_iterations = optional<int>(ilu, "lower_iterations", c.lower_iterations, ip);
            c.upper_iterations = optional<int>(ilu, "upper_iterations", c.upper_iterations, ip);
            if ((ilu["lower_iterations"] || ilu["upper_iterations"]) && c.triangular_solve != "iterative")
                throw std::runtime_error(ip + " iteration counts require triangular_solve: iterative");
        }
    }
    if (result.relative_tolerance <= 0.0 || result.absolute_tolerance < 0.0 ||
        result.mass_relative_tolerance <= 0.0 ||
        result.pressure_relative_tolerance <= 0.0 ||
        result.helmholtz_relative_tolerance <= 0.0 ||
        result.max_iterations <= 0 || result.krylov_dimension <= 0 ||
        result.chebyshev_order < 1 || result.chebyshev_order > 5) {
        throw std::runtime_error(path + " has invalid convergence controls");
    }
    const auto& ilu = result.local_ilu;
    if (ilu.fill_level < 0 || ilu.fill_level > 1 ||
        (ilu.reordering != "none" && ilu.reordering != "rcm") ||
        (ilu.triangular_solve != "direct" && ilu.triangular_solve != "iterative") ||
        ilu.lower_iterations < 1 || ilu.upper_iterations < 1)
        throw std::runtime_error(path + ".local_ilu has invalid fill, reordering or triangular solve controls");
    return result;
}

} // namespace

CaseConfig CaseLoader::load(const std::string& path) const
{
    YAML::Node root;
    try { root = YAML::LoadFile(path); }
    catch (const YAML::Exception& error) { throw std::runtime_error("Cannot load case '" + path + "': " + error.what()); }
    if (!root.IsMap()) { throw std::runtime_error("case root must be a mapping"); }

    allowedKeys(root,{"case_version","modules","runtime","meshes","fields","coefficients","tables",
        "materials","material_maps","systems","solve","coupling","time","output","visualization"},"case");
    CaseConfig config;
    config.version = required<int>(root, "case_version", "case");
    if (config.version != 3) { throw std::runtime_error("case.case_version must be 3; archived inputs require the 4D release"); }
    if (root["runtime"]) {
        allowedKeys(root["runtime"],{"device","device_policy","device_ids"},"case.runtime");
        config.device = optional<std::string>(root["runtime"], "device", config.device, "case.runtime");
        config.device_policy = optional<std::string>(
            root["runtime"], "device_policy", config.device_policy, "case.runtime");
        if (root["runtime"]["device_ids"]) {
            if (!root["runtime"]["device_ids"].IsSequence()) {
                throw std::runtime_error("case.runtime.device_ids must be a sequence");
            }
            config.device_ids = root["runtime"]["device_ids"].as<std::vector<int>>();
        }
        if (config.device_policy != "exclusive" &&
            config.device_policy != "round_robin_shared" &&
            config.device_policy != "explicit") {
            throw std::runtime_error(
                "case.runtime.device_policy must be exclusive, round_robin_shared, or explicit");
        }
        if (config.device_policy == "explicit" && config.device_ids.empty()) {
            throw std::runtime_error("case.runtime.device_ids is required for explicit device policy");
        }
    }
    if (root["modules"]) {
        if (!root["modules"].IsSequence()) { throw std::runtime_error("case.modules must be a sequence"); }
        config.modules = root["modules"].as<std::vector<std::string>>();
    } else {
        throw std::runtime_error("case.modules must explicitly declare module composition");
    }

    requireSequence(root, "meshes");
    std::set<std::string> mesh_names;
    for (std::size_t i = 0; i < root["meshes"].size(); ++i) {
        const auto node = root["meshes"][i];
        const std::string p = "case.meshes[" + std::to_string(i) + "]";
        allowedKeys(node,{"name","file","nx","ny","lx","ly","refinement_steps","parallel"},p);
        MeshConfig mesh;
        mesh.name = required<std::string>(node, "name", p);
        mesh.file = optional<std::string>(node, "file", "", p);
        mesh.nx = optional<int>(node, "nx", 0, p);
        mesh.ny = optional<int>(node, "ny", 0, p);
        mesh.lx = optional<double>(node, "lx", 1.0, p);
        mesh.ly = optional<double>(node, "ly", 1.0, p);
        mesh.refinement_steps = optional<int>(node, "refinement_steps", 0, p);
        mesh.parallel = optional<bool>(node, "parallel", false, p);
        if (!mesh_names.insert(mesh.name).second) { throw std::runtime_error(p + ".name is duplicated: " + mesh.name); }
        if (!mesh.file.empty()) {
            std::filesystem::path mesh_path(mesh.file);
            if (mesh_path.is_relative()) {
                mesh_path = std::filesystem::absolute(std::filesystem::path(path)).parent_path() / mesh_path;
            }
            mesh.file = mesh_path.lexically_normal().string();
        }
        if ((mesh.file.empty() && (mesh.nx <= 0 || mesh.ny <= 0)) || mesh.lx <= 0.0 ||
            mesh.ly <= 0.0 || mesh.refinement_steps < 0) {
            throw std::runtime_error(p + " requires file or positive dimensions, and non-negative refinement_steps");
        }
        config.meshes.push_back(mesh);
    }

    // Material declarations are intentionally parsed into a small, domain-neutral
    // representation.  Thermal (and future physics modules) own the meaning of
    // individual keys; the loader only enforces deterministic structure and finite
    // numeric data.
    std::set<std::string> material_names;
    if (root["materials"]) {
        requireSequence(root, "materials");
        for (std::size_t i = 0; i < root["materials"].size(); ++i) {
            const auto node = root["materials"][i];
            const std::string p = "case.materials[" + std::to_string(i) + "]";
            MaterialConfig material;
            material.name = required<std::string>(node, "name", p);
            material.id = optional<std::string>(node, "id", material.name, p);
            material.model = optional<std::string>(node, "model", material.name, p);
            material.phase = optional<std::string>(node, "phase", "solid", p);
            if (node["allowed_phases"]) material.allowed_phases = node["allowed_phases"].as<std::vector<std::string>>();
            if (node["reference_composition"]) {
                const auto c = node["reference_composition"];
                material.composition_basis = required<std::string>(c, "basis", p + ".reference_composition");
                material.composition_source = optional<std::string>(c, "source", "", p);
                if (!c["components"] || !c["components"].IsMap()) throw std::runtime_error("Composition components must be a mapping");
                for (const auto& entry : c["components"]) material.composition.emplace_back(entry.first.as<std::string>(), entry.second.as<double>());
            }
            if (node["metadata"]) {
                if (!node["metadata"].IsMap()) throw std::runtime_error("Material metadata must be a mapping");
                for (const auto& entry : node["metadata"]) material.metadata.emplace(entry.first.as<std::string>(), entry.second.as<std::string>());
            }
            if (material.name.empty() || material.id.empty()) throw std::runtime_error(p + " requires non-empty name/id");
            if (!material_names.insert(material.name).second) throw std::runtime_error(p + ".name is duplicated: " + material.name);
            if (node["properties"] && !node["properties"].IsMap()) throw std::runtime_error(p + ".properties must be a mapping");
            for (const auto& entry : node["properties"]) {
                const std::string key = entry.first.as<std::string>();
                const auto prop = entry.second;
                if (!prop.IsMap()) throw std::runtime_error(p + ".properties." + key + " must be a mapping");
                MaterialPropertyConfig value;
                value.provider = required<std::string>(prop, "provider", p + ".properties." + key);
                value.unit = canonicalUnit(required<std::string>(prop, "unit", p + ".properties." + key));
                const std::set<std::string> supported_fields = {"provider", "unit", "value", "execution", "staging", "parameters", "valid_range", "provider_version"};
                for (const auto& item : prop) if (!supported_fields.count(item.first.as<std::string>()))
                    throw std::runtime_error("Unsupported property request/descriptor field: " + item.first.as<std::string>());
                value.has_value = bool(prop["value"]);
                if (prop["value"]) value.value = prop["value"].as<double>();
                if (prop["provider_version"]) value.provider_version = prop["provider_version"].as<std::string>();
                if (prop["valid_range"]) {
                    const auto range = prop["valid_range"];
                    if (!range.IsSequence() || range.size() != 2) throw std::runtime_error("valid_range requires [minimum,maximum]");
                    const double lo=range[0].as<double>(), hi=range[1].as<double>();
                    if (!std::isfinite(lo) || !std::isfinite(hi) || lo>hi) throw std::runtime_error("Invalid valid_range");
                    value.valid_range = std::make_pair(lo,hi);
                }
                if (prop["execution"]) value.execution = prop["execution"].as<std::string>();
                if (prop["staging"]) value.staging = prop["staging"].as<std::string>();
                if (prop["parameters"]) {
                    if (!prop["parameters"].IsMap()) throw std::runtime_error(p + ".properties." + key + ".parameters must be a mapping");
                    for (const auto& parameter : prop["parameters"]) {
                        const auto n = parameter.second;
                        double v = 0.0;
                        if (n.IsMap() && n["value"]) {
                            v = n["value"].as<double>();
                            if (!n["unit"] || n["unit"].as<std::string>().empty()) {
                                throw std::runtime_error(p + ".properties." + key + ".parameters." +
                                                         parameter.first.as<std::string>() + " requires unit");
                            }
                            value.parameter_units.emplace(parameter.first.as<std::string>(),
                                                         canonicalUnit(n["unit"].as<std::string>()));
                        }
                        else if (n.IsScalar()) {
                            const std::string text = n.as<std::string>();
                            char* end = nullptr;
                            errno = 0;
                            v = std::strtod(text.c_str(), &end);
                            if (end != text.c_str() && *end == '\0' && errno != ERANGE) {
                                if (!std::isfinite(v)) throw std::runtime_error(p + ".properties." + key + " contains a non-finite parameter");
                                value.parameters.emplace(parameter.first.as<std::string>(), v);
                                continue;
                            }
                            value.string_parameters.emplace(parameter.first.as<std::string>(), text);
                            continue;
                        } else throw std::runtime_error(p + ".properties." + key + ".parameters values must be numeric, text, or {value,unit}");
                        if (!std::isfinite(v)) throw std::runtime_error(p + ".properties." + key + " contains a non-finite parameter");
                        value.parameters.emplace(parameter.first.as<std::string>(), v);
                    }
                }
                if (!std::isfinite(value.value)) throw std::runtime_error(p + ".properties." + key + ".value must be finite");
                material.properties.emplace(key, std::move(value));
            }
            config.materials.push_back(std::move(material));
        }
    }
    std::set<std::string> material_map_names;
    if (root["material_maps"]) {
        requireSequence(root, "material_maps");
        for (std::size_t i = 0; i < root["material_maps"].size(); ++i) {
            const auto node = root["material_maps"][i];
            const std::string p = "case.material_maps[" + std::to_string(i) + "]";
            MaterialMapConfig map;
            map.name = required<std::string>(node, "name", p);
            map.mesh = required<std::string>(node, "mesh", p);
            if (!material_map_names.insert(map.name).second) throw std::runtime_error(p + ".name is duplicated: " + map.name);
            if (!node["assignments"] || !node["assignments"].IsSequence()) throw std::runtime_error(p + ".assignments must be a sequence");
            for (std::size_t j = 0; j < node["assignments"].size(); ++j) {
                const auto a = node["assignments"][j];
                const std::string ap = p + ".assignments[" + std::to_string(j) + "]";
                MaterialMapConfig::Assignment assignment;
                assignment.material = required<std::string>(a, "material", ap);
                if (!material_names.count(assignment.material)) throw std::runtime_error(ap + " references unknown material: " + assignment.material);
                assignment.attributes = attributes(a, ap);
                if (assignment.attributes.empty()) throw std::runtime_error(ap + ".attributes must not be empty");
                map.assignments.push_back(std::move(assignment));
            }
            config.material_maps.push_back(std::move(map));
        }
    }

    const YAML::Node field_nodes = root["fields"];
    if (!field_nodes || !field_nodes.IsSequence()) { throw std::runtime_error("case.fields must be a sequence"); }
    std::set<std::string> field_names;
    std::map<std::string, std::vector<std::string>> field_sets;
    auto expandName = [](const std::string& pattern, int index) {
        const std::string token = "{index}";
        const auto position = pattern.find(token);
        if (position == std::string::npos) {
            return pattern + "_" + std::to_string(index);
        }
        std::string result = pattern;
        result.replace(position, token.size(), std::to_string(index));
        if (result.find(token) != std::string::npos) {
            throw std::runtime_error("field name pattern may contain only one {index} token");
        }
        return result;
    };
    for (std::size_t i = 0; i < field_nodes.size(); ++i) {
        const auto node = field_nodes[i];
        const std::string p = "case.fields[" + std::to_string(i) + "]";
        allowedKeys(node,{"name","count","name_pattern","mesh","family","order","components","initial_value","initial_function","quantity","unit"},p);
        const std::string base_name = required<std::string>(node, "name", p);
        const int count = optional<int>(node, "count", 1, p);
        const std::string pattern = optional<std::string>(
            node, "name_pattern", base_name + "_{index}", p);
        if (count <= 0) { throw std::runtime_error(p + ".count must be positive"); }
        auto& generated_names = field_sets[base_name];
        if (!generated_names.empty()) {
            throw std::runtime_error(p + ".name duplicates a field set: " + base_name);
        }
        for (int index = 0; index < count; ++index) {
            FieldConfig field;
            field.name = count == 1 ? base_name : expandName(pattern, index);
            field.mesh = required<std::string>(node, "mesh", p);
            field.family = optional<std::string>(node, "family", "H1", p);
            field.order = optional<int>(node, "order", 1, p);
            field.components = optional<int>(node, "components", 1, p);
            field.initial_value = optional<double>(node, "initial_value", 0.0, p);
            field.initial_function=optional<std::string>(node,"initial_function","",p);
            if(!field.initial_function.empty()&&node["initial_value"])throw std::runtime_error(p+" chooses initial_value or initial_function, not both");
            field.quantity=optional<std::string>(node,"quantity","",p);field.unit=optional<std::string>(node,"unit","",p);
            if (!field_names.insert(field.name).second) {
                throw std::runtime_error(p + ".name is duplicated: " + field.name);
            }
            if (!mesh_names.count(field.mesh)) {
                throw std::runtime_error(p + ".mesh references unknown mesh: " + field.mesh);
            }
            if (field.family != "H1" && field.family != "L2" && field.family != "RT") {
                throw std::runtime_error(p + ".family must be H1, L2, or RT");
            }
            if (field.order < 0 || field.components <= 0) {
                throw std::runtime_error(p + " has invalid order/components");
            }
            config.fields.push_back(field);
            generated_names.push_back(field.name);
        }
    }

    std::set<std::string> coefficient_names;
    std::map<std::string, YAML::Node> table_definitions;
    if (root["tables"]) {
        if (!root["tables"].IsSequence()) throw std::runtime_error("case.tables must be a sequence");
        for (std::size_t i = 0; i < root["tables"].size(); ++i) {
            const auto definition = root["tables"][i];
            const std::string table_path = "case.tables[" + std::to_string(i) + "]";
            const std::string name = required<std::string>(definition, "name", table_path);
            if (!table_definitions.emplace(name, definition).second) {
                throw std::runtime_error(table_path + ".name is duplicated: " + name);
            }
        }
    }
    if (root["coefficients"]) {
        if (!root["coefficients"].IsSequence()) {
            throw std::runtime_error("case.coefficients must be a sequence");
        }
        for (std::size_t i = 0; i < root["coefficients"].size(); ++i) {
            const std::string p = "case.coefficients[" + std::to_string(i) + "]";
            YAML::Node coefficient_node = root["coefficients"][i];
            if (coefficient_node["table"] && coefficient_node["table"].IsScalar()) {
                const std::string reference = coefficient_node["table"].as<std::string>();
                const auto table = table_definitions.find(reference);
                if (table == table_definitions.end()) throw std::runtime_error(p + ".table references unknown table: " + reference);
                YAML::Node merged = YAML::Clone(table->second);
                for (const auto& entry : coefficient_node) {
                    const std::string key = entry.first.as<std::string>();
                    if (key != "table") merged[key] = entry.second;
                }
                coefficient_node = merged;
            }
            auto coefficient = parseNamedCoefficient(coefficient_node, p);
            if (root["coefficients"][i]["table"] && root["coefficients"][i]["table"].IsScalar()) {
                coefficient.table_reference = root["coefficients"][i]["table"].as<std::string>();
            }
            if (!coefficient.file.empty()) {
                const auto file_path = std::filesystem::path(coefficient.file);
                if (file_path.is_relative()) {
                    coefficient.file = (std::filesystem::path(path).parent_path() / file_path).lexically_normal().string();
                }
            }
            if (!coefficient_names.insert(coefficient.name).second) {
                throw std::runtime_error(p + ".name is duplicated: " + coefficient.name);
            }
            config.coefficients.push_back(std::move(coefficient));
        }
    }

    const YAML::Node system_nodes = root["systems"];
    if (!system_nodes || !system_nodes.IsSequence()) { throw std::runtime_error("case.systems must be a sequence"); }
    std::set<std::string> system_names;
    for (std::size_t i = 0; i < system_nodes.size(); ++i) {
        const auto node = system_nodes[i];
        const std::string p = "case.systems[" + std::to_string(i) + "]";
        SystemConfig system;
        system.name = required<std::string>(node, "name", p);
        system.type = optional<std::string>(node, "type", "composed", p);
        const std::set<std::string> keys = {"name", "type", "equation", "assembly", "solver",
            "material_map", "material_state", "source_unit", "parameters", "execution",
            "bindings", "eigenproblem", "initial_state"};
        for (const auto& entry : node)
            if (!keys.count(entry.first.as<std::string>()))
                throw std::runtime_error(p + "." + entry.first.as<std::string>() + " is not a recognized system setting");
        system.equation = compositionForm(node["equation"], {}, field_sets, field_names, p + ".equation");
        system.assembly = optional<std::string>(node, "assembly", "auto", p);
        if (system.assembly != "auto" && system.assembly != "full" && system.assembly != "partial")
            throw std::runtime_error(p + ".assembly must be auto, full, or partial");
        for (const auto* section : {"parameters", "execution"}) if (node[section]) {
            if (!node[section].IsMap()) throw std::runtime_error(p + "." + section + " must be a mapping");
            (std::string(section) == "parameters" ? system.parameters : system.execution) =
                componentParameters(node[section], p + "." + section, false);
        }
        validateExecutionParameters(system);
        system.material_map = optional<std::string>(node, "material_map", "", p);
        system.source_unit = optional<std::string>(node, "source_unit", "", p);
        if (!system.material_map.empty() && !material_map_names.count(system.material_map))
            throw std::runtime_error(p + ".material_map references unknown material map: " + system.material_map);
        for (const auto* section : {"material_state", "bindings"}) if (node[section]) {
            if (!node[section].IsMap()) throw std::runtime_error(p + "." + section + " must be a mapping");
            auto& destination = std::string(section) == "material_state" ? system.material_state : system.bindings;
            for (const auto& entry : node[section])
                destination.emplace(entry.first.as<std::string>(), compositionBinding(entry.second,
                    p + "." + section + "." + entry.first.as<std::string>(), std::string(section) == "material_state"));
        }
        if (!system_names.insert(system.name).second)
            throw std::runtime_error(p + ".name is duplicated: " + system.name);
        system.solver = readSolver(node["solver"], system.solver, p + ".solver");
        if (system.type == "composed" || system.type == "transient_composed")
            system.composition = compositionSpec(node, system, field_sets, field_names, p);
        else if (node["eigenproblem"] || node["initial_state"])
            throw std::runtime_error(p + " eigenproblem/initial_state requires a composed equation");
        resolveCompositionFiles(system, std::filesystem::absolute(path).parent_path());
        config.systems.push_back(system);
    }

    YAML::Node solve = root["solve"];
    YAML::Node eigenvalue;
    if (solve) {
        if (!solve.IsMap()) { throw std::runtime_error("case.solve must be a mapping"); }
        const std::set<std::string> solve_keys = {"mode", "eigenvalue", "groups", "initialize", "initial_state"};
        for (const auto& entry : solve) {
            const std::string key = entry.first.as<std::string>();
            if (!solve_keys.count(key)) {
                throw std::runtime_error(
                    "case.solve." + key + " is not a recognized solve setting");
            }
        }
        config.solve.mode = optional<std::string>(
            solve, "mode", config.solve.mode, "case.solve");
        config.solve.initial_state = optional<std::string>(
            solve, "initial_state", config.solve.initial_state, "case.solve");
        if (config.solve.initial_state != "none" && config.solve.initial_state != "steady") {
            throw std::runtime_error("case.solve.initial_state must be none or steady");
        }
        if(solve["initialize"]) {
            config.solve.initialize=solve["initialize"].as<std::vector<std::string>>();
            std::set<std::string> seen;
            for(const auto& name:config.solve.initialize)
                if(!system_names.count(name)||!seen.insert(name).second)
                    throw std::runtime_error("Unknown or duplicate initialization equation: "+name);
        }
        if (const auto groups = solve["groups"]) {
            if (!groups.IsSequence()) { throw std::runtime_error("case.solve.groups must be a sequence"); }
            auto names = system_names;
            std::set<std::string> members;
            for (std::size_t i = 0; i < groups.size(); ++i) {
                const auto node = groups[i];
                const std::string path = "case.solve.groups[" + std::to_string(i) + "]";
                SolveConfig::Group group;
                if (!node.IsMap()) { throw std::runtime_error(path + " must be a mapping"); }
                for (const auto& entry : node) {
                    const auto key = entry.first.as<std::string>();
                    if (key != "name" && key != "equations" && key != "solve_mode" &&
                        key != "solver" && key != "newton") {
                        throw std::runtime_error(path + "." + key + " is not a recognized group setting");
                    }
                }
                group.name = required<std::string>(node, "name", path);
                group.equations = required<std::vector<std::string>>(node, "equations", path);
                group.solve_mode = optional<std::string>(node, "solve_mode", "auto", path);
                if (group.name.empty() || !names.insert(group.name).second || group.equations.empty()) {
                    throw std::runtime_error(path + " requires a unique name and at least one equation");
                }
                if (group.solve_mode != "auto" && group.solve_mode != "linear" &&
                    group.solve_mode != "nonlinear") {
                    throw std::runtime_error(path + ".solve_mode must be auto, linear, or nonlinear");
                }
                for (const auto& name : group.equations) {
                    if (!system_names.count(name) || !members.insert(name).second) {
                        throw std::runtime_error(path + " references an unknown or repeated equation " + name);
                    }
                }
                if (const auto solver = node["solver"]) {
                    if (!solver.IsMap()) { throw std::runtime_error(path + ".solver must be a mapping"); }
                    const auto first = std::find_if(config.systems.begin(), config.systems.end(),
                        [&](const SystemConfig& system) { return system.name == group.equations.front(); });
                    group.solver = readSolver(solver, first->solver, path + ".solver");
                }
                if (const auto newton = node["newton"]) {
                    if (!newton.IsMap()) { throw std::runtime_error(path + ".newton must be a mapping"); }
                    for (const auto& entry : newton) {
                        const auto key = entry.first.as<std::string>();
                        if (key == "tangent") { group.newton.tangent = entry.second.as<std::string>(); }
                        else if (key == "relative_tolerance") { group.newton.relative_tolerance = entry.second.as<double>(); }
                        else if (key == "absolute_tolerance") { group.newton.absolute_tolerance = entry.second.as<double>(); }
                        else if (key == "max_iterations") { group.newton.max_iterations = entry.second.as<int>(); }
                        else if (key == "max_backtracks") { group.newton.max_backtracks = entry.second.as<int>(); }
                        else if (key == "preconditioner_interval") { group.newton.preconditioner_interval = entry.second.as<int>(); }
                        else if (key == "print_level") {
                            group.newton.print_level = entry.second.as<int>();
                            if (*group.newton.print_level < 0 || *group.newton.print_level > 1)
                                throw std::runtime_error(path + ".newton.print_level must be 0 or 1");
                        }
                        else if (key == "forcing_term") {
                            group.newton.forcing_term = entry.second.as<std::string>();
                            if (*group.newton.forcing_term != "constant" && *group.newton.forcing_term != "eisenstat_walker")
                                throw std::runtime_error(path + ".newton.forcing_term must be constant or eisenstat_walker");
                        }
                        else if (key == "forcing_eta_initial") {
                            const double v = entry.second.as<double>();
                            if (!std::isfinite(v) || v <= 0.0 || v >= 1.0)
                                throw std::runtime_error(path + ".newton.forcing_eta_initial must be in (0, 1)");
                            group.newton.forcing_eta_initial = v;
                        }
                        else if (key == "forcing_eta_max") {
                            const double v = entry.second.as<double>();
                            if (!std::isfinite(v) || v <= 0.0 || v >= 1.0)
                                throw std::runtime_error(path + ".newton.forcing_eta_max must be in (0, 1)");
                            group.newton.forcing_eta_max = v;
                        }
                        else if (key == "forcing_gamma") {
                            const double v = entry.second.as<double>();
                            if (!std::isfinite(v) || v <= 0.0 || v > 1.0)
                                throw std::runtime_error(path + ".newton.forcing_gamma must be in (0, 1]");
                            group.newton.forcing_gamma = v;
                        }
                        else if (key == "forcing_alpha") {
                            const double v = entry.second.as<double>();
                            if (!std::isfinite(v) || v <= 1.0 || v > 2.0)
                                throw std::runtime_error(path + ".newton.forcing_alpha must be in (1, 2]");
                            group.newton.forcing_alpha = v;
                        }
                        else if (key == "preconditioner_reuse_solves") {
                            const int v = entry.second.as<int>();
                            if (v < 1)
                                throw std::runtime_error(path + ".newton.preconditioner_reuse_solves must be >= 1");
                            group.newton.preconditioner_reuse_solves = v;
                        }
                        else { throw std::runtime_error(path + ".newton." + key + " is not recognized"); }
                    }
                    const std::string forcing = group.newton.forcing_term.value_or("constant");
                    const bool has_ew_params = group.newton.forcing_eta_initial || group.newton.forcing_eta_max ||
                                               group.newton.forcing_gamma || group.newton.forcing_alpha;
                    if (has_ew_params && forcing != "eisenstat_walker") {
                        throw std::runtime_error(path + ".newton.forcing_eta_*/gamma/alpha require forcing_term=eisenstat_walker");
                    }
                    const double eta_init = group.newton.forcing_eta_initial.value_or(0.1);
                    const double eta_max = group.newton.forcing_eta_max.value_or(0.9);
                    if (eta_init > eta_max) {
                        throw std::runtime_error(path + ".newton.forcing_eta_initial cannot exceed forcing_eta_max");
                    }
                }
                config.solve.groups.push_back(std::move(group));
            }
        }
        eigenvalue = solve["eigenvalue"];
        if (eigenvalue) {
            if (!eigenvalue.IsMap()) {
                throw std::runtime_error("case.solve.eigenvalue must be a mapping");
            }
            const std::set<std::string> eigenvalue_keys = {
                "method", "max_iterations", "eigenvalue_tolerance",
                "residual_tolerance", "initial_eigenvalue", "print_level"};
            for (const auto& entry : eigenvalue) {
                const std::string key = entry.first.as<std::string>();
                if (!eigenvalue_keys.count(key)) {
                    throw std::runtime_error(
                        "case.solve.eigenvalue." + key +
                        " is not a recognized eigenvalue setting");
                }
            }
            auto& options = config.solve.eigenvalue;
            options.method = optional<std::string>(
                eigenvalue, "method", options.method, "case.solve.eigenvalue");
            options.max_iterations = optional<int>(
                eigenvalue, "max_iterations", options.max_iterations,
                "case.solve.eigenvalue");
            options.eigenvalue_tolerance = optional<double>(
                eigenvalue, "eigenvalue_tolerance", options.eigenvalue_tolerance,
                "case.solve.eigenvalue");
            options.residual_tolerance = optional<double>(
                eigenvalue, "residual_tolerance", options.residual_tolerance,
                "case.solve.eigenvalue");
            options.initial_eigenvalue = optional<double>(
                eigenvalue, "initial_eigenvalue", options.initial_eigenvalue,
                "case.solve.eigenvalue");
            options.print_level = optional<int>(
                eigenvalue, "print_level", options.print_level,
                "case.solve.eigenvalue");
        }
    }
    if (config.solve.mode != "auto" && config.solve.mode != "steady" &&
        config.solve.mode != "transient" && config.solve.mode != "eigenvalue") {
        throw std::runtime_error(
            "case.solve.mode must be auto, steady, transient, or eigenvalue");
    }

    if (root["coupling"]) {
        config.coupling.scheme = optional<std::string>(
            root["coupling"], "scheme", config.coupling.scheme, "case.coupling");
        config.coupling.max_iterations = optional<int>(root["coupling"], "max_iterations", config.coupling.max_iterations, "case.coupling");
        config.coupling.relative_tolerance = optional<double>(root["coupling"], "relative_tolerance", config.coupling.relative_tolerance, "case.coupling");
        config.coupling.monitor_residual = optional<bool>(root["coupling"], "monitor_residual", false, "case.coupling");
        config.coupling.relaxation = optional<double>(root["coupling"], "relaxation", config.coupling.relaxation, "case.coupling");
        config.coupling.relaxation_method = optional<std::string>(
            root["coupling"], "relaxation_method", config.coupling.relaxation_method,
            "case.coupling");
        config.coupling.anderson_depth = optional<int>(
            root["coupling"], "anderson_depth", config.coupling.anderson_depth, "case.coupling");
        if(const auto scales=root["coupling"]["field_scales"]) {
            if(!scales.IsMap())throw std::runtime_error("case.coupling.field_scales must be a map");
            for(const auto& item:scales) {
                const auto name=item.first.as<std::string>();const auto value=item.second.as<double>();
                if(!std::isfinite(value)||value<=0 || std::none_of(config.fields.begin(),config.fields.end(),[&](const auto& f){return f.name==name;}))
                    throw std::runtime_error("Invalid coupling field scale: "+name);
                config.coupling.field_scales.emplace(name,value);
            }
        }
        if (root["coupling"]["fault_injection"]) {
            const auto fault = root["coupling"]["fault_injection"];
            config.coupling.fault_injection.enabled = optional<bool>(
                fault, "enabled", true, "case.coupling.fault_injection");
            config.coupling.fault_injection.rank = required<int>(
                fault, "rank", "case.coupling.fault_injection");
            config.coupling.fault_injection.subsystem = required<std::string>(
                fault, "subsystem", "case.coupling.fault_injection");
            config.coupling.fault_injection.iteration = required<int>(
                fault, "iteration", "case.coupling.fault_injection");
        }
        config.coupling.mesh_relation = optional<std::string>(root["coupling"], "mesh_relation", config.coupling.mesh_relation, "case.coupling");
        if (root["coupling"]["transfers"]) {
            const YAML::Node transfers = root["coupling"]["transfers"];
            if (!transfers.IsSequence()) { throw std::runtime_error("case.coupling.transfers must be a sequence"); }
            for (std::size_t i = 0; i < transfers.size(); ++i) {
                const std::string p = "case.coupling.transfers[" + std::to_string(i) + "]";
                CouplingConfig::TransferRule rule;
                rule.source = required<std::string>(transfers[i], "source", p);
                rule.target = required<std::string>(transfers[i], "target", p);
                rule.source_field = optional<std::string>(transfers[i], "source_field", "", p);
                rule.target_field = optional<std::string>(transfers[i], "target_field", "", p);
                rule.input = optional<std::string>(transfers[i], "input", "", p);
                rule.purpose = optional<std::string>(transfers[i], "purpose", "field", p);
                rule.frequency = optional<std::string>(transfers[i], "frequency", "per_step", p);
                rule.method = optional<std::string>(transfers[i], "method", "auto", p);
                rule.conservation = optional<std::string>(transfers[i], "conservation", "none", p);
                rule.outside_policy = optional<std::string>(transfers[i], "outside_policy", "error", p);
                rule.outside_value = optional<double>(transfers[i], "outside_value", 0.0, p);
                if (transfers[i]["target_boundary_attributes"]) {
                    rule.target_boundary_attributes =
                        transfers[i]["target_boundary_attributes"].as<std::vector<int>>();
                }
                if (transfers[i]["source_boundary_attributes"]) {
                    rule.source_boundary_attributes =
                        transfers[i]["source_boundary_attributes"].as<std::vector<int>>();
                }
                if (rule.method != "auto" && rule.method != "same_topology" &&
                    rule.method != "gslib_nodal" && rule.method != "boundary_trace" &&
                    rule.method != "interface_flux") {
                    throw std::runtime_error(
                        p + ".method must be auto, same_topology, gslib_nodal, boundary_trace, or interface_flux");
                }
                if (rule.conservation != "none" && rule.conservation != "global_integral" &&
                    rule.conservation != "interface_flux") {
                    throw std::runtime_error(p + ".conservation must be none, global_integral, or interface_flux");
                }
                if (rule.outside_policy != "error" && rule.outside_policy != "zero" &&
                    rule.outside_policy != "constant") {
                    throw std::runtime_error(p + ".outside_policy must be error, zero, or constant");
                }
                if (rule.method == "boundary_trace" && rule.target_boundary_attributes.empty()) {
                    throw std::runtime_error(
                        p + ".target_boundary_attributes is required for boundary_trace");
                }
                if (rule.method == "interface_flux" &&
                    (rule.source_boundary_attributes.empty() ||
                     rule.target_boundary_attributes.empty() ||
                     rule.conservation != "interface_flux")) {
                    throw std::runtime_error(
                        p + ".interface_flux requires source/target boundary attributes and conservation=interface_flux");
                }
                if (rule.frequency != "per_step" && rule.frequency != "per_iteration" &&
                    rule.frequency != "setup") {
                    throw std::runtime_error(p + ".frequency must be setup, per_step, or per_iteration");
                }
                config.coupling.transfers.push_back(rule);
            }
        }
    }
    if (config.coupling.max_iterations <= 0 || config.coupling.relative_tolerance <= 0.0 ||
        config.coupling.relaxation <= 0.0 || config.coupling.relaxation > 1.0) {
        throw std::runtime_error("case.coupling has invalid convergence controls");
    }
    if (config.coupling.relaxation_method != "fixed" &&
        config.coupling.relaxation_method != "fixed_sweep" &&
        config.coupling.relaxation_method != "aitken" &&
        config.coupling.relaxation_method != "anderson") {
        throw std::runtime_error("case.coupling.relaxation_method must be fixed, fixed_sweep, aitken, or anderson");
    }
    if (config.coupling.anderson_depth < 1 || config.coupling.anderson_depth > 8) {
        throw std::runtime_error("case.coupling.anderson_depth must be between 1 and 8");
    }
    if (config.coupling.fault_injection.enabled &&
        (config.coupling.fault_injection.rank < 0 ||
         config.coupling.fault_injection.subsystem.empty() ||
         config.coupling.fault_injection.iteration <= 0)) {
        throw std::runtime_error("case.coupling.fault_injection requires non-negative rank, subsystem, and positive iteration");
    }
    if (config.coupling.scheme != "auto" && config.coupling.scheme != "staggered_once" &&
        config.coupling.scheme != "picard") {
        throw std::runtime_error(
            "case.coupling.scheme must be auto, staggered_once, or picard");
    }
    if (config.coupling.mesh_relation != "same_topology" &&
        config.coupling.mesh_relation != "auto" &&
        config.coupling.mesh_relation != "nonmatching") {
        throw std::runtime_error("case.coupling.mesh_relation must be same_topology, auto, or nonmatching");
    }
    if (root["output"]) {
        config.output.directory = optional<std::string>(root["output"], "directory", config.output.directory, "case.output");
        config.output.metrics = optional<std::string>(root["output"], "metrics", config.output.metrics, "case.output");
        if (root["output"]["file_visualization"]) {
            const auto visualization = root["output"]["file_visualization"];
            if (!visualization.IsMap()) {
                throw std::runtime_error("case.output.file_visualization must be a mapping");
            }
            config.output.file_visualization.enabled = optional<bool>(
                visualization, "enabled", false, "case.output.file_visualization");
            config.output.file_visualization.format = optional<std::string>(
                visualization, "format", "vtk", "case.output.file_visualization");
            config.output.file_visualization.interval = optional<int>(
                visualization, "interval", 0, "case.output.file_visualization");
            config.output.file_visualization.high_order = optional<bool>(
                visualization, "high_order", false, "case.output.file_visualization");
            config.output.file_visualization.levels_of_detail = optional<int>(
                visualization, "levels_of_detail", 1, "case.output.file_visualization");
            if (config.output.file_visualization.format != "vtk" ||
                config.output.file_visualization.interval < 0 ||
                config.output.file_visualization.levels_of_detail < 1) {
                throw std::runtime_error(
                    "case.output.file_visualization requires format=vtk, non-negative interval, "
                    "and positive levels_of_detail");
            }
        }
    }
    if (root["time"]) {
        const auto time = root["time"];
        if (!time.IsMap()) { throw std::runtime_error("case.time must be a mapping"); }
        const std::set<std::string> time_keys={"initial","final","dt","max_steps","output_interval","checkpoint_interval","checkpoint_directory","restart_from","pseudo_steady"};
        for(const auto& item:time)if(!time_keys.count(item.first.as<std::string>()))
            throw std::runtime_error("Unknown case.time setting: "+item.first.as<std::string>()+"; BDF order is systems[].execution.bdf_order");
        config.time.enabled = true;
        config.time.initial = optional<double>(time, "initial", 0.0, "case.time");
        config.time.final = optional<double>(time, "final", 0.0, "case.time");
        config.time.dt = optional<double>(time, "dt", 0.0, "case.time");
        config.time.max_steps = optional<int>(time, "max_steps", config.time.max_steps, "case.time");
        config.time.output_interval = optional<int>(time, "output_interval", 0, "case.time");
        config.time.checkpoint_interval = optional<int>(time, "checkpoint_interval", 0, "case.time");
        config.time.checkpoint_directory = optional<std::string>(
            time, "checkpoint_directory", config.time.checkpoint_directory, "case.time");
        config.time.restart_from = optional<std::string>(time, "restart_from", "", "case.time");
        if(const auto ps=time["pseudo_steady"]) {
            const std::string path="case.time.pseudo_steady";
            if(!ps.IsMap())throw std::runtime_error(path+" must be a mapping");
            const std::set<std::string> keys={"residual_tolerance","update_tolerance","balance_tolerance","min_dt","max_dt","growth","shrink","max_retries"};
            for(const auto& x:ps)if(!keys.count(x.first.as<std::string>()))throw std::runtime_error("Unknown pseudo_steady setting: "+x.first.as<std::string>());
            auto& p=config.time.pseudo;p.enabled=true;
            p.residual_tolerance=optional<double>(ps,"residual_tolerance",p.residual_tolerance,path);
            p.update_tolerance=optional<double>(ps,"update_tolerance",p.update_tolerance,path);
            p.balance_tolerance=optional<double>(ps,"balance_tolerance",p.balance_tolerance,path);
            p.min_dt=optional<double>(ps,"min_dt",p.min_dt,path);p.max_dt=optional<double>(ps,"max_dt",config.time.dt,path);
            p.growth=optional<double>(ps,"growth",p.growth,path);p.shrink=optional<double>(ps,"shrink",p.shrink,path);
            p.max_retries=optional<int>(ps,"max_retries",p.max_retries,path);
            for(double value:{p.residual_tolerance,p.update_tolerance,p.balance_tolerance,p.min_dt,p.max_dt,p.growth,p.shrink})
                if(!std::isfinite(value)||value<=0.)throw std::runtime_error(path+" requires finite positive controls");
            if(p.min_dt>config.time.dt||config.time.dt>p.max_dt||p.growth<1.||p.shrink>=1.||p.max_retries<0)
                throw std::runtime_error(path+" invalid step bounds/growth/shrink/retries");
        }
    }
    const bool has_eigenproblem = std::any_of(config.systems.begin(), config.systems.end(),
        [](const SystemConfig& system) {
            return system.composition && system.composition->eigenproblem && !system.composition->initial_state;
        });
    config.solve.automatic_mode=config.solve.mode=="auto";
    if(eigenvalue)for(const auto& x:eigenvalue)config.solve.explicit_eigen_options.push_back(x.first.as<std::string>());
    if (config.solve.mode == "auto") {
        config.solve.mode = has_eigenproblem ? "eigenvalue"
            : config.time.enabled ? "transient" : "steady";
    }
    config.time.enabled = config.solve.mode == "transient";
    if(config.time.pseudo.enabled && !config.time.enabled)throw std::runtime_error("pseudo_steady requires solve.mode=transient");
    if (config.solve.initial_state == "steady") {
        if (config.solve.mode != "transient") {
            throw std::runtime_error("case.solve.initial_state=steady requires solve.mode=transient");
        }
        if (config.time.pseudo.enabled) {
            throw std::runtime_error("case.solve.initial_state=steady cannot be combined with time.pseudo_steady");
        }
    }
    if (config.time.enabled) {
        if (!std::isfinite(config.time.initial)||!std::isfinite(config.time.final)||!std::isfinite(config.time.dt)||config.time.dt <= 0.0 || config.time.final <= config.time.initial ||
            config.time.max_steps <= 0 || config.time.output_interval < 0 ||
            config.time.checkpoint_interval < 0) {
            throw std::runtime_error(
                "case.solve.mode=transient requires valid case.time interval, dt, and step controls");
        }
        const double capacity = static_cast<double>(config.time.max_steps) * config.time.dt;
        const double span = config.time.final - config.time.initial;
        const double scale = std::max({1.0, std::abs(config.time.initial),
                                       std::abs(config.time.final), std::abs(capacity)});
        const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
        if (!config.time.pseudo.enabled && capacity + tolerance < span) {
            throw std::runtime_error(
                "case.time.max_steps * dt cannot reach final time from initial time");
        }
    }
    const auto& eigen_options = config.solve.eigenvalue;
    if (eigen_options.method != "power" || eigen_options.max_iterations <= 0 ||
        eigen_options.eigenvalue_tolerance <= 0.0 ||
        eigen_options.residual_tolerance <= 0.0 ||
        !std::isfinite(eigen_options.initial_eigenvalue) ||
        eigen_options.initial_eigenvalue == 0.0 || eigen_options.print_level < 0) {
        throw std::runtime_error("case.solve.eigenvalue has invalid controls");
    }
    if (root["visualization"]) {
        if (!root["visualization"].IsMap()) {
            throw std::runtime_error("case.visualization must be a mapping");
        }
        config.visualization.enabled = optional<bool>(root["visualization"], "enabled", false, "case.visualization");
        config.visualization.host = optional<std::string>(root["visualization"], "host", "localhost", "case.visualization");
        config.visualization.port = optional<int>(root["visualization"], "port", 19916, "case.visualization");
        if (config.visualization.host.empty() || config.visualization.port < 1 || config.visualization.port > 65535) {
            throw std::runtime_error("case.visualization requires a non-empty host and port in [1,65535]");
        }
    }
    return config;
}

} // namespace Nexus
