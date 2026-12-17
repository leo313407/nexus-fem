#pragma once
#include "nexus/config/case_config.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>

namespace Nexus {
// One control schema is enforced by file parsing, CLI overrides and C++ declarations.
inline const std::map<std::string, std::size_t>& executionParameterTypes() {
    static const std::map<std::string, std::size_t> types = {
        {"solve_mode",2}, {"tangent",2}, {"newton_relative_tolerance",0},
        {"newton_absolute_tolerance",0}, {"newton_max_iterations",0},
        {"newton_max_backtracks",0}, {"newton_print_level",0}, {"preconditioner_interval",0},
        {"newton_forcing_term",2}, {"newton_forcing_eta_initial",0},
        {"newton_forcing_eta_max",0}, {"newton_forcing_gamma",0},
        {"newton_forcing_alpha",0}, {"preconditioner_reuse_solves",0},
        {"residual_scale",0},
        {"residual_scales",1}, {"field_scale",0}, {"field_scales",1}, {"check_tangent",3}, {"operator_diagnostics",3},
        {"rebuild_preconditioner_each_step",3}, {"bdf_order",0}};
    return types;
}
inline void validateExecutionParameters(const SystemConfig& config) {
    const auto& types=executionParameterTypes();
    for (const auto& item:config.parameters)
        if(types.count(item.first)) throw std::runtime_error("Physical parameter uses reserved execution name: "+item.first);
    for (const auto& item:config.execution) {
        const auto it=types.find(item.first);
        const std::string context="System "+config.name+" execution."+item.first;
        if(it==types.end()||it->second!=item.second.index())
            throw std::runtime_error(context+" is unknown or has the wrong type");
        if (auto value=std::get_if<double>(&item.second)) {
            const bool integral=item.first=="bdf_order"||item.first=="preconditioner_interval"||
                item.first=="newton_max_iterations"||item.first=="newton_max_backtracks"||
                item.first=="newton_print_level"||item.first=="preconditioner_reuse_solves";
            const bool nonnegative=item.first=="newton_absolute_tolerance"||item.first=="newton_max_backtracks"||item.first=="newton_print_level";
            if(!std::isfinite(*value)||(nonnegative?*value<0:*value<=0)||
               (integral&&(*value!=std::floor(*value)||*value>std::numeric_limits<int>::max()))||
               (item.first=="bdf_order"&&*value>3)||(item.first=="newton_print_level"&&*value>1)||
               ((item.first=="newton_forcing_eta_initial"||item.first=="newton_forcing_eta_max")&&*value>=1.0)||
               (item.first=="newton_forcing_gamma"&&*value>1.0)||
               (item.first=="newton_forcing_alpha"&&(*value<=1.0||*value>2.0)))
                throw std::runtime_error(context+" has an invalid range");
        }
        if(auto values=std::get_if<std::vector<double>>(&item.second))
            for(double value:*values) if(!std::isfinite(value)||value<=0)
                throw std::runtime_error(context+" needs positive finite scales");
        if(auto value=std::get_if<std::string>(&item.second)) {
            const bool valid=item.first=="solve_mode" ? (*value=="auto"||*value=="linear"||*value=="nonlinear") :
                item.first=="newton_forcing_term" ? (*value=="constant"||*value=="eisenstat_walker") :
                (*value=="analytic"||*value=="assembled"||*value=="difference");
            if(!valid)throw std::runtime_error(context+" has an unsupported choice: "+*value);
        }
    }
    const auto ft_it = config.execution.find("newton_forcing_term");
    const std::string ft = ft_it != config.execution.end() ? std::get<std::string>(ft_it->second) : "constant";
    const bool has_ew_params =
        config.execution.count("newton_forcing_eta_initial") ||
        config.execution.count("newton_forcing_eta_max") ||
        config.execution.count("newton_forcing_gamma") ||
        config.execution.count("newton_forcing_alpha");
    if (has_ew_params && ft != "eisenstat_walker") {
        throw std::runtime_error("System " + config.name +
                                 " execution.newton_forcing_* parameters require newton_forcing_term=eisenstat_walker");
    }
    const double eta_initial = config.execution.count("newton_forcing_eta_initial")
        ? std::get<double>(config.execution.at("newton_forcing_eta_initial")) : 0.1;
    const double eta_max = config.execution.count("newton_forcing_eta_max")
        ? std::get<double>(config.execution.at("newton_forcing_eta_max")) : 0.9;
    if (eta_initial > eta_max) {
        throw std::runtime_error("System " + config.name +
                                 " execution.newton_forcing_eta_initial cannot exceed newton_forcing_eta_max");
    }
    const int reuse_solves = config.execution.count("preconditioner_reuse_solves")
        ? static_cast<int>(std::get<double>(config.execution.at("preconditioner_reuse_solves"))) : 1;
    const bool rebuild_each_step = config.execution.count("rebuild_preconditioner_each_step")
        ? std::get<bool>(config.execution.at("rebuild_preconditioner_each_step")) : false;
    if (reuse_solves > 1 && rebuild_each_step) {
        throw std::runtime_error("System " + config.name +
                                 " execution.preconditioner_reuse_solves > 1 conflicts with rebuild_preconditioner_each_step=true");
    }
}
// Typed access shared by platform controls and equation-owned parameters.
// YAML parsing and the registered schema are the only conversion/validation boundaries.
inline const ComponentParameterValue* systemParameter(const SystemConfig& config,
                                                      const std::string& key) {
    const auto execution = config.execution.find(key);
    const auto physical = config.parameters.find(key);
    if (execution != config.execution.end() && physical != config.parameters.end())
        throw std::runtime_error("Ambiguous physical/execution parameter: " + key);
    if (execution != config.execution.end()) return &execution->second;
    return physical == config.parameters.end() ? nullptr : &physical->second;
}
template<class T>
inline T systemValue(const SystemConfig& config, const std::string& key, T fallback) {
    const auto* value = systemParameter(config, key);
    if (!value) return fallback;
    if (const auto* typed = std::get_if<T>(value)) return *typed;
    throw std::runtime_error("System " + config.name + " parameter " + key + " has the wrong type");
}
inline std::string systemString(const SystemConfig& c, const std::string& key,
                                std::string fallback = {}) {
    return systemValue(c, key, std::move(fallback));
}
inline double systemReal(const SystemConfig& c, const std::string& key, double fallback) {
    return systemValue(c, key, fallback);
}
inline int systemInteger(const SystemConfig& c, const std::string& key, int fallback) {
    const double value = systemReal(c, key, fallback);
    if (!std::isfinite(value) || value != std::floor(value) ||
        value < std::numeric_limits<int>::min() || value > std::numeric_limits<int>::max())
        throw std::runtime_error("System " + c.name + " parameter " + key + " must be an integer");
    return static_cast<int>(value);
}
inline bool systemBool(const SystemConfig& c, const std::string& key, bool fallback) {
    return systemValue(c, key, fallback);
}
inline std::vector<double> systemVector(const SystemConfig& c, const std::string& key) {
    return systemValue(c, key, std::vector<double>{});
}
} // namespace Nexus
