#include "nexus/config/system_settings.hpp"
#include "nexus/app/command_line.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <yaml-cpp/yaml.h>

namespace Nexus {
namespace {

std::pair<std::string, std::string> namedValue(const std::string& value)
{
    const auto separator = value.find('=');
    if (separator == std::string::npos) { return {"", value}; }
    if (separator == 0 || separator + 1 == value.size()) {
        throw std::runtime_error("Expected NAME=VALUE, got: " + value);
    }
    return {value.substr(0, separator), value.substr(separator + 1)};
}

int integer(const std::string& value, const std::string& option)
{
    std::size_t consumed = 0;
    int result = 0;
    try { result = std::stoi(value, &consumed); }
    catch (const std::exception&) { throw std::runtime_error(option + " requires an integer"); }
    if (consumed != value.size()) { throw std::runtime_error(option + " requires an integer"); }
    return result;
}

double real(const std::string& value, const std::string& option)
{
    std::size_t consumed = 0;
    double result = 0.0;
    try { result = std::stod(value, &consumed); }
    catch (const std::exception&) { throw std::runtime_error(option + " requires a number"); }
    if (consumed != value.size()) { throw std::runtime_error(option + " requires a number"); }
    return result;
}

std::vector<int> integerList(const std::string& value, const std::string& option)
{
    std::vector<int> result;
    std::istringstream input(value);
    std::string item;
    while (std::getline(input, item, ',')) {
        if (item.empty()) { throw std::runtime_error(option + " contains an empty device id"); }
        result.push_back(integer(item, option));
    }
    if (result.empty()) { throw std::runtime_error(option + " requires at least one device id"); }
    return result;
}

template <typename Entry, typename GetName>
Entry& select(std::vector<Entry>& entries, const std::string& name,
              const std::string& option, GetName get_name)
{
    if (name.empty()) {
        if (entries.size() != 1) {
            throw std::runtime_error(option + " requires NAME=VALUE for a multi-resource case");
        }
        return entries.front();
    }
    for (auto& entry : entries) {
        if (get_name(entry) == name) { return entry; }
    }
    throw std::runtime_error(option + " references unknown resource: " + name);
}

} // namespace

const char* CommandLine::usage()
{
    return
        "Usage: nexus CASE.yaml [options]\n"
        "  --device cpu|cuda                 Override runtime backend\n"
        "  --device-policy POLICY            exclusive|round_robin_shared|explicit\n"
        "  --device-ids ID[,ID...]           Local-rank device ids for explicit policy\n"
        "  --pa | --no-pa                    Enable or disable partial assembly\n"
        "  --vis | --no-vis                  Enable or disable visualization\n"
        "  --file-vis | --no-file-vis        Enable or disable VTK file visualization\n"
        "  --mesh [NAME=]FILE                Override a mesh file; repeatable\n"
        "  --order [FIELD=]ORDER             Override field order; repeatable\n"
        "  --refine [MESH=]LEVELS            Override mesh refinements; repeatable\n"
        "  --dt VALUE                        Override time step\n"
        "  --final-time VALUE                Override final time\n"
        "  --max-steps N                     Override maximum accepted steps\n"
        "  --execution SYSTEM.KEY=VALUE    Override a platform numerical control\n"
        "  --parameter SYSTEM.KEY=VALUE    Override an equation parameter\n"
        "  --output DIR                      Override output directory\n"
        "  --metrics FILE                    Override metrics path\n"
        "  --inspect                         Build and print case resources\n"
        "  --version                         Print NEXUS version\n"
        "  --help                            Print this help";
}

CommandLine CommandLine::parse(int argc, char* argv[])
{
    CommandLine result;
    auto requireValue = [&](int& index, const std::string& option) -> std::string {
        if (index + 1 >= argc) { throw std::runtime_error(option + " requires a value"); }
        return argv[++index];
    };
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        if (argument == "--help" || argument == "-h") { result.help_ = true; }
        else if (argument == "--version") { result.version_ = true; }
        else if (argument == "--inspect") { result.inspect_ = true; }
        else if (argument == "--pa") { result.partial_assembly_ = true; }
        else if (argument == "--no-pa") { result.partial_assembly_ = false; }
        else if (argument == "--vis") { result.visualization_ = true; }
        else if (argument == "--no-vis") { result.visualization_ = false; }
        else if (argument == "--file-vis") { result.file_visualization_ = true; }
        else if (argument == "--no-file-vis") { result.file_visualization_ = false; }
        else if (argument == "--device") { result.device_ = requireValue(i, argument); }
        else if (argument == "--device-policy") { result.device_policy_ = requireValue(i, argument); }
        else if (argument == "--device-ids") {
            result.device_ids_ = integerList(requireValue(i, argument), argument);
        } else if (argument == "--mesh") {
            result.meshes_.push_back(namedValue(requireValue(i, argument)));
        } else if (argument == "--order") {
            const auto value = namedValue(requireValue(i, argument));
            result.orders_.push_back({value.first, integer(value.second, argument)});
        } else if (argument == "--refine") {
            const auto value = namedValue(requireValue(i, argument));
            result.refinements_.push_back({value.first, integer(value.second, argument)});
        } else if (argument == "--dt") {
            result.dt_ = real(requireValue(i, argument), argument);
        } else if (argument == "--final-time") {
            result.final_time_ = real(requireValue(i, argument), argument);
        } else if (argument == "--max-steps") {
            result.max_steps_ = integer(requireValue(i, argument), argument);
        } else if (argument == "--execution") {
            result.execution_.push_back(namedValue(requireValue(i, argument)));
        } else if (argument == "--parameter") {
            result.parameters_.push_back(namedValue(requireValue(i, argument)));
        } else if (argument == "--output") {
            result.output_ = requireValue(i, argument);
        } else if (argument == "--metrics") {
            result.metrics_ = requireValue(i, argument);
        } else if (!argument.empty() && argument[0] != '-' && result.case_path_.empty()) {
            result.case_path_ = argument;
        } else {
            throw std::runtime_error("Unknown or duplicate argument: " + argument + "\n" + usage());
        }
    }
    if (!result.help_ && !result.version_ && result.case_path_.empty()) {
        throw std::runtime_error(std::string("A case file is required\n") + usage());
    }
    return result;
}

void CommandLine::apply(CaseConfig& config) const
{
    if (device_) { config.device = *device_; }
    if (device_policy_) { config.device_policy = *device_policy_; }
    if (device_ids_) { config.device_ids = *device_ids_; }
    if (partial_assembly_) {
        for (auto& system : config.systems) {
            if (system.type == "navier") system.parameters["partial_assembly"] = *partial_assembly_;
            system.assembly = *partial_assembly_ ? "partial" : "full";
        }
    }
    if (visualization_) { config.visualization.enabled = *visualization_; }
    if (file_visualization_) { config.output.file_visualization.enabled = *file_visualization_; }
    for (const auto& [name, file] : meshes_) {
        auto& mesh = select(config.meshes, name, "--mesh",
                            [](const MeshConfig& value) { return value.name; });
        const auto absolute = std::filesystem::absolute(file).lexically_normal();
        if (!std::filesystem::exists(absolute)) {
            throw std::runtime_error("--mesh file does not exist: " + absolute.string());
        }
        mesh.file = absolute.string();
    }
    for (const auto& [name, order] : orders_) {
        if (order < 1) { throw std::runtime_error("--order must be positive"); }
        auto& field = select(config.fields, name, "--order",
                             [](const FieldConfig& value) { return value.name; });
        field.order = order;
    }
    for (const auto& [name, levels] : refinements_) {
        if (levels < 0) { throw std::runtime_error("--refine must be non-negative"); }
        auto& mesh = select(config.meshes, name, "--refine",
                            [](const MeshConfig& value) { return value.name; });
        mesh.refinement_steps = levels;
    }
    if (dt_) { config.time.dt = *dt_; }
    if (final_time_) { config.time.final = *final_time_; }
    if (max_steps_) { config.time.max_steps = *max_steps_; }
    auto override = [&](const std::vector<NamedString>& changes, bool execution) {
        for (const auto& [selector_key, text] : changes) {
            const auto separator = selector_key.find('.');
            if (separator == std::string::npos || separator == 0 || separator + 1 == selector_key.size())
                throw std::runtime_error("Parameter override requires SYSTEM.KEY=VALUE");
            const auto selector = selector_key.substr(0, separator);
            const auto key = selector_key.substr(separator + 1);
            auto& system = select(config.systems, selector, "parameter override",
                                  [](const SystemConfig& value) { return value.name; });
            ComponentParameterValue value;
            const auto node = YAML::Load(text);
            if (node.IsSequence()) value = node.as<std::vector<double>>();
            else if (!node.IsScalar()) throw std::runtime_error("Parameter override requires a scalar or numeric vector");
            else if (text == "true" || text == "false") value = text == "true";
            else {
                char* end = nullptr;
                const double number = std::strtod(text.c_str(), &end);
                if (end != text.c_str() && *end == '\0') value = number;
                else value = text;
            }
            (execution ? system.execution : system.parameters)[key] = std::move(value);
        }
    };
    override(execution_, true);
    override(parameters_, false);
    for(const auto& system:config.systems)validateExecutionParameters(system);
    if (config.time.enabled &&
        (config.time.dt <= 0.0 || config.time.final <= config.time.initial ||
         config.time.max_steps <= 0)) {
        throw std::runtime_error("Command-line time overrides produce invalid time controls");
    }
    if (config.time.enabled) {
        const double capacity = static_cast<double>(config.time.max_steps) * config.time.dt;
        const double span = config.time.final - config.time.initial;
        const double scale = std::max({1.0, std::abs(config.time.initial),
                                       std::abs(config.time.final), std::abs(capacity)});
        const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
        if (!config.time.pseudo.enabled && capacity + tolerance < span) {
            throw std::runtime_error(
                "Command-line time controls cannot reach final time within max_steps");
        }
        if(config.time.pseudo.enabled &&
           (config.time.dt<config.time.pseudo.min_dt||config.time.dt>config.time.pseudo.max_dt))
            throw std::runtime_error("Command-line dt is outside pseudo_steady step bounds");
    }
    if (output_) { config.output.directory = *output_; }
    if (metrics_) { config.output.metrics = *metrics_; }
}

} // namespace Nexus
