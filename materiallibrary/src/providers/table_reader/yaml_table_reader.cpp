#include "nexus/materiallibrary/providers/table_reader/yaml_table_reader.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Nexus::MaterialLibrary {
TableGrid2D loadYamlTable(const std::string& path, const std::string& pressure_key,
                          const std::string& temperature_key, const std::string& values_key)
{
    const YAML::Node root = YAML::LoadFile(path);
    YAML::Node p = root[pressure_key], t = root[temperature_key], v = root[values_key];
    if ((!p || !t) && root["axes"] && root["axes"].IsSequence() && root["axes"].size() == 2) { p = root["axes"][0]; t = root["axes"][1]; }
    if (!p || !t || !v || !p.IsSequence() || !t.IsSequence() || !v.IsSequence()) throw std::runtime_error("YAML material table requires pressure, temperature, and values sequences: " + path);
    TableGrid2D grid; grid.source = path;
    for (const auto& x : p) grid.pressure.push_back(x.as<double>());
    for (const auto& y : t) grid.temperature.push_back(y.as<double>());
    if (grid.pressure.size() < 2 || grid.temperature.size() < 2) throw std::runtime_error("YAML material table needs at least two points per axis");
    if (!std::is_sorted(grid.pressure.begin(), grid.pressure.end()) || !std::is_sorted(grid.temperature.begin(), grid.temperature.end())) throw std::runtime_error("YAML material table axes must be increasing");
    if (v.size() != grid.temperature.size()) throw std::runtime_error("YAML material table value row count does not match temperature axis");
    for (std::size_t ti = 0; ti < v.size(); ++ti) {
        if (!v[ti].IsSequence() || v[ti].size() != grid.pressure.size()) throw std::runtime_error("YAML material table value column count does not match pressure axis");
        for (std::size_t pi = 0; pi < v[ti].size(); ++pi) grid.values.push_back(v[ti][pi].as<double>());
    }
    // Convert the conventional matrix layout values[temperature][pressure]
    // to the device-friendly pressure-major/temperature-minor layout.
    std::vector<double> reordered(grid.pressure.size() * grid.temperature.size());
    for (std::size_t ti = 0; ti < grid.temperature.size(); ++ti) for (std::size_t pi = 0; pi < grid.pressure.size(); ++pi)
        reordered[pi * grid.temperature.size() + ti] = grid.values[ti * grid.pressure.size() + pi];
    grid.values = std::move(reordered); return grid;
}
}
