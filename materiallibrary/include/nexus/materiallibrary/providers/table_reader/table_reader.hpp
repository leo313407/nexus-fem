#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace Nexus::MaterialLibrary {

/** A regular two-dimensional table in pressure-major/temperature-minor order. */
struct TableGrid2D {
    std::vector<double> pressure;
    std::vector<double> temperature;
    std::vector<double> values;
    std::string source;

    std::size_t valueIndex(std::size_t pressure_index, std::size_t temperature_index) const;
};

TableGrid2D loadLongTable(const std::string& path, const std::string& pressure_column,
                          const std::string& temperature_column, const std::string& value_column);
TableGrid2D loadGridTable(const std::string& path, std::size_t pressure_axis_row = 0,
                          std::size_t temperature_axis_column = 0, std::size_t data_row_start = 1,
                          std::size_t data_column_start = 1);
TableGrid2D loadYamlTable(const std::string& path, const std::string& pressure_key = "pressure",
                          const std::string& temperature_key = "temperature",
                          const std::string& values_key = "values");

} // namespace Nexus::MaterialLibrary
