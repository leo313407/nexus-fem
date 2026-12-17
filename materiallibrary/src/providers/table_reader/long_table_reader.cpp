#include "nexus/materiallibrary/providers/table_reader/long_table_reader.hpp"
#include "nexus/config/numeric_table.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <stdexcept>

namespace Nexus::MaterialLibrary {
namespace {
void validateAxis(const std::vector<double>& axis, const char* name)
{
    if (axis.size() < 2) throw std::runtime_error(std::string("Long material table needs at least two ") + name + " values");
    if (!std::is_sorted(axis.begin(), axis.end()) || std::adjacent_find(axis.begin(), axis.end()) != axis.end())
        throw std::runtime_error(std::string("Long material table ") + name + " axis is not strictly increasing");
}
}
std::size_t TableGrid2D::valueIndex(std::size_t p, std::size_t t) const { return p * temperature.size() + t; }
TableGrid2D loadLongTable(const std::string& path, const std::string& pressure_column,
                          const std::string& temperature_column, const std::string& value_column)
{
    const auto table = loadNumericTableFile(path);
    const auto pressure = table.numericColumn(pressure_column);
    const auto temperature = table.numericColumn(temperature_column);
    const auto values = table.numericColumn(value_column);
    if (pressure.size() != temperature.size() || pressure.size() != values.size() || pressure.empty())
        throw std::runtime_error("Long material table columns have inconsistent lengths");
    TableGrid2D grid; grid.source = path;
    grid.pressure = pressure; grid.temperature = temperature;
    std::sort(grid.pressure.begin(), grid.pressure.end()); grid.pressure.erase(std::unique(grid.pressure.begin(), grid.pressure.end()), grid.pressure.end());
    std::sort(grid.temperature.begin(), grid.temperature.end()); grid.temperature.erase(std::unique(grid.temperature.begin(), grid.temperature.end()), grid.temperature.end());
    validateAxis(grid.pressure, "pressure"); validateAxis(grid.temperature, "temperature");
    grid.values.assign(grid.pressure.size() * grid.temperature.size(), std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < pressure.size(); ++i) {
        const auto p = static_cast<std::size_t>(std::lower_bound(grid.pressure.begin(), grid.pressure.end(), pressure[i]) - grid.pressure.begin());
        const auto t = static_cast<std::size_t>(std::lower_bound(grid.temperature.begin(), grid.temperature.end(), temperature[i]) - grid.temperature.begin());
        const auto index = grid.valueIndex(p, t);
        if (std::isfinite(grid.values[index])) throw std::runtime_error("Long material table contains duplicate coordinates");
        grid.values[index] = values[i];
    }
    if (std::any_of(grid.values.begin(), grid.values.end(), [](double v) { return !std::isfinite(v); }))
        throw std::runtime_error("Long material table is not a complete rectangular grid");
    return grid;
}
}
