#include "nexus/materiallibrary/providers/table_reader/grid_table_reader.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace Nexus::MaterialLibrary {
namespace {
std::string trim(std::string value) {
    const auto first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    const auto last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}
std::vector<std::string> split(const std::string& line, bool csv) {
    std::vector<std::string> out; std::string cell; bool quoted = false;
    if (!csv) { std::istringstream s(line); while (s >> cell) out.push_back(cell); return out; }
    for (std::size_t i = 0; i < line.size(); ++i) {
        if (line[i] == '"') { quoted = !quoted; continue; }
        if (line[i] == ',' && !quoted) { out.push_back(trim(cell)); cell.clear(); } else cell.push_back(line[i]);
    }
    if (quoted) throw std::runtime_error("Grid material table has unterminated quote");
    out.push_back(trim(cell)); return out;
}
double number(const std::string& text, const std::string& context) {
    std::size_t used = 0; double value = 0.0;
    try { value = std::stod(trim(text), &used); } catch (...) { throw std::runtime_error("Grid material table has non-numeric " + context + ": " + text); }
    if (used != trim(text).size() || !std::isfinite(value)) throw std::runtime_error("Grid material table has invalid " + context + ": " + text);
    return value;
}
}
TableGrid2D loadGridTable(const std::string& path, std::size_t pressure_axis_row,
                          std::size_t temperature_axis_column, std::size_t data_row_start,
                          std::size_t data_column_start)
{
    std::ifstream input(path); if (!input) throw std::runtime_error("Cannot open grid material table: " + path);
    std::vector<std::string> lines; std::string line;
    while (std::getline(input, line)) { const auto t = trim(line); if (!t.empty() && t[0] != '#') lines.push_back(line); }
    if (lines.empty()) throw std::runtime_error("Grid material table is empty: " + path);
    const bool csv = lines.front().find(',') != std::string::npos;
    std::vector<std::vector<std::string>> cells; std::size_t columns = 0;
    for (const auto& raw : lines) { auto row = split(raw, csv); columns = std::max(columns, row.size()); cells.push_back(std::move(row)); }
    for (auto& row : cells) row.resize(columns);
    if (pressure_axis_row >= cells.size() || temperature_axis_column >= columns || data_row_start >= cells.size() || data_column_start >= columns)
        throw std::runtime_error("Grid material table axis/data selection is outside the table");
    TableGrid2D grid; grid.source = path;
    for (std::size_t c = data_column_start; c < columns; ++c) grid.pressure.push_back(number(cells[pressure_axis_row][c], "pressure axis value"));
    for (std::size_t r = data_row_start; r < cells.size(); ++r) grid.temperature.push_back(number(cells[r][temperature_axis_column], "temperature axis value"));
    if (grid.pressure.size() < 2 || grid.temperature.size() < 2) throw std::runtime_error("Grid material table needs at least two points per axis");
    if (!std::is_sorted(grid.pressure.begin(), grid.pressure.end()) || !std::is_sorted(grid.temperature.begin(), grid.temperature.end())) throw std::runtime_error("Grid material table axes must be increasing");
    if (std::adjacent_find(grid.pressure.begin(), grid.pressure.end()) != grid.pressure.end() || std::adjacent_find(grid.temperature.begin(), grid.temperature.end()) != grid.temperature.end()) throw std::runtime_error("Grid material table axes contain duplicates");
    std::vector<double> row_major; row_major.reserve(grid.pressure.size() * grid.temperature.size());
    for (std::size_t r = data_row_start; r < cells.size(); ++r) {
        if (cells[r].size() < data_column_start + grid.pressure.size()) throw std::runtime_error("Grid material table row has too few values");
        for (std::size_t c = data_column_start; c < data_column_start + grid.pressure.size(); ++c) row_major.push_back(number(cells[r][c], "grid value"));
    }
    grid.values.resize(grid.pressure.size() * grid.temperature.size());
    for (std::size_t ti = 0; ti < grid.temperature.size(); ++ti) for (std::size_t pi = 0; pi < grid.pressure.size(); ++pi)
        grid.values[pi * grid.temperature.size() + ti] = row_major[ti * grid.pressure.size() + pi];
    return grid;
}
}
