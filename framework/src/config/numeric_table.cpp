#include "nexus/config/numeric_table.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <filesystem>

namespace Nexus {
namespace {

std::string trim(const std::string& value)
{
    const auto first = std::find_if_not(value.begin(), value.end(), [](unsigned char c) {
        return std::isspace(c) != 0;
    });
    const auto last = std::find_if_not(value.rbegin(), value.rend(), [](unsigned char c) {
        return std::isspace(c) != 0;
    }).base();
    return first < last ? std::string(first, last) : std::string{};
}

std::string stripUtf8Bom(std::string value)
{
    if (value.size() >= 3 && static_cast<unsigned char>(value[0]) == 0xef &&
        static_cast<unsigned char>(value[1]) == 0xbb &&
        static_cast<unsigned char>(value[2]) == 0xbf) {
        value.erase(0, 3);
    }
    return value;
}

bool commentLine(const std::string& line)
{
    const auto value = trim(line);
    return value.empty() || value[0] == '#' ||
        (value.size() >= 2 && value[0] == '/' && value[1] == '/');
}

std::vector<std::string> splitCsv(const std::string& line)
{
    std::vector<std::string> result;
    std::string current;
    bool quoted = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (c == '"') {
            if (quoted && i + 1 < line.size() && line[i + 1] == '"') {
                current.push_back('"');
                ++i;
            } else {
                quoted = !quoted;
            }
        } else if (c == ',' && !quoted) {
            result.push_back(trim(current));
            current.clear();
        } else {
            current.push_back(c);
        }
    }
    if (quoted) { throw std::runtime_error("unterminated quoted table cell"); }
    result.push_back(trim(current));
    return result;
}

std::vector<std::string> splitWhitespace(const std::string& line)
{
    std::istringstream stream(line);
    std::vector<std::string> result;
    std::string value;
    while (stream >> value) { result.push_back(value); }
    return result;
}

std::size_t columnIndex(const NumericTable& table, const std::string& name)
{
    const auto found = std::find(table.headers.begin(), table.headers.end(), name);
    if (found == table.headers.end()) {
        throw std::runtime_error("Numeric table is missing column: " + name);
    }
    return static_cast<std::size_t>(std::distance(table.headers.begin(), found));
}

} // namespace

std::size_t NumericTable::rows() const
{
    return columns.empty() ? 0 : columns.front().size();
}

bool NumericTable::hasColumn(const std::string& name) const
{
    return std::find(headers.begin(), headers.end(), name) != headers.end();
}

const std::vector<std::string>& NumericTable::textColumn(const std::string& name) const
{
    return columns.at(columnIndex(*this, name));
}

std::vector<double> NumericTable::numericColumn(const std::string& name) const
{
    const auto& source = textColumn(name);
    std::vector<double> result;
    result.reserve(source.size());
    for (std::size_t row = 0; row < source.size(); ++row) {
        std::size_t consumed = 0;
        double value = 0.0;
        try { value = std::stod(source[row], &consumed); }
        catch (const std::exception&) {
            throw std::runtime_error("Numeric table column " + name +
                                     " contains a non-numeric value at row " +
                                     std::to_string(row + 2));
        }
        if (consumed != source[row].size() || !std::isfinite(value)) {
            throw std::runtime_error("Numeric table column " + name +
                                     " contains an invalid value at row " +
                                     std::to_string(row + 2));
        }
        result.push_back(value);
    }
    return result;
}

NumericTable loadNumericTableFile(const std::string& path)
{
    const auto extension = std::filesystem::path(path).extension().string();
    if (extension == ".yaml" || extension == ".yml") {
        const YAML::Node root = YAML::LoadFile(path);
        NumericTable table;
        YAML::Node headers = root["headers"];
        YAML::Node rows = root["rows"];
        if (!headers || !rows) {
            if (root.IsSequence() && root.size() > 0 && root[0].IsMap()) {
                for (const auto& item : root[0]) table.headers.push_back(item.first.as<std::string>());
                rows = root;
            } else {
                throw std::runtime_error("YAML numeric table requires headers and rows: " + path);
            }
        } else {
            if (!headers.IsSequence()) throw std::runtime_error("YAML numeric table headers must be a sequence: " + path);
            for (const auto& header : headers) table.headers.push_back(header.as<std::string>());
        }
        if (table.headers.empty() || !rows.IsSequence())
            throw std::runtime_error("Invalid YAML numeric table structure: " + path);
        table.columns.resize(table.headers.size());
        for (std::size_t row = 0; row < rows.size(); ++row) {
            std::vector<std::string> values;
            if (rows[row].IsSequence()) {
                for (const auto& value : rows[row]) values.push_back(value.as<std::string>());
            } else if (rows[row].IsMap()) {
                for (const auto& header : table.headers) {
                    if (!rows[row][header]) throw std::runtime_error("YAML numeric table row is missing column: " + header);
                    values.push_back(rows[row][header].as<std::string>());
                }
            } else throw std::runtime_error("YAML numeric table rows must be sequences or mappings: " + path);
            if (values.size() != table.headers.size())
                throw std::runtime_error("YAML numeric table row has wrong column count: " + path);
            for (std::size_t column = 0; column < values.size(); ++column) table.columns[column].push_back(values[column]);
        }
        if (table.rows() == 0) throw std::runtime_error("YAML numeric table has no data rows: " + path);
        return table;
    }
    std::ifstream input(path);
    if (!input) { throw std::runtime_error("Cannot open numeric table file: " + path); }

    std::vector<std::string> lines;
    std::string line;
    while (std::getline(input, line)) {
        if (!commentLine(line)) { lines.push_back(line); }
    }
    if (lines.empty()) { throw std::runtime_error("Numeric table file is empty: " + path); }

    const std::string header_line = stripUtf8Bom(lines.front());
    const bool csv = header_line.find(',') != std::string::npos;
    const auto split = [csv](const std::string& value) {
        return csv ? splitCsv(value) : splitWhitespace(value);
    };
    NumericTable table;
    table.headers = split(header_line);
    if (table.headers.empty()) { throw std::runtime_error("Numeric table has no columns: " + path); }
    for (auto& header : table.headers) { header = trim(header); }
    while (table.headers.size() > 1 && table.headers.back().empty()) {
        table.headers.pop_back();
    }
    if (!table.headers.front().empty() && table.headers.front() == "__row__") {
        throw std::runtime_error("Numeric table reserves the column name __row__: " + path);
    }
    if (table.headers.front().empty()) { table.headers.front() = "__row__"; }
    if (std::any_of(table.headers.begin() + 1, table.headers.end(),
                    [](const std::string& header) { return header.empty(); })) {
        throw std::runtime_error("Numeric table contains an empty column name: " + path);
    }
    std::sort(table.headers.begin(), table.headers.end());
    if (std::adjacent_find(table.headers.begin(), table.headers.end()) != table.headers.end()) {
        throw std::runtime_error("Numeric table contains duplicate column names: " + path);
    }
    // Restore the input order after duplicate checking.
    table.headers = split(header_line);
    if (table.headers.front().empty()) { table.headers.front() = "__row__"; }
    while (table.headers.size() > 1 && table.headers.back().empty()) {
        table.headers.pop_back();
    }
    table.columns.resize(table.headers.size());

    for (std::size_t line_number = 1; line_number < lines.size(); ++line_number) {
        auto values = split(lines[line_number]);
        while (values.size() > table.headers.size() && values.back().empty()) {
            values.pop_back();
        }
        if (values.size() != table.headers.size()) {
            throw std::runtime_error("Numeric table row " + std::to_string(line_number + 1) +
                                     " has " + std::to_string(values.size()) +
                                     " columns; expected " + std::to_string(table.headers.size()));
        }
        const bool no_data = std::all_of(values.begin(), values.end(),
            [](const std::string& value) { return value.empty(); });
        const bool row_label_only = values.size() > 1 && !values.front().empty() &&
            std::all_of(values.begin() + 1, values.end(),
                        [](const std::string& value) { return value.empty(); });
        if (no_data || row_label_only) { continue; }
        for (std::size_t column = 0; column < values.size(); ++column) {
            table.columns[column].push_back(values[column]);
        }
    }
    if (table.rows() == 0) { throw std::runtime_error("Numeric table has no data rows: " + path); }
    return table;
}

} // namespace Nexus
