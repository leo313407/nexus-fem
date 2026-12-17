#include "nexus/config/numeric_data.hpp"

#include <cmath>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace Nexus {

std::vector<double> loadNumericDataFile(const std::string& path)
{
    std::ifstream input(path);
    if (!input) { throw std::runtime_error("Cannot open numeric data file: " + path); }
    std::vector<double> values;
    std::string line;
    std::size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        const auto hash = line.find('#');
        const auto slash = line.find("//");
        const auto comment = std::min(hash, slash);
        if (comment != std::string::npos) { line.erase(comment); }
        for (char& character : line) {
            if (character == ',' || character == ';' || character == '\t') {
                character = ' ';
            }
        }
        std::istringstream stream(line);
        double value = 0.0;
        while (stream >> value) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("Numeric data file contains a non-finite value: " +
                                         path + ":" + std::to_string(line_number));
            }
            values.push_back(value);
        }
        if (!stream.eof()) {
            throw std::runtime_error("Invalid numeric token in data file: " + path + ":" +
                                     std::to_string(line_number));
        }
    }
    if (values.empty()) { throw std::runtime_error("Numeric data file is empty: " + path); }
    return values;
}

} // namespace Nexus
