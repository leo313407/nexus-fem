#pragma once

#include <cstddef>
#include <string>
#include <vector>

namespace Nexus {

/**
 * A small, physics-neutral rectangular table loaded from CSV/TXT.
 *
 * The framework preserves every cell as text.  Consumers may request a
 * numeric column after they have selected its semantic meaning.  This keeps
 * headers, row labels, units, and ordering outside the platform's physics.
 */
struct NumericTable {
    std::vector<std::string> headers;
    std::vector<std::vector<std::string>> columns;

    std::size_t rows() const;
    bool hasColumn(const std::string& name) const;
    const std::vector<std::string>& textColumn(const std::string& name) const;
    std::vector<double> numericColumn(const std::string& name) const;
};

/** Load a headered CSV, comma-separated TXT, or whitespace-separated TXT file. */
NumericTable loadNumericTableFile(const std::string& path);

} // namespace Nexus
