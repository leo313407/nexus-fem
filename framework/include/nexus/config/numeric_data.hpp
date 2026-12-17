#pragma once

#include <string>
#include <vector>

namespace Nexus {

/** Read finite scalar values from a whitespace/comma separated text file.
 *  Lines may contain '#' or '//' comments.  The framework only defines the
 *  numeric transport; interpretation and shape validation belong to modules.
 */
std::vector<double> loadNumericDataFile(const std::string& path);

} // namespace Nexus
