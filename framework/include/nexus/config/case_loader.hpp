#pragma once

#include "nexus/config/case_config.hpp"

#include <string>

namespace Nexus {

class CaseLoader {
public:
    CaseConfig load(const std::string& path) const;

};

} // namespace Nexus
