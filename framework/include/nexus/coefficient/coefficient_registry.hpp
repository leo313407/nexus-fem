#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/coefficient/scalar_coefficient.hpp"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace Nexus {

class ComponentRegistry;
class CouplingGraph;
class Field;

class CoefficientRegistry {
public:
    CoefficientRegistry() = default;
    explicit CoefficientRegistry(const std::vector<CoefficientConfig>& configs);

    bool contains(const std::string& name) const;
    ScalarCoefficient& scalar(const std::string& name,
                              mfem::FiniteElementSpace& space, Field& field,
                              CouplingGraph& coupling, const std::string& system_name,
                              ComponentRegistry& components);
    std::map<std::string,std::string> formulaRevisions(const std::string& system) const;
    void setTime(const std::string& system_name, double time);
    void refresh(const std::string& system_name);
    std::uint64_t revision(const std::string& system_name) const;
    std::unique_ptr<StateSnapshot> checkpointState();

private:
    std::map<std::string, CoefficientConfig> definitions_;
    std::map<std::string, std::unique_ptr<ScalarCoefficient>> instances_;
    std::vector<std::string> update_order_;
    std::map<std::string, double> times_;
    std::map<std::string, std::uint64_t> revisions_;
};

} // namespace Nexus
