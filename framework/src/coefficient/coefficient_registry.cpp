#include "nexus/runtime/performance.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"

#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/registry/component_registry.hpp"

#include <stdexcept>
#include <utility>
#include <functional>
#include <set>

namespace Nexus {

CoefficientRegistry::CoefficientRegistry(const std::vector<CoefficientConfig>& configs)
{
    for (const auto& config : configs) {
        if (config.name.empty()) {
            throw std::runtime_error("Named coefficient requires a non-empty name");
        }
        if (!definitions_.emplace(config.name, config).second) {
            throw std::runtime_error("Duplicate coefficient: " + config.name);
        }
    }
    std::map<std::string, int> state;
    std::function<void(const std::string&)> visit = [&](const std::string& name) {
        if (state[name] == 2) { return; }
        if (state[name] == 1) {
            throw std::runtime_error("Coefficient property dependency cycle at: " + name);
        }
        state[name] = 1;
        for (const auto& dependency : definitions_.at(name).depends_on) {
            if (!definitions_.count(dependency)) {
                throw std::runtime_error("Coefficient " + name +
                                         " depends on unknown property: " + dependency);
            }
            visit(dependency);
        }
        state[name] = 2;
        update_order_.push_back(name);
    };
    for (const auto& [name, config] : definitions_) { visit(name); }
}

bool CoefficientRegistry::contains(const std::string& name) const
{
    return definitions_.count(name) != 0;
}

ScalarCoefficient& CoefficientRegistry::scalar(
    const std::string& name, mfem::FiniteElementSpace& space, Field& field,
    CouplingGraph& coupling, const std::string& system_name,
    ComponentRegistry& components)
{
    const auto definition = definitions_.find(name);
    if (definition == definitions_.end()) {
        throw std::runtime_error("Unknown coefficient: " + name);
    }
    const std::string key = system_name + "\x1f" + name;
    const auto existing = instances_.find(key);
    if (existing != instances_.end()) { return *existing->second; }

    const auto& config = definition->second;
    std::unique_ptr<ScalarCoefficient> coefficient;
    if (config.type == "value") {
        coefficient = std::make_unique<ConstantScalarCoefficient>(config.value);
    } else {
        components.requireCoefficient(config.type);
        coefficient = components.buildCoefficient(
            config, space, field, coupling, system_name);
    }
    auto* result = coefficient.get();
    instances_.emplace(key, std::move(coefficient));
    return *result;
}

std::map<std::string,std::string> CoefficientRegistry::formulaRevisions(const std::string& system) const {
    std::map<std::string,std::string> result;
    for(const auto& item:instances_)if(item.first.rfind(system+"\x1f",0)==0)
        for(const auto& v:item.second->formulaRevisions()) {
            const auto added=result.emplace(v);
            if(!added.second&&added.first->second!=v.second)throw std::runtime_error("Conflicting function formula revision: "+v.first);
        }
    return result;
}
void CoefficientRegistry::setTime(const std::string& system_name, double time)
{
    times_[system_name] = time;
    refresh(system_name);
}

void CoefficientRegistry::refresh(const std::string& system_name)
{
    const auto revision_value = ++revisions_[system_name];
    const CoefficientUpdateContext context{times_[system_name], revision_value};
    for (const auto& name : update_order_) {
        const auto found = instances_.find(system_name + "\x1f" + name);
        if (found != instances_.end()) { found->second->update(context); }
    }
}

std::uint64_t CoefficientRegistry::revision(const std::string& system_name) const
{
    const auto found = revisions_.find(system_name);
    return found == revisions_.end() ? 0 : found->second;
}

} // namespace Nexus

namespace Nexus {
std::unique_ptr<StateSnapshot> CoefficientRegistry::checkpointState() {
    PerformanceScope measured("state.coefficients.capture");
    auto tx=std::make_unique<StateTransaction>();const auto times=times_;const auto revisions=revisions_;std::map<std::string,const ScalarCoefficient*> identities;
    for(const auto& item:instances_){identities.emplace(item.first,item.second.get());tx->add(item.first,item.second->checkpointState());}
    tx->add("registry",stateSnapshot([this,times,revisions,identities]{
        if(identities.size()!=instances_.size())throw std::runtime_error("Coefficient instances changed during transaction");
        for(const auto& i:identities){auto found=instances_.find(i.first);if(found==instances_.end()||found->second.get()!=i.second)throw std::runtime_error("Coefficient owner changed during transaction");}
        times_=times;revisions_=revisions;
    }));return tx;
}
}
