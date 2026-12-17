#pragma once

#include "nexus/state/state_transaction.hpp"
#include <map>
#include <string>

namespace Nexus {

class TransientStepData;
struct TimeState;

class TransientPostprocessor {
public:
    virtual ~TransientPostprocessor() = default;
    virtual std::unique_ptr<StateSnapshot> checkpointState() {return {}; }
    virtual void initialize(const TimeState&) {}
    virtual void beforeStep(const TimeState&) {}
    virtual void afterStep(const TimeState&, const TransientStepData&) = 0;
    virtual void accept(const TimeState&) {}
    virtual void reject(const TimeState&) {}
    virtual std::map<std::string, double> values() const = 0;
};

} // namespace Nexus
