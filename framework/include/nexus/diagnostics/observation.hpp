#pragma once
#include <functional>
#include <map>
#include <optional>
#include <string>
namespace Nexus {
class FieldRegistry;
class TransientStepData;
enum class ObservationEvent { Initial, BeforeStep, AfterStep, Accepted, Output };
// A contribution declares a measurement, never its own scheduling loop.
// The evaluator supplies physical values; the platform owns samples and rollback.
struct Observation {
    std::string name;
    std::optional<std::string> result_prefix;
    ObservationEvent event = ObservationEvent::Output;
    bool initial = false;
    int every = 1;
    std::map<std::string, std::string> differences; // output name -> measured key
    std::function<std::map<std::string, double>(double, const FieldRegistry &,
                                                const TransientStepData *)>
        evaluate;
    bool requires_step_data = false;
};
} // namespace Nexus
