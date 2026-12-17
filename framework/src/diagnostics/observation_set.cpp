#include "nexus/diagnostics/observation_set.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
namespace Nexus {
ObservationSet::ObservationSet(FieldRegistry &f, RuntimeContext &r) : fields_(f), runtime_(r) {}
void ObservationSet::add(Observation o) {
    if (o.name.empty() || !o.evaluate || o.every < 1)
        throw std::runtime_error("Invalid observation declaration");
    for (const auto &existing : observations_)
        if (existing.name == o.name)
            throw std::runtime_error("Duplicate observation: " + o.name);
    observations_.push_back(std::move(o));
}
bool ObservationSet::requiresStepData() const {
    return std::any_of(observations_.begin(), observations_.end(),
                       [](const auto &o) { return o.requires_step_data; });
}
void ObservationSet::validateEvents(bool transient) const {
    for (const auto &o : observations_) {
        if (o.requires_step_data && o.event != ObservationEvent::AfterStep)
            throw std::runtime_error("Step data observations require after_step");
        if (!transient && (o.initial || o.event == ObservationEvent::Initial ||
                           o.event == ObservationEvent::BeforeStep ||
                           o.event == ObservationEvent::AfterStep || o.every != 1))
            throw std::runtime_error("Observation event/frequency requires a transient equation: " +
                                     o.name);
        if ((o.event == ObservationEvent::Initial || o.event == ObservationEvent::Output) &&
            o.every != 1)
            throw std::runtime_error("Observation every is valid only for step events: " + o.name);
    }
}
std::unique_ptr<StateSnapshot> ObservationSet::checkpointState() {
    const auto samples = samples_, begin = begin_;
    return stateSnapshot([this, samples, begin] {
        samples_ = samples;
        begin_ = begin;
    });
}
void ObservationSet::evaluate(ObservationEvent event, double time, const TransientStepData *step) {
    for (const auto &o : observations_) {
        if (event == ObservationEvent::Initial ? !o.initial && o.event != event : o.event != event)
            continue;
        if (event != ObservationEvent::Initial && event != ObservationEvent::Output &&
            samples_.step % o.every)
            continue;
        bool ok = true;
        std::string error;
        std::map<std::string, double> values;
        auto key = [&](const std::string &suffix) {
            const auto &prefix = o.result_prefix ? *o.result_prefix : o.name;
            return prefix + (suffix.empty() ? "" : "." + suffix);
        };
        try {
            const std::string scope = "observation." + o.name;
            PerformanceScope measured(scope.c_str());
            values = o.evaluate(time, fields_, o.requires_step_data ? step : nullptr);
            for (const auto &difference : o.differences) {
                auto current = values.find(difference.second);
                if (current == values.end())
                    throw std::runtime_error("Observation difference refers to a missing result: " +
                                             difference.second);
                const auto previous = samples_.previous.find(key(difference.second));
                values[difference.first] =
                    previous == samples_.previous.end() ? 0. : current->second - previous->second;
            }
            for (const auto &value : values) {
                if (!std::isfinite(value.second))
                    throw std::runtime_error("Non-finite observation result");
                const auto owner = samples_.owners.find(key(value.first));
                if (owner != samples_.owners.end() && owner->second != o.name)
                    throw std::runtime_error("Observation result name collision: " +
                                             key(value.first));
            }
        } catch (const std::exception &e) {
            ok = false;
            error = e.what();
        }
        if (!runtime_.allTrue(ok))
            throw std::runtime_error("Observation failed collectively: " + o.name + " " + error);
        for (const auto &value : values) {
            const auto name = key(value.first);
            samples_.owners[name] = o.name;
            samples_.values[name] = value.second;
        }
        ++samples_.counts[o.name];
    }
}
void ObservationSet::setup(const TimeState &t) {
    samples_.time = t.time;
    samples_.step = t.step;
    evaluate(ObservationEvent::Initial, t.time);
    samples_.previous = samples_.values;
    begin_ = samples_;
}
bool ObservationSet::begin(const TimeState &t) {
    begin_ = samples_;
    samples_.step = t.step + 1;
    return true;
}
void ObservationSet::before(const TimeState &t) {
    samples_.time = t.time + t.dt;
    samples_.output_valid = false;
    evaluate(ObservationEvent::BeforeStep, samples_.time);
}
void ObservationSet::after(const TimeState &t, const TransientStepData &d) {
    samples_.time = t.time + t.dt;
    samples_.output_valid = false;
    evaluate(ObservationEvent::AfterStep, samples_.time, &d);
}
void ObservationSet::resetTrial(const TimeState &) {
    const int step = samples_.step;
    samples_ = begin_;
    samples_.step = step;
}
void ObservationSet::reject(const TimeState &) { samples_ = begin_; }
void ObservationSet::save(const std::filesystem::path &directory) const {
    std::ofstream out(directory / "observations.state");
    out << "NEXUS_OBSERVATIONS_V1\n"
        << std::setprecision(17) << samples_.time << ' ' << samples_.step << '\n';
    auto write = [&](const auto &values) {
        out << values.size() << '\n';
        for (const auto &v : values)
            out << std::quoted(v.first) << ' ' << v.second << '\n';
    };
    write(samples_.values);
    write(samples_.previous);
    write(samples_.counts);
    if (!out)
        throw std::runtime_error("Cannot save observations");
}
void ObservationSet::load(const std::filesystem::path &directory, const TimeState &time) {
    const auto path = directory / "observations.state";
    if (!std::filesystem::exists(path))
        throw std::runtime_error("Missing observation checkpoint");
    std::ifstream in(path);
    std::string magic;
    in >> magic;
    if (magic != "NEXUS_OBSERVATIONS_V1")
        throw std::runtime_error("Unsupported observation checkpoint");
    Samples loaded;
    in >> loaded.time >> loaded.step;
    auto read = [&](auto &values) {
        std::size_t count;
        in >> count;
        if (!in || count > 1000000)
            throw std::runtime_error("Invalid observation checkpoint count");
        for (std::size_t i = 0; i < count; ++i) {
            std::string key;
            typename std::decay_t<decltype(values)>::mapped_type value;
            in >> std::quoted(key) >> value;
            if (!in || !std::isfinite(double(value)) || !values.emplace(key, value).second)
                throw std::runtime_error("Invalid observation checkpoint entry");
        }
    };
    read(loaded.values);
    read(loaded.previous);
    read(loaded.counts);
    if (!in || !std::isfinite(loaded.time) || loaded.step < 0)
        throw std::runtime_error("Invalid observation checkpoint");
    for (const auto &entry : loaded.counts) {
        if (entry.second < 0 || std::none_of(
                                    observations_.begin(), observations_.end(),
                                    [&](const auto &o) { return o.name == entry.first; }))
            throw std::runtime_error("Observation checkpoint does not match declarations");
    }
    if (std::abs(loaded.time - time.time) > 1e-12 * std::max(1., std::abs(time.time)))
        throw std::runtime_error("Observation checkpoint time mismatch");
    samples_ = loaded;
    begin_ = loaded;
}
void ObservationSet::setTime(double t) {
    samples_.time = t;
    samples_.output_valid = false;
}
void ObservationSet::accepted(double t) {
    samples_.time = t;
    evaluate(ObservationEvent::Accepted, t);
    samples_.previous = samples_.values;
    samples_.output_valid = false;
}
std::map<std::string, double> ObservationSet::results(bool output) {
    if (output && !samples_.output_valid) {
        evaluate(ObservationEvent::Output, samples_.time);
        samples_.output_valid = true;
    }
    auto result = samples_.values;
    for (const auto &n : samples_.counts)
        result["observations." + n.first + ".evaluations"] = n.second;
    return result;
}
} // namespace Nexus
