#pragma once
#include "nexus/diagnostics/observation.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
namespace Nexus {
class FieldRegistry;
class RuntimeContext;
class ObservationSet final : public EquationLifecycle {
  public:
    ObservationSet(FieldRegistry &, RuntimeContext &);
    void add(Observation);
    void validateEvents(bool transient) const;
    bool requiresStepData() const override;
    void invalidateObservations() override { samples_.output_valid=false; }
    bool empty() const { return observations_.empty(); }
    bool memberScoped() const override { return true; }
    std::unique_ptr<StateSnapshot> checkpointState() override;
    void setup(const TimeState &) override;
    bool begin(const TimeState &) override;
    void before(const TimeState &) override;
    void after(const TimeState &, const TransientStepData &) override;
    void resetTrial(const TimeState &) override;
    void reject(const TimeState &) override;
    void save(const std::filesystem::path &) const override;
    void load(const std::filesystem::path &, const TimeState &) override;
    void setTime(double);
    void accepted(double);
    std::map<std::string, double> results(bool output = true);

  private:
    struct Samples {
        std::map<std::string, double> values, previous;
        std::map<std::string, int> counts;
        std::map<std::string, std::string> owners;
        int step = 0;
        bool output_valid = false;
        double time = 0.;
    } samples_, begin_;
    void evaluate(ObservationEvent, double, const TransientStepData * = nullptr);
    FieldRegistry &fields_;
    RuntimeContext &runtime_;
    std::vector<Observation> observations_;
};
} // namespace Nexus
