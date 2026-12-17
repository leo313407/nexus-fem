#include "nexus/diagnostics/observation_set.hpp"
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <iostream>
using namespace Nexus;
namespace {
void check(bool ok, const char *message) {
    if (!ok)
        throw std::runtime_error(message);
}
} // namespace
int main(int argc, char **argv) {
    RuntimeContext runtime(argc, argv, argc > 1 ? argv[1] : "cpu", "round_robin_shared");
    FieldRegistry fields;
    ObservationSet set(fields, runtime);
    double actual = 1.;
    bool fail = false;
    int evaluated = 0;
    auto measure = [&](double time, const FieldRegistry &, const TransientStepData *) {
        ++evaluated;
        if (fail && runtime.rank() == 0)
            throw std::runtime_error("injected observation failure");
        return std::map<std::string, double>{{"value", actual}, {"time", time}};
    };
    Observation accepted;
    accepted.name = "accepted";
    accepted.initial = true;
    accepted.event = ObservationEvent::Accepted;
    accepted.differences = {{"change", "value"}};
    accepted.evaluate = measure;
    set.add(accepted);
    Observation before = accepted;
    before.name = "before";
    before.initial = false;
    before.event = ObservationEvent::BeforeStep;
    before.every = 2;
    set.add(before);
    Observation output = accepted;
    output.name = "output";
    output.initial = false;
    output.event = ObservationEvent::Output;
    set.add(output);
    check(!set.requiresStepData(), "Scalar observers requested operator decomposition");
    TimeState t;
    t.dt = .1;
    set.setup(t);
    check(evaluated == 1, "wrong initialization count");
    set.begin(t);
    actual = 2.;
    set.before(t);
    check(evaluated == 1, "frequency executed at step one");
    set.accepted(.1);
    auto values = set.results(false);
    check(values.at("accepted.value") == 2. && values.at("accepted.change") == 1.,
          "accepted source or delta wrong");
    auto first = set.results();
    auto again = set.results();
    check(first == again && evaluated == 3, "output re-evaluated on result read");
    t.time = .1;
    t.step = 1;
    set.begin(t);
    auto snapshot = set.checkpointState();
    actual = 4.;
    set.before(t);
    set.accepted(.2);
    values = set.results(false);
    check(values.at("before.value") == 4. && std::abs(values.at("before.time") - .2) < 1e-15,
          "before-step actual source/time wrong");
    // One participant committed, then a later participant failed. Restore whole state.
    snapshot->restore();
    set.reject(t);
    values = set.results(false);
    check(values.at("accepted.value") == 2. && values.at("observations.accepted.evaluations") == 2.,
          "partial commit restore leaked samples");
    set.begin(t);
    actual = 9.;
    fail = true;
    bool refused = false;
    try {
        set.accepted(.2);
    } catch (const std::exception &) {
        refused = true;
    }
    check(refused, "rank-local failure did not fail collectively");
    set.reject(t);
    fail = false;
    set.begin(t);
    actual = 3.;
    set.before(t);
    set.resetTrial(t);
    set.before(t);
    set.accepted(.2);
    values = set.results(false);
    check(values.at("accepted.change") == 1. && values.at("observations.before.evaluations") == 1.,
          "retry retained rejected observation history");
    ObservationSet invalid(fields, runtime);
    accepted.every = 0;
    refused = false;
    try {
        invalid.add(accepted);
    } catch (const std::exception &) {
        refused = true;
    }
    check(refused, "zero frequency accepted");
    MeshRegistry meshes;
    MeshConfig mesh;
    mesh.name = "mesh";
    mesh.nx = mesh.ny = 2;
    mesh.parallel = true;
    meshes.create(mesh, runtime.communicator());
    FieldConfig field;
    field.name = "u";
    field.mesh = "mesh";
    field.family = "H1";
    field.order = 1;
    fields.create(field, meshes);
    auto observations = std::make_shared<ObservationSet>(fields, runtime);
    Observation value;
    value.name = "u";
    value.evaluate = [](double, const FieldRegistry &f, const TransientStepData *) {
        return std::map<std::string, double>{{"", f.get("u").solution().Min()}};
    };
    observations->add(value);
    EquationDefinition definition;
    definition.fields = {"u"};
    definition.lifecycle = observations;
    definition.diagnostics = [observations](const FieldRegistry &) {
        return observations->results();
    };
    Contribution mass;
    mass.name = "mass";
    mass.test_field = mass.trial_field = "u";
    mass.kind = NumericalTerm::Mass;
    definition.contributions.push_back(mass);
    DiscretePlan plan(definition, fields, runtime, runtime.usesDevice() ? "partial" : "full");
    mfem::Vector state;
    plan.gather(state);
    state = 1.;
    plan.publish(state);
    check(plan.diagnostics().at("u") == 1., "first published field not observed");
    state = 7.;
    plan.publish(state);
    check(plan.diagnostics().at("u") == 7., "output cache survived a new field publication");
    check(plan.diagnostics().at("observations.u.evaluations") == 2.,
          "repeated output recomputed unchanged field");
    if (runtime.isRoot())
        std::cout << "Observation sources, events, frequencies, cached output, collective failure "
                     "and partial commit recovery passed\n";
}
