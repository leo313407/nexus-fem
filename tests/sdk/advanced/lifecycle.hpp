#pragma once
#include "nexus/equation/equation_definition.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/material/material.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <fstream>
namespace Nexus::ExternalExample {
struct Fault {
    std::string phase;
    int member = 1, rank = 0, step = 0;
    bool fired = false;
};
class LinearProperty final : public PropertyProvider {
  public:
    using PropertyProvider::evaluate;
    std::shared_ptr<PropertyProvider> clone() const override {
        return std::make_shared<LinearProperty>(*this);
    }
    std::string name() const override {
        return "external.lifecycle.linear";
    }
    std::vector<StateDependency> dependencies() const override {
        return {{{"marker", 1}, {"1"}}};
    }
    bool supports(PropertyExecution e) const override {
        return e == PropertyExecution::DeviceNative;
    }
    struct Law {
        MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const{y[0]=(x[0]>=0&&x[0]<=10000)?1+x[0]:NAN;}
        MFEM_HOST_DEVICE void direction(PointInput,PointInput dx,PointParameters,PointOutput y)const{y[0]=dx[0];}
    };
    std::shared_ptr<ScalarMaterialResponse> scalarResponse(const PropertyBinding& b)const override {
        return std::make_shared<ScalarMaterialResponse>(std::vector<QuantityContract>{{"marker","marker","1","Physical marker"}},QuantityContract{b.key.name,b.key.name,b.unit.text,"Marker response"},ScalarMaterialResponse::Data{localResponse(Law{}),dataHash()});
    }
    double evaluate(double x, const PropertyBinding &) const override {
        return 1 + x;
    }
};
// Physical state and constitutive data are owned by this source module. Only
// point values, a weak declaration and restore points cross the public seam.
class MemberModel final : public EquationLifecycle {
  public:
    MemberModel(std::string name, Field &field, RuntimeContext &runtime, int index,
                std::shared_ptr<Fault> fault)
        : name(std::move(name)), field(field), runtime(runtime), index(index),
          fault(std::move(fault)), catalog(&providers.descriptors), states(&providers.descriptors) {
        marker = std::make_unique<mfem::GridFunction>(&field.space());
        *marker = index + 1;
        providers.descriptors.add(PropertyDescriptor{{"reaction", 1}, {"1"}, 0, {"solid"}, true});
        providers.descriptors.add(StateDescriptor{{"marker", 1}, {"1"}});
        providers.add(std::make_shared<LinearProperty>());
        MaterialDefinition material;
        material.name = material.id = "sample";
        material.model = "external";
        PropertyBinding binding;
        binding.key = {"reaction", 1};
        binding.unit = {"1"};
        binding.provider = {"external", "external.lifecycle.linear", "1"};
        binding.preferred_execution = PropertyExecution::DeviceNative;
        material.properties.emplace(binding.key, binding);
        catalog.add(material);
        map = std::make_unique<RegionMaterialMap>(
            *field.space().GetMesh(), "member",
            std::vector<std::pair<std::string, std::vector<int>>>{{"sample", {1}}},
            std::set<std::string>{"sample"}, runtime.communicator());
        states.bindField({"marker", 1}, *marker, "marker", {"1"});
        property = cache.acquire(field.space(), catalog, providers, *map, &states, {"reaction", 1},
                                 &runtime);
        property->prepare();
    }
    bool memberScoped() const override {
        return true;
    }
    void fail(const std::string &phase, const TimeState &t) {
        const int step = t.step - ((phase == "accept" || phase == "commit") ? 1 : 0);
        if (fault && !fault->fired && fault->phase == phase && fault->member == index &&
            fault->rank == runtime.rank() && fault->step == step) {
            fault->fired = true;
            throw std::runtime_error("external member injected " + phase);
        }
    }
    std::unique_ptr<StateSnapshot> checkpointState() override {
        auto tx = std::make_unique<StateTransaction>();
        tx->add("states", states.checkpointState());
        tx->add("qdata", property->checkpointState());
        const mfem::Vector marker_value(*marker);
        const double value = physical, accepted = accepted_physical, old = begin_physical;
        const int commits = commits_;
        const bool old_pending = pending;
        tx->add("physical",
                stateSnapshot([this, marker_value, value, accepted, old, commits, old_pending] {
                    *marker = marker_value;
                    physical = value;
                    accepted_physical = accepted;
                    begin_physical = old;
                    commits_ = commits;
                    pending = old_pending;
                    if (fault && !fault->fired && fault->phase == "restore" &&
                        fault->member == index && fault->rank == runtime.rank()) {
                        fault->fired = true;
                        throw std::runtime_error("external restore injected");
                    }
                }));
        return tx;
    }
    bool begin(const TimeState &t) override {
        begin_physical = physical;
        physical += 10;
        fail("begin", t);
        return true;
    }
    bool prepare(const TimeState &t) override {
        states.beginPending();
        property->beginPending();
        pending = true;
        property->prepare();
        fail("prepare", t);
        return true;
    }
    void before(const TimeState &t) override {
        physical += 1;
        fail("before", t);
    }
    void after(const TimeState &t, const TransientStepData &data) override {
        if (data.solution().Size() != field.space().GetTrueVSize() ||
            data.oldSolution().Size() != data.solution().Size())
            throw std::runtime_error("Incorrect member vector size");
        mfem::Vector accepted(field.acceptedTrueDofs());
        accepted -= data.oldSolution();
        if (accepted.Normlinf() > 1e-12)
            throw std::runtime_error("Member old state differs from true Accepted source");
        auto *mass = data.residualOperator("reaction");
        const auto *source = data.load("source");
        if (!mass || mass->Width() != data.solution().Size() || !source ||
            source->Size() != data.solution().Size())
            throw std::runtime_error("Incorrect member contribution view");
        mfem::Vector values;
        field.solution().GetTrueDofs(values);
        values -= data.solution();
        if (values.Normlinf() > 1e-12)
            throw std::runtime_error("Member solution came from another field");
        const auto *essential = data.essentialDofs().HostRead();
        for (int j = 0; j < data.essentialDofs().Size(); ++j)
            if (essential[j] < 0 || essential[j] >= data.solution().Size())
                throw std::runtime_error("Incorrect member constraint view");
        mfem::Array<int> expected;
        if (expected_essential) {
            mfem::Array<int> marker(field.space().GetMesh()->bdr_attributes.Max());
            marker = 0;
            marker[0] = 1;
            field.space().GetEssentialTrueDofs(marker, expected);
        }
        if (expected.Size() != data.essentialDofs().Size())
            throw std::runtime_error("Member essential constraint was dropped");
        const auto *expected_data = expected.HostRead();
        for (int j = 0; j < expected.Size(); ++j)
            if (expected_data[j] != essential[j])
                throw std::runtime_error("Member essential map mismatch");
        mfem::Vector action;
        mass->Mult(data.solution(), action);
        action -= data.residualAction("reaction");
        if (action.Normlinf() > 1e-12)
            throw std::runtime_error("Member operator numeric action mismatch");
        if (index == 1 && data.essentialDofs().Size())
            throw std::runtime_error("Another member's essential constraints leaked");
        views_++;
        fail("after", t);
    }
    void accept(const TimeState &t) override {
        accepted_physical = physical;
        fail("accept", t);
    }
    void commit(const TimeState &t) override {
        *marker += 1;
        states.publish({"marker", 1});
        property->prepare();
        property->commitPending();
        states.commitPending();
        pending = false;
        ++commits_;
        fail("commit", t);
    }
    void resetTrial(const TimeState &) override {
        physical = begin_physical + 10;
    }
    void reject(const TimeState &) override {
        property->rollbackPending();
        states.rollbackPending();
        pending = false;
        physical = begin_physical;
    }
    void rollback(const TimeState &t) override {
        reject(t);
    }
    void save(const std::filesystem::path &dir) const override {
        std::ofstream f(dir / "physical.txt");
        f.precision(17);
        f << physical << ' ' << accepted_physical << ' ' << marker->Min() << ' ' << commits_
          << '\n';
        if (!f)
            throw std::runtime_error("External state save failed");
    }
    void load(const std::filesystem::path &dir, const TimeState &) override {
        std::ifstream f(dir / "physical.txt");
        double m;
        f >> physical >> accepted_physical >> m >> commits_;
        if (!f)
            throw std::runtime_error("External state load failed");
        *marker = m;
        states.publish({"marker", 1});
        property->prepare(true);
    }
    std::map<std::string, std::string> checkpointMetadata() const override {
        return {{"state", "external.member@1"}, {"partition_rank", std::to_string(runtime.rank())}};
    }
    std::map<std::string, double> diagnostics() const {
        return {{"marker", marker->Min()},
                {"qdata", property->data().Min()},
                {"physical", physical},
                {"commits", static_cast<double>(commits_)},
                {"view_callbacks_attempted", static_cast<double>(views_)},
                {"pending", pending ? 1. : 0.}};
    }
    std::string name;
    Field &field;
    RuntimeContext &runtime;
    int index;
    std::shared_ptr<Fault> fault;
    PropertyProviderRegistry providers;
    MaterialCatalog catalog;
    MaterialStateStore states;
    MaterialPropertyCache cache;
    std::unique_ptr<RegionMaterialMap> map;
    std::shared_ptr<MaterialPropertyCoefficient> property;
    std::unique_ptr<mfem::GridFunction> marker;
    bool expected_essential = false;
    double physical = 0, accepted_physical = 0, begin_physical = 0;
    int commits_ = 0, views_ = 0;
    bool pending = false;
};
struct Exchange {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters, PointOutput y) const {
        y[0] = -.1 * x[0];
    }
    MFEM_HOST_DEVICE void direction(PointInput, PointInput dx, PointParameters,
                                    PointOutput y) const {
        y[0] = -.1 * dx[0];
    }
};
inline EquationDefinition declareMember(std::shared_ptr<MemberModel> model, double forcing,
                                        bool essential = false, const std::string &exchange = {}) {
    EquationDefinition d;
    d.fields = {model->field.descriptor().name};
    d.lifecycle = model;
    d.default_time_order = 2;
    Contribution mass;
    mass.name = "mass";
    mass.diagnostic_group = "reaction";
    mass.kind = NumericalTerm::Mass;
    mass.test_field = mass.trial_field = d.fields[0];
    mass.refresh_on_snapshot = true;
    mass.coefficient =
        std::shared_ptr<mfem::Coefficient>(&model->property->coefficient(), [](auto *) {});
    d.contributions.push_back(mass);
    mass.name = "storage";
    mass.diagnostic_group = "storage";
    mass.time_derivative = true;
    mass.coefficient = std::make_shared<mfem::ConstantCoefficient>(1);
    d.contributions.push_back(mass);
    Contribution source;
    source.name = "source";
    source.diagnostic_group = "source";
    source.test_field = d.fields[0];
    source.kind = NumericalTerm::Source;
    source.scale = forcing;
    d.contributions.push_back(source);
    model->expected_essential = essential;
    if (essential) {
        EssentialCondition e;
        e.field = d.fields[0];
        e.attributes = {1};
        e.value = 2;
        d.essential.push_back(e);
    }
    if (!exchange.empty()) {
        LocalContribution term;
        term.name = "exchange";
        term.test_field = d.fields[0];
        term.reads = {{exchange, EvaluationChannel::Value}};
        term.tests = {{EvaluationChannel::Value}};
        term.response = localResponse(Exchange{});
        term.affine = true;
        d.local_contributions.push_back(term);
    }
    d.diagnostics = [model](const FieldRegistry &) { return model->diagnostics(); };
    d.write_diagnostics = [model](const auto &dir) {
        if (model->runtime.isRoot())
            model->save(dir);
    };
    return d;
}
void registerLifecycle(ComponentRegistry &);
} // namespace Nexus::ExternalExample
