#include "nexus/material/accepted_material_set.hpp"
#include "nexus/Components.hpp"
#include "nexus/config/case_loader.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/field/field_resources.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <iostream>
using namespace Nexus;
namespace {
class TestConductivity : public ScalarMaterial {
  public:
    static Parameters validParams() {
        Parameters p;
        return p.input("temperature", "temperature", "K")
            .property("k", "thermal_conductivity", "W/(m K)", true);
    }
    explicit TestConductivity(const Parameters &p) : temperature_(p.input("temperature")) {}
    MFEM_HOST_DEVICE double value(Point p) const {
        return .01 * p[temperature_];
    }
    MFEM_HOST_DEVICE double direction(Point, Point dp) const {
        return .01 * dp[temperature_];
    }

  private:
    ScalarInput temperature_;
};
void check(bool ok, const char *text) {
    if (!ok)
        throw std::runtime_error(text);
}
void value(const MaterialPropertyCoefficient &property, double expected) {
    const auto &q = property.data();
    check(q.Size() > 0, "empty qualification partition");
    if (std::abs(q.Min() - expected) >= 1e-12 || std::abs(q.Max() - expected) >= 1e-12)
        throw std::runtime_error("wrong actual projected material source: expected " +
                                 std::to_string(expected) + " got [" + std::to_string(q.Min()) +
                                 "," + std::to_string(q.Max()) + "]");
}
} // namespace
int main(int argc, char **argv) {
    try {
        if (argc < 3)
            throw std::runtime_error("usage: accepted-material-set CASE cpu|cuda");
        RuntimeContext runtime(argc, argv, argv[2], "round_robin_shared");
        auto config = CaseLoader().load(argv[1]);
        MaterialRuntime material;
        ComponentRegistry registry;
        registry.setMaterialRuntime(&material);
        Components(registry).material<TestConductivity>("TestConductivity");
        MeshRegistry meshes;
        for (const auto &m : config.meshes)
            meshes.create(m, runtime.communicator());
        FieldRegistry fields;
        for (const auto &f : config.fields)
            fields.create(f, meshes);
        material.initialize(config, meshes.entries(), runtime.communicator());
        CouplingGraph coupling;
        coupling.bindFields(fields);
        auto &field = fields.get("T");
        AcceptedFieldScope publication(fields);
        CoefficientRegistry coefficients;
        TimeState time;
        FieldResources resource1(config.systems[0], field, fields, runtime, registry, coupling,
                                 coefficients);
        FieldResources resource2(config.systems[0], field, fields, runtime, registry, coupling,
                                 coefficients);
        auto &first = *resource1.materials();
        auto &second = *resource2.materials();
        auto a = first.acquire({"thermal_conductivity", 1}),
             b = second.acquire({"thermal_conductivity", 1});
        resource1.setup(time);
        resource2.setup(time);
        value(*a, 3.);
        value(*b, 3.);
        field.solution() = 900.;
        resource1.prepare(time);
        value(*a, 3.);
        resource1.rollback(time);
        field.solution() = 300.;
        StateTransaction whole;
        whole.add("field", field.checkpointState());
        whole.add("first", resource1.checkpointState());
        whole.add("second", resource2.checkpointState());
        const auto revision = a->dataRevision();
        field.solution() = 400.;
        publication.publish();
        resource1.prepare(time);
        resource2.prepare(time);
        value(*a, 4.);
        value(*b, 4.);
        resource1.commit(time); // Member one has committed before member two fails.
        try {
            throw std::runtime_error("injected second-member commit failure");
        } catch (const std::exception &) {
            whole.restore();
        }
        value(*a, 3.);
        value(*b, 3.);
        check(!first.pending() && !second.pending(),
              "pending flag survived partial commit recovery");
        check(a->dataRevision() > revision,
              "restored coefficient did not invalidate numerical consumers");
        check(std::abs(field.solution().Min() - 300.) < 1e-12, "current field not restored");
        check(std::abs(field.acceptedTrueDofs().Min() - 300.) < 1e-12,
              "accepted field not restored");
        auto rebound = resource1.checkpointState();
        first.states().bindUniform({"temperature", 1}, 500., "rebound-uniform", {"K"});
        resource1.prepare(time);
        value(*a, 5.);
        resource1.commit(time);
        rebound->restore();
        resource1.prepare(time);
        value(*a, 3.);
        resource1.commit(time);
        bool refused = false;
        try {
            first.acquire({"unrequested", 1});
        } catch (const std::exception &e) {
            refused = std::string(e.what()).find("after setup") != std::string::npos;
        }
        check(refused, "late resource acquisition was not rejected");
        if (runtime.isRoot())
            std::cout << "Accepted source, rebinding, partial commit recovery, invalidation and "
                         "subsequent retry passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
