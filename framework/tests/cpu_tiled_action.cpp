#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/discretization/volume_quadrature.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void require(bool cond, const char* msg) {
    if (!cond) throw std::runtime_error(msg);
}

void assertClose(const mfem::Vector& a, const mfem::Vector& b, const char* msg,
                 double rtol = 1e-13) {
    mfem::Vector diff(a);
    diff -= b;
    const double scale = std::max(1.0, b.Norml2());
    if (!(diff.Norml2() <= rtol * scale)) {
        throw std::runtime_error(std::string(msg) + ": err=" + std::to_string(diff.Norml2()) +
                                 " ref=" + std::to_string(b.Norml2()));
    }
}

struct AnisoCoupled2D {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters,
                                Nexus::PointOutput y) const {
        const double u = x[0], ux = x[1], uy = x[2], v = x[3];
        const double k = 1.2 + 0.15 * u * u + 0.05 * v;
        y[0] = 0.7 * u * u * u + 0.2 * u * v;
        y[1] = k * ux + 0.1 * uy + 0.3 * u * ux;
        y[2] = 0.05 * ux + (0.9 * k) * uy;
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        const double u = x[0], ux = x[1], uy = x[2], v = x[3];
        const double du = dx[0], dux = dx[1], duy = dx[2], dv = dx[3];
        const double k = 1.2 + 0.15 * u * u + 0.05 * v;
        const double dk = 0.3 * u * du + 0.05 * dv;
        y[0] = (2.1 * u * u + 0.2 * v) * du + 0.2 * u * dv;
        y[1] = (k + 0.3 * u) * dux + 0.1 * duy + (dk + 0.3 * du) * ux;
        y[2] = 0.05 * dux + (0.9 * k) * duy + (0.9 * dk) * uy;
    }
};

struct AnisoCoupled3D {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters,
                                Nexus::PointOutput y) const {
        const double u = x[0], ux = x[1], uy = x[2], uz = x[3];
        const double k = 1.1 + 0.2 * u * u;
        y[0] = 0.5 * u * u;
        y[1] = k * ux + 0.1 * uy;
        y[2] = k * uy - 0.05 * uz;
        y[3] = (1.3 * k) * uz + 0.08 * ux;
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        const double u = x[0], ux = x[1], uy = x[2], uz = x[3];
        const double du = dx[0], dux = dx[1], duy = dx[2], duz = dx[3];
        const double k = 1.1 + 0.2 * u * u;
        const double dk = 0.4 * u * du;
        y[0] = u * du;
        y[1] = k * dux + 0.1 * duy + dk * ux;
        y[2] = k * duy - 0.05 * duz + dk * uy;
        y[3] = (1.3 * k) * duz + 0.08 * dux + (1.3 * dk) * uz;
    }
};

struct QResponse {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters,
                                Nexus::PointOutput y) const {
        y[0] = 0.3 * x[0] + 2.0 * x[1] * x[1] - 0.1 * x[3];
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        y[0] = 0.3 * dx[0] + 4.0 * x[1] * dx[1] - 0.1 * dx[3];
    }
};

struct RtResponse {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters,
                                Nexus::PointOutput y) const {
        y[0] = 0.8 * x[2] + 0.15 * x[0];
        y[1] = 0.9 * x[3] - 0.2 * x[1];
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        y[0] = 0.8 * dx[2] + 0.15 * dx[0];
        y[1] = 0.9 * dx[3] - 0.2 * dx[1];
    }
};

struct MixedH1L2RtResponse {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters,
                                Nexus::PointOutput y) const {
        const double u = x[0], q = x[1], fx = x[2];
        y[0] = 1.5 * u + 0.4 * q + 0.25 * fx;
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        const double du = dx[0], dq = dx[1], dfx = dx[2];
        y[0] = 1.5 * du + 0.4 * dq + 0.25 * dfx;
    }
};

struct ScalarStorageResponse {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters,
                                Nexus::PointOutput y) const {
        y[0] = 0.7 * x[0] * x[0] * x[0] + 0.2 * x[0] * x[3];
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        y[0] = (2.1 * x[0] * x[0] + 0.2 * x[3]) * dx[0] + 0.2 * x[0] * dx[3];
    }
};

struct RevisionWrappedResponse final : public Nexus::LocalResponse {
    RevisionWrappedResponse(std::shared_ptr<const Nexus::LocalResponse> inner,
                            const Nexus::ScalarMaterialResponse* holder)
        : inner_(std::move(inner)), holder_(holder) {}
    std::uint64_t dataRevision() const override { return holder_->revision(); }
    std::shared_ptr<const Nexus::LocalResponse> snapshot() const override {
        return std::make_shared<RevisionWrappedResponse>(inner_, holder_);
    }
    void evaluatePoint(const double* in, int e, int a, double* out) const override {
        inner_->evaluatePoint(in, e, a, out);
    }
    void evaluate(const mfem::Vector& x, const mfem::Vector* dx, int np, int nq,
                  const mfem::Array<int>& attr, int outputs, mfem::Vector& y) const override {
        inner_->evaluate(x, dx, np, nq, attr, outputs, y);
    }
    std::shared_ptr<const Nexus::LocalResponse> inner_;
    const Nexus::ScalarMaterialResponse* holder_;
};

void comparePlanTiledVsRef(const Nexus::EquationDefinition& def, Nexus::FieldRegistry& fields,
                           Nexus::RuntimeContext& runtime, const mfem::Vector& base,
                           const mfem::Vector& dx, const char* tag,
                           double time_scale = 0.0, const mfem::Vector* hist = nullptr) {
    unsetenv("NEXUS_DISABLE_CPU_TILED_ACTION");
    Nexus::DiscretePlan tiled(def, fields, runtime, "partial");
    setenv("NEXUS_DISABLE_CPU_TILED_ACTION", "1", 1);
    Nexus::DiscretePlan ref(def, fields, runtime, "partial");
    unsetenv("NEXUS_DISABLE_CPU_TILED_ACTION");

    tiled.snapshotExternal();
    ref.snapshotExternal();
    if (hist) {
        tiled.setTimeDerivative(time_scale, *hist);
        ref.setTimeDerivative(time_scale, *hist);
    }
    mfem::Vector r1, r2, j1, j2;
    require(tiled.residual(base, Nexus::EvaluationPoint::NewtonBase, r1), "tiled base residual");
    require(ref.residual(base, Nexus::EvaluationPoint::NewtonBase, r2), "ref base residual");
    tiled.analyticAction(dx, j1);
    ref.analyticAction(dx, j2);
    assertClose(j1, j2, tag);
}

void testH1ShapesAndCurves(Nexus::RuntimeContext& runtime) {
    using C = Nexus::EvaluationChannel;
    // 1. 2D quad p=1,2,3 (9x8 = 72 elements -> 1 full tile of 64 + tail of 8), affine & curved.
    for (int order : {1, 2, 3}) {
        for (bool curved : {false, true}) {
            Nexus::MeshRegistry meshes;
            Nexus::MeshConfig mc;
            mc.name = "m2d";
            mc.nx = 9;
            mc.ny = 8;
            meshes.create(mc);
            if (curved) {
                auto& m = meshes.get("m2d");
                m.SetCurvature(2);
                m.Transform([](const mfem::Vector& x, mfem::Vector& y) {
                    y = x;
                    y[0] += 0.07 * std::sin(3.0 * x[1]);
                    y[1] += 0.05 * x[0] * x[1];
                });
            }
            Nexus::FieldRegistry fields;
            fields.create({"u", "m2d", "H1", order}, meshes);
            fields.create({"v", "m2d", "H1", 1}, meshes);

            Nexus::EquationDefinition def;
            def.fields = {"u", "v"};
            Nexus::LocalContribution lc;
            lc.name = "aniso";
            lc.test_field = "u";
            lc.reads = {{"u", C::Value}, {"u", C::Gradient, 0}, {"u", C::Gradient, 1}, {"v", C::Value}};
            lc.tests = {{C::Value}, {C::Gradient, 0}, {C::Gradient, 1}};
            lc.response = Nexus::localResponse(AnisoCoupled2D{});
            def.local_contributions.push_back(lc);

            Nexus::DiscretePlan probe(def, fields, runtime, "partial");
            mfem::Vector base(probe.layout().algebraOffsets().Last()), dx(base.Size());
            base.Randomize(31 + order + (curved ? 10 : 0));
            dx.Randomize(77 + order);
            comparePlanTiledVsRef(def, fields, runtime, base, dx,
                                  curved ? "quad_curved" : "quad_affine");
        }
    }

    // 2. 2D triangle p=1 (compact non-tensor path).
    {
        auto tri_mesh = mfem::Mesh::MakeCartesian2D(6, 6, mfem::Element::TRIANGLE);
        const auto tri_path = std::filesystem::temp_directory_path() / "nexus_tiled_tri.mesh";
        tri_mesh.Save(tri_path.string().c_str());
        Nexus::MeshRegistry meshes;
        Nexus::MeshConfig mc;
        mc.name = "tri";
        mc.file = tri_path.string();
        meshes.create(mc);
        std::filesystem::remove(tri_path);
        Nexus::FieldRegistry fields;
        fields.create({"u", "tri", "H1", 1}, meshes);
        fields.create({"v", "tri", "H1", 1}, meshes);

        Nexus::EquationDefinition def;
        def.fields = {"u", "v"};
        Nexus::LocalContribution lc;
        lc.name = "tri_local";
        lc.test_field = "u";
        lc.reads = {{"u", C::Value}, {"u", C::Gradient, 0}, {"u", C::Gradient, 1}, {"v", C::Value}};
        lc.tests = {{C::Value}, {C::Gradient, 0}, {C::Gradient, 1}};
        lc.response = Nexus::localResponse(AnisoCoupled2D{});
        def.local_contributions.push_back(lc);

        Nexus::DiscretePlan probe(def, fields, runtime, "partial");
        mfem::Vector base(probe.layout().algebraOffsets().Last()), dx(base.Size());
        base.Randomize(5);
        dx.Randomize(9);
        comparePlanTiledVsRef(def, fields, runtime, base, dx, "tri_p1");
    }

    // 3. 3D hex p=1 (tensor 3D path).
    {
        auto hex_mesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON);
        const auto hex_path = std::filesystem::temp_directory_path() / "nexus_tiled_hex.mesh";
        hex_mesh.Save(hex_path.string().c_str());
        Nexus::MeshRegistry meshes;
        Nexus::MeshConfig mc;
        mc.name = "hex";
        mc.file = hex_path.string();
        meshes.create(mc);
        std::filesystem::remove(hex_path);
        Nexus::FieldRegistry fields;
        fields.create({"u", "hex", "H1", 1}, meshes);

        Nexus::EquationDefinition def;
        def.fields = {"u"};
        Nexus::LocalContribution lc;
        lc.name = "hex_local";
        lc.test_field = "u";
        lc.reads = {{"u", C::Value}, {"u", C::Gradient, 0}, {"u", C::Gradient, 1}, {"u", C::Gradient, 2}};
        lc.tests = {{C::Value}, {C::Gradient, 0}, {C::Gradient, 1}, {C::Gradient, 2}};
        lc.response = Nexus::localResponse(AnisoCoupled3D{});
        def.local_contributions.push_back(lc);

        Nexus::DiscretePlan probe(def, fields, runtime, "partial");
        mfem::Vector base(probe.layout().algebraOffsets().Last()), dx(base.Size());
        base.Randomize(19);
        dx.Randomize(23);
        comparePlanTiledVsRef(def, fields, runtime, base, dx, "hex_3d");
    }
}

void testMixedH1L2RtAndStabilizationAndRegion(Nexus::RuntimeContext& runtime) {
    using C = Nexus::EvaluationChannel;
    // Mixed H1 + L2 + RT with region restriction & StreamlineStabilization.
    Nexus::MeshRegistry meshes;
    meshes.create({"m", "", 8, 9});
    auto& mesh = meshes.get("m");
    for (int e = 0; e < mesh.GetNE(); ++e) {
        mesh.SetAttribute(e, (e % 3 == 0) ? 1 : 2);
    }
    mesh.SetAttributes();
    Nexus::FieldRegistry fields;
    fields.create({"u", "m", "H1", 1}, meshes);
    fields.create({"q", "m", "L2", 1}, meshes);
    fields.create({"f", "m", "RT", 1}, meshes);

    Nexus::EquationDefinition def;
    def.fields = {"u", "q", "f"};

    Nexus::LocalContribution mixed;
    mixed.name = "mixed";
    mixed.test_field = "u";
    mixed.attributes = {1}; // region_restricted
    mixed.reads = {{"u", C::Value}, {"q", C::Value}, {"f", C::Value, 0}, {"f", C::Value, 1}};
    mixed.tests = {{C::Value}};
    mixed.response = Nexus::localResponse(MixedH1L2RtResponse{});
    def.local_contributions.push_back(mixed);

    // Full domain local for u, q, f + SUPG on u.
    Nexus::LocalContribution u_flux;
    u_flux.name = "u_flux";
    u_flux.test_field = "u";
    u_flux.reads = {{"u", C::Value}, {"u", C::Gradient, 0}, {"u", C::Gradient, 1}, {"q", C::Value}};
    u_flux.tests = {{C::Value}, {C::Gradient, 0}, {C::Gradient, 1}};
    u_flux.response = Nexus::localResponse(AnisoCoupled2D{});
    def.local_contributions.push_back(u_flux);

    Nexus::LocalContribution q_term;
    q_term.name = "q_term";
    q_term.test_field = "q";
    q_term.reads = {{"u", C::Value}, {"q", C::Value}, {"f", C::Value, 0}, {"f", C::Value, 1}};
    q_term.tests = {{C::Value}};
    q_term.response = Nexus::localResponse(QResponse{});
    def.local_contributions.push_back(q_term);

    Nexus::LocalContribution f_term;
    f_term.name = "f_term";
    f_term.test_field = "f";
    f_term.reads = {{"u", C::Value}, {"q", C::Value}, {"f", C::Value, 0}, {"f", C::Value, 1}};
    f_term.tests = {{C::Value, 0}, {C::Value, 1}};
    f_term.response = Nexus::localResponse(RtResponse{});
    def.local_contributions.push_back(f_term);

    def.stabilizations.push_back({"u", {0.8, 0.6}, 0.5});

    Nexus::DiscretePlan probe(def, fields, runtime, "partial");
    mfem::Vector base(probe.layout().algebraOffsets().Last()), dx(base.Size());
    base.Randomize(41);
    dx.Randomize(53);
    comparePlanTiledVsRef(def, fields, runtime, base, dx, "mixed_h1_l2_rt_supg_region");
}

void testCacheInvalidationAndRevision(Nexus::RuntimeContext& runtime) {
    using C = Nexus::EvaluationChannel;
    Nexus::MeshRegistry meshes;
    meshes.create({"m", "", 6, 5});
    Nexus::FieldRegistry fields;
    fields.create({"u", "m", "H1", 2}, meshes);
    fields.create({"v", "m", "H1", 1}, meshes);

    auto mat = std::make_shared<Nexus::ScalarMaterialResponse>(
        std::vector<Nexus::QuantityContract>{},
        Nexus::QuantityContract{"k", "thermal_conductivity", "W/(m K)"},
        Nexus::ScalarMaterialResponse::Data{Nexus::localResponse(ScalarStorageResponse{}), "mat1", {}});

    Nexus::EquationDefinition def;
    def.fields = {"u", "v"};
    Nexus::LocalContribution lc;
    lc.name = "rev_time";
    lc.test_field = "u";
    lc.time_derivative = true;
    lc.reads = {{"u", C::Value}, {"u", C::Gradient, 0}, {"u", C::Gradient, 1}, {"v", C::Value}};
    lc.tests = {{C::Value}};
    lc.response = std::make_shared<RevisionWrappedResponse>(mat->data().response, mat.get());
    def.local_contributions.push_back(lc);

    Nexus::LocalContribution flux;
    flux.name = "flux";
    flux.test_field = "u";
    flux.reads = {{"u", C::Value}, {"u", C::Gradient, 0}, {"u", C::Gradient, 1}, {"v", C::Value}};
    flux.tests = {{C::Value}, {C::Gradient, 0}, {C::Gradient, 1}};
    flux.response = Nexus::localResponse(AnisoCoupled2D{});
    def.local_contributions.push_back(flux);

    unsetenv("NEXUS_DISABLE_CPU_TILED_ACTION");
    Nexus::DiscretePlan plan(def, fields, runtime, "partial");
    setenv("NEXUS_DISABLE_CPU_TILED_ACTION", "1", 1);
    Nexus::DiscretePlan ref(def, fields, runtime, "partial");
    unsetenv("NEXUS_DISABLE_CPU_TILED_ACTION");

    plan.snapshotExternal();
    ref.snapshotExternal();
    const int n = plan.layout().algebraOffsets().Last();
    mfem::Vector base1(n), base2(n), trial(n), dx(n), hist(n), r, j1, j2, j_base1;
    base1 = 0.4;
    base2 = 1.1;
    trial = 2.7;
    dx.Randomize(99);
    hist = 0.0;

    // 1. time_derivative with time_scale_=0 vs nonzero
    plan.setTimeDerivative(1.5, hist);
    ref.setTimeDerivative(1.5, hist);
    plan.accept(hist, false);
    ref.accept(hist, false);
    plan.commitLocalStorage();
    plan.beginLocalStorageStep();
    ref.commitLocalStorage();
    ref.beginLocalStorageStep();

    auto tx = plan.checkpointState();

    require(plan.residual(base1, Nexus::EvaluationPoint::NewtonBase, r), "base1");
    require(ref.residual(base1, Nexus::EvaluationPoint::NewtonBase, r), "ref base1");
    plan.analyticAction(dx, j_base1);
    ref.analyticAction(dx, j2);
    assertClose(j_base1, j2, "initial base1 with time_scale=1.5");

    // 2. Trial residual must preserve cached NewtonBase tangent.
    require(plan.residual(trial, Nexus::EvaluationPoint::Trial, r), "trial");
    plan.analyticAction(dx, j1);
    assertClose(j1, j_base1, "Trial must preserve cached tiled tangent");

    // 3. New NewtonBase must invalidate cached tiled tangent.
    require(plan.residual(base2, Nexus::EvaluationPoint::NewtonBase, r), "base2");
    require(ref.residual(base2, Nexus::EvaluationPoint::NewtonBase, r), "ref base2");
    plan.analyticAction(dx, j1);
    ref.analyticAction(dx, j2);
    assertClose(j1, j2, "new NewtonBase must recompute tangent");
    mfem::Vector base_delta(j1);
    base_delta -= j_base1;
    require(base_delta.Norml2() > 1e-3 * std::max(1.0, j_base1.Norml2()),
            "new NewtonBase tangent did not differ from base1");

    // 4. time_scale_ change invalidates cached tangent.
    plan.setTimeDerivative(3.2, hist);
    ref.setTimeDerivative(3.2, hist);
    plan.analyticAction(dx, j1);
    ref.analyticAction(dx, j2);
    assertClose(j1, j2, "time_scale_ change must invalidate cached tiled tangent");

    // 5. Rollback via checkpointState invalidates cached tangent and forces fresh NewtonBase.
    tx->restore();
    bool threw = false;
    try {
        plan.analyticAction(dx, j1);
    } catch (const std::runtime_error&) {
        threw = true;
    }
    require(threw, "rollback must require fresh NewtonBase before JVP");
    plan.snapshotExternal();
    require(plan.residual(base1, Nexus::EvaluationPoint::NewtonBase, r), "post-rollback base1");
    plan.analyticAction(dx, j1);
    assertClose(j1, j_base1, "post-rollback NewtonBase recovers exact base1 JVP");

    // 6. Stale material dataRevision() throws on tiled JVP.
    mat->replace({Nexus::localResponse(ScalarStorageResponse{}), "mat2", {}});
    threw = false;
    try {
        plan.analyticAction(dx, j1);
    } catch (const std::runtime_error&) {
        threw = true;
    }
    require(threw, "stale material dataRevision must be rejected by tiled JVP");
}

} // namespace

int main(int argc, char** argv) {
    Nexus::RuntimeContext runtime(argc, argv, "cpu");
    testH1ShapesAndCurves(runtime);
    testMixedH1L2RtAndStabilizationAndRegion(runtime);
    testCacheInvalidationAndRevision(runtime);
    std::cout << "cpu_tiled_action_passed=1\n";
    return 0;
}
