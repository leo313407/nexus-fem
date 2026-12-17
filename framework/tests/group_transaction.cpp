#include "../../tests/sdk/advanced/lifecycle.hpp"
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/solver/dependency_schedule.hpp"
#include "nexus/time/time_driver.hpp"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
using namespace Nexus;
using namespace Nexus::ExternalExample;
namespace {
void require(bool value, const std::string &label) {
    if (!value)
        throw std::runtime_error(label);
}
struct CubicStorage {
    double scale=.01;
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const{y[0]=scale*x[0]*x[0]*x[0];}
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters,PointOutput y)const{y[0]=3.*scale*x[0]*x[0]*dx[0];}
};
struct Scenario {
    MeshRegistry meshes;
    FieldRegistry fields;
    std::vector<std::shared_ptr<MemberModel>> models;
    std::vector<std::unique_ptr<LinearSystem>> systems;
    std::vector<LinearSystem *> participants;
    DependencySchedule schedule;
    Scenario(RuntimeContext &runtime, bool grouped, std::shared_ptr<Fault> fault,
             bool constraints = false, bool feedback = false, bool local_storage = false) {
        MeshConfig mesh;
        mesh.name = "mesh";
        mesh.nx = mesh.ny = 2;
        mesh.parallel = runtime.size() > 1;
        meshes.create(mesh, runtime.communicator());
        for (int i = 0; i < 2; ++i) {
            FieldConfig f;
            f.name = i ? "p" : "u";
            f.mesh = "mesh";
            f.family = i ? "L2" : "H1";
            f.order = i ? 0 : 1;
            f.initial_value = i ? 4 : 2;
            fields.create(f, meshes);
        }
        std::vector<SystemConfig> configs(2);
        std::vector<const SystemConfig *> pointers;
        std::vector<EquationDefinition> definitions;
        for (int i = 0; i < 2; ++i) {
            auto &c = configs[i];
            c.name = i ? "a" : "a.b";
            c.type = "external_state_member";
            c.equation.fields = {i ? "p" : "u"};
            c.assembly = runtime.usesDevice() ? "partial" : "full";
            c.solver.type = "gmres";
            c.solver.relative_tolerance = 1e-12;
            c.solver.absolute_tolerance = 1e-13;
            auto model = std::make_shared<MemberModel>(c.name, fields.get(c.equation.fields[0]),
                                                       runtime, i, fault);
            models.push_back(model);
            definitions.push_back(declareMember(model, i ? 20 : 10, constraints && i == 0,
                                                feedback ? (i ? "u" : "p") : ""));
            if(local_storage) {
                auto& d=definitions.back();d.default_time_order=1;
                LocalContribution storage;storage.name="cubic_storage";storage.test_field=c.equation.fields[0];storage.reads={{c.equation.fields[0]}};
                storage.tests={{EvaluationChannel::Value}};storage.time_derivative=true;storage.response=localResponse(CubicStorage{});d.local_contributions.push_back(storage);
                if(i==1){storage.name="cross_storage";storage.reads={{"u"}};storage.response=localResponse(CubicStorage{.005});d.local_contributions.push_back(storage);}
            }
            if(!grouped)for(auto& term:definitions.back().local_contributions)
                for(auto& read:term.reads)if(!term.time_derivative||read.field!=c.equation.fields[0])read.level=StateLevel::Snapshot;
            pointers.push_back(&c);
        }
        std::vector<DependencyDescriptor> dependencies;
        for (int i = 0; i < 2; ++i) {
            auto reads = describeDependencies(definitions[i], configs[i].name);
            for (auto &d : reads) {
                if (d.source_field == "u")
                    d.source_system = configs[0].name;
                else if (d.source_field == "p")
                    d.source_system = configs[1].name;
            }
            dependencies.insert(dependencies.end(), reads.begin(), reads.end());
        }
        if (grouped) {
            SolveConfig::Group group;
            group.name = "coupled";
            group.equations = {configs[0].name, configs[1].name};
            systems.push_back(
                buildEquationGroup(group, pointers, std::move(definitions), fields, runtime, true));
        } else
            for (int i = 0; i < 2; ++i)
                systems.push_back(buildEquationSystem(configs[i], std::move(definitions[i]), fields,
                                                      runtime, true));
        std::vector<ScheduleNode> nodes;
        for (auto &s : systems) {
            participants.push_back(s.get());
            nodes.push_back({s->name(),
                             grouped ? std::vector<std::string>{configs[0].name, configs[1].name}
                                     : std::vector<std::string>{s->name()},
                             false});
        }
        schedule = DependencySchedule::build(nodes, dependencies);
    }
    std::vector<mfem::Vector> values() {
        std::vector<mfem::Vector> out;
        for (auto &f : fields.entries())
            out.push_back(mfem::Vector(f.second->solution()));
        return out;
    }
    void compare(const std::vector<mfem::Vector> &reference, double tolerance = 1e-10) {
        int i = 0;
        for (auto &f : fields.entries()) {
            mfem::Vector d(f.second->solution());
            d -= reference[i++];
            require(d.Normlinf() < tolerance,
                    "Restored/retried solution differs from continuous reference");
        }
    }
};
TimeConfig timeConfig(const std::filesystem::path &dir, double final = .2) {
    TimeConfig t;
    t.initial = 0;
    t.final = final;
    t.dt = .1;
    t.max_steps = 5;
    t.checkpoint_interval = 1;
    t.checkpoint_directory = dir.string();
    return t;
}
void run(RuntimeContext &runtime, const std::filesystem::path &out) {
    CouplingConfig coupling;
    coupling.scheme = "auto";
    coupling.relative_tolerance = 1e-11;
    coupling.max_iterations = 80;
    for (bool grouped : {true, false})
        for (bool constraints : {false, true}) {
            const auto stem =
                std::string(grouped ? "group" : "partition") + (constraints ? "-constraints" : "");
            Scenario reference(runtime, grouped, nullptr, constraints);
            TimeDriver continuous(runtime, timeConfig(out / (stem + "-continuous")), coupling,
                                  reference.participants, {}, stem, {}, &reference.schedule);
            require(continuous.run(), "Continuous reference failed");
            const auto final = reference.values();
            for (const std::string phase :
                 {"begin", "prepare", "before", "after", "accept", "commit"})
                for (int member : {0, 1})
                    for (int step : {0, 1}) {
                        auto fault = std::make_shared<Fault>();
                        fault->phase = phase;
                        fault->member = member;
                        fault->rank = runtime.size() - 1;
                        fault->step = step;
                        Scenario s(runtime, grouped, fault, constraints);
                        const auto tag = stem + "-" + phase + "-" + std::to_string(member) + "-" +
                                         std::to_string(step);
                        TimeDriver driver(runtime, timeConfig(out / tag), coupling, s.participants,
                                          {}, stem, {}, &s.schedule);
                        require(!driver.run(), "Injected phase unexpectedly succeeded: " + tag);
                        require(driver.state().accepted_steps == step &&
                                    std::abs(driver.state().time - .1 * step) < 1e-14,
                                "Time acceptance leaked from rejected step: " + tag);
                        for (int i = 0; i < 2; ++i) {
                            const auto d = s.models[i]->diagnostics();
                            require(d.at("marker") == i + 1 + step && d.at("qdata") == i + 2 + step,
                                    "Physical source/qdata leaked after partial commit: " + tag);
                            require(d.at("commits") == step && d.at("pending") == 0,
                                    "Physical accepted state leaked: " + tag);
                            require(s.models[i]->states.scalar({"marker", 1}).revision ==
                                            static_cast<std::uint64_t>(step) &&
                                        s.models[i]->accepted_physical == 11 * step &&
                                        s.models[i]->physical == 11 * step,
                                    "Material revision or accepted physical state leaked: " + tag);
                            mfem::Vector a;
                            s.fields.get(i ? "p" : "u").solution().GetTrueDofs(a);
                            a -= s.fields.get(i ? "p" : "u").acceptedTrueDofs();
                            require(a.Normlinf() < 1e-12, "Field Accepted differs after rollback");
                        }
                        require(driver.run(), "Retry failed: " + tag);
                        s.compare(final);
                        for (auto &m : s.models)
                            require(m->commits_ == 2, "Retry duplicated/dropped a physical commit");
                    }
            // Checkpoint with identical member-local filenames and encoded identities.
            Scenario seed(runtime, grouped, nullptr, constraints);
            auto seed_config = timeConfig(out / (stem + "-seed"), .1);
            TimeDriver seed_driver(runtime, seed_config, coupling, seed.participants, {}, stem, {},
                                   &seed.schedule);
            require(seed_driver.run(), "Seed failed");
            // A corrupt payload identity on just one rank must reject collectively,
            // before any member is loaded; the unmodified checkpoint still restores.
            std::ifstream latest(std::filesystem::path(seed_config.checkpoint_directory) /
                                 "latest");
            std::string generation;
            std::getline(latest, generation);
            std::ostringstream rank_name;
            rank_name << "rank-" << std::setfill('0') << std::setw(8) << runtime.rank();
            const auto metadata_path = std::filesystem::path(seed_config.checkpoint_directory) /
                                       generation / "systems" / seed.participants.front()->name() /
                                       rank_name.str() / "system-metadata.txt";
            std::ifstream metadata_file(metadata_path);
            std::string original_metadata((std::istreambuf_iterator<char>(metadata_file)), {});
            require(!original_metadata.empty(), "Missing rank-local checkpoint metadata");
            if (runtime.rank() == runtime.size() - 1) {
                auto changed = original_metadata;
                const auto at = changed.find("external.member@1");
                require(at != std::string::npos, "Missing fixture metadata");
                changed.replace(at, 17, "external.member@incompatible");
                std::ofstream(metadata_path) << changed;
            }
            runtime.barrier();
            Scenario damaged(runtime, grouped, nullptr, constraints);
            auto damaged_config = timeConfig(out / (stem + "-damaged"));
            damaged_config.restart_from = seed_config.checkpoint_directory;
            TimeDriver damaged_driver(runtime, damaged_config, coupling, damaged.participants, {},
                                      stem, {}, &damaged.schedule);
            bool metadata_rejected = false;
            try {
                damaged_driver.run();
            } catch (const std::exception &e) {
                metadata_rejected =
                    std::string(e.what()).find("Collective checkpoint validation failed") !=
                    std::string::npos;
            }
            require(metadata_rejected, "Rank-local metadata corruption was accepted");
            if (runtime.rank() == runtime.size() - 1)
                std::ofstream(metadata_path) << original_metadata;
            runtime.barrier();
            Scenario restarted(runtime, grouped, nullptr, constraints);
            auto config = timeConfig(out / (stem + "-restart"));
            config.restart_from = seed_config.checkpoint_directory;
            TimeDriver restart(runtime, config, coupling, restarted.participants, {}, stem, {},
                               &restarted.schedule);
            require(restart.run(), "Restart failed");
            restarted.compare(final);
            if (grouped) {
                const auto metrics = restarted.systems[0]->diagnostics();
                require(metrics.count("a%2Eb.marker") && metrics.count("a.marker"),
                        "Diagnostic member names collided");
            }
        }
    // The same physical state contracts survive cyclic partition sweeps.
    {
        Scenario reference(runtime, true, nullptr, false, true);
        TimeDriver continuous(runtime, timeConfig(out / "cyclic-reference"), coupling,
                              reference.participants, {}, "cyclic", {}, &reference.schedule);
        require(continuous.run(), "Cyclic reference failed");
        const auto values = reference.values();
        auto fault = std::make_shared<Fault>();
        fault->phase = "commit";
        fault->member = 1;
        fault->rank = runtime.size() - 1;
        fault->step = 1;
        Scenario partition(runtime, false, fault, false, true);
        TimeDriver driver(runtime, timeConfig(out / "cyclic-partition"), coupling,
                          partition.participants, {}, "cyclic", {}, &partition.schedule);
        require(!driver.run() && driver.state().accepted_steps == 1,
                "Cyclic partial commit failure was not rejected");
        require(driver.run(), "Cyclic retry failed");
        partition.compare(values);
        require(driver.couplingIterations() > 1,
                "Cyclic state qualification did not perform partition sweeps");
        for (auto &m : partition.models)
            require(m->commits_ == 2 && m->physical == 22,
                    "Trial resets contaminated accepted physical state");
    }
    // Nonlinear response histories travel with the same cross-member and
    // material transaction as the original native BDF qualification.
    for(bool grouped:{false,true}) {
        const auto tag=std::string("storage-")+(grouped?"group":"partition");
        Scenario reference(runtime,grouped,nullptr,false,true,true);
        auto control=timeConfig(out/(tag+"-reference"));
        TimeDriver continuous(runtime,control,coupling,reference.participants,{},tag,{},&reference.schedule);
        require(continuous.run(),"Nonlinear storage reference failed");const auto values=reference.values();
        auto fault=std::make_shared<Fault>();fault->phase="commit";fault->member=1;fault->rank=runtime.size()-1;fault->step=0;
        Scenario interrupted(runtime,grouped,fault,false,true,true);
        TimeDriver recovered(runtime,timeConfig(out/(tag+"-recovered")),coupling,interrupted.participants,{},tag,{},&interrupted.schedule);
        require(!recovered.run()&&recovered.state().accepted_steps==0,"Local storage partial commit did not roll back");
        require(recovered.run(),"Local storage same-history retry failed");interrupted.compare(values);
        Scenario seed(runtime,grouped,nullptr,false,true,true);auto seed_config=timeConfig(out/(tag+"-seed"),.1);
        TimeDriver seeding(runtime,seed_config,coupling,seed.participants,{},tag,{},&seed.schedule);require(seeding.run(),"Local storage checkpoint seed failed");
        Scenario restarted(runtime,grouped,nullptr,false,true,true);auto restart_config=timeConfig(out/(tag+"-restart"));restart_config.restart_from=seed_config.checkpoint_directory;
        TimeDriver resuming(runtime,restart_config,coupling,restarted.participants,{},tag,{},&restarted.schedule);require(resuming.run(),"Local storage checkpoint restart failed");restarted.compare(values);
        // The first attempt commits member zero and fails in member one. The
        // existing time driver must recover the entire group, halve dt, retry,
        // and produce exactly the same result as a clean half-step.
        Scenario half(runtime,grouped,nullptr,false,true,true);auto half_config=timeConfig(out/(tag+"-half"),.05);half_config.dt=.05;
        TimeDriver half_run(runtime,half_config,coupling,half.participants,{},tag,{},&half.schedule);require(half_run.run(),"Half-step reference failed");
        auto once=std::make_shared<Fault>();once->phase="commit";once->member=1;once->rank=runtime.size()-1;once->step=0;
        Scenario retry(runtime,grouped,once,false,true,true);auto retry_config=timeConfig(out/(tag+"-auto-retry"));
        retry_config.pseudo.enabled=true;retry_config.pseudo.max_dt=.1;retry_config.pseudo.min_dt=.01;retry_config.pseudo.growth=1.;retry_config.pseudo.shrink=.5;
        retry_config.pseudo.residual_tolerance=1.e6;retry_config.pseudo.update_tolerance=1.e6;retry_config.pseudo.balance_tolerance=1.e6;
        TimeDriver automatic(runtime,retry_config,coupling,retry.participants,{},tag,{},&retry.schedule);
        require(automatic.run()&&automatic.state().attempted_steps==2&&automatic.state().accepted_steps==1&&std::abs(automatic.state().dt-.05)<1e-15,"Automatic partial-commit reduced-step retry failed");
        retry.compare(half.values());for(auto& m:retry.models)require(m->commits_==1,"Retry double-committed material state");
    }
    // A cross-member contribution is not silently converted to a diagonal block.
    {
        MeshRegistry meshes;
        FieldRegistry fields;
        MeshConfig m;
        m.name = "mesh";
        m.nx = m.ny = 2;
        m.parallel = runtime.size() > 1;
        meshes.create(m, runtime.communicator());
        for (const auto &name : {"u", "v"}) {
            FieldConfig f;
            f.name = name;
            f.mesh = "mesh";
            f.family = "H1";
            f.order = 1;
            fields.create(f, meshes);
        }
        EquationDefinition d;
        d.fields = {"u", "v"};
        Contribution cross;
        cross.name = "cross";
        cross.diagnostic_group = "a.cross";
        cross.kind = NumericalTerm::Mass;
        cross.test_field = "u";
        cross.trial_field = "v";
        d.contributions.push_back(cross);
        Contribution source;
        source.name = "expected";
        source.diagnostic_group = "a.expected";
        source.kind = NumericalTerm::Source;
        source.test_field = "u";
        source.scale = 7;
        d.contributions.push_back(source);
        DiscretePlan plan(d, fields, runtime, runtime.usesDevice() ? "partial" : "full");
        plan.snapshotExternal();
        fields.get("u").solution() = 2;
        fields.get("v").solution() = 7;
        mfem::Vector current;
        plan.gather(current);
        fields.get("u").solution() = 1;
        fields.get("v").solution() = 5;
        mfem::Vector old;
        plan.gather(old);
        auto data = plan.stepData(old, current, .1).member({"u"}, "a.");
        bool rejected = false;
        try {
            data.residualOperator("cross");
        } catch (const std::exception &) {
            rejected = true;
        }
        require(rejected, "Cross-member action was silently dropped");
        auto value = data.residualAction("cross");
        value -= *data.load("expected");
        require(value.Normlinf() < 1e-11, "Cross-member full-state action lost the other field");
        value = data.residualAction("cross", true);
        value *= 7. / 5.;
        value -= *data.load("expected");
        require(value.Normlinf() < 1e-11, "Old cross-member action used current state");
        rejected = false;
        try {
            data.timeDerivative();
        } catch (const std::exception &) {
            rejected = true;
        }
        require(rejected, "Static step data invented a time derivative");
        mfem::Vector history(current.Size());
        history = 100;
        plan.setTimeDerivative(15, history);
        data = plan.stepData(old, current, .1).member({"u"}, "a.");
        mfem::Vector derivative(data.timeDerivative());
        derivative += 70;
        require(derivative.Normlinf() < 1e-12, "Member derivative ignored the integrator history");
        value = data.timeDerivativeAction("cross");
        value *= 7. / 5.;
        value -= *data.load("expected");
        require(value.Normlinf() < 1e-11,
                "Cross-member derivative dropped another field's BDF history");
        auto nested = data.member({"u"}, "");
        auto nested_value = nested.residualAction("cross");
        nested_value -= *data.load("expected");
        require(nested_value.Normlinf() < 1e-11,
                "Nested member view lost an outside Current source");
        nested_value = nested.timeDerivativeAction("cross");
        nested_value *= 7. / 5.;
        nested_value -= *data.load("expected");
        require(nested_value.Normlinf() < 1e-11,
                "Nested member view lost an outside BDF derivative");
        mfem::Vector residual, direction(current.Size()), action, before;
        direction = 1;
        plan.residual(current, EvaluationPoint::NewtonBase, residual);
        plan.analyticAction(direction, before);
        auto point = plan.checkpointState();
        point->restore();
        rejected = false;
        try {
            plan.analyticAction(direction, action);
        } catch (const std::exception &) {
            rejected = true;
        }
        require(rejected, "Rollback reused a stale Newton base");
        rejected = false;
        try {
            plan.assembledTangent();
        } catch (const std::exception &) {
            rejected = true;
        }
        require(rejected, "Rollback reused an explicit tangent without a base");
        plan.snapshotExternal();
        plan.residual(current, EvaluationPoint::NewtonBase, residual);
        plan.analyticAction(direction, action);
        action -= before;
        require(action.Normlinf() < 1e-12, "Re-established JVP differs after rollback");
        if (!runtime.usesDevice() && runtime.size() == 1) {
            plan.assembledTangent().Mult(direction, action);
            action -= before;
            require(action.Normlinf() < 1e-12, "Restored explicit tangent and JVP disagree");
        }
        EquationDefinition duplicate;
        duplicate.fields = {"u"};
        auto term = cross;
        term.name = "duplicate";
        term.trial_field = "u";
        duplicate.contributions = {term, term};
        SystemConfig cfg;
        cfg.name = "owner";
        cfg.assembly = runtime.usesDevice() ? "partial" : "full";
        cfg.equation.fields = {"u"};
        SolveConfig::Group group;
        group.name = "bad";
        group.equations = {"owner"};
        auto &f = fields.get("u");
        auto owner = std::make_shared<int>(1), other_owner = std::make_shared<int>(2);
        std::unique_ptr<mfem::GridFunction> first, trial;
        if (f.isParallel()) {
            first = std::make_unique<mfem::ParGridFunction>(&f.parSpace());
            trial = std::make_unique<mfem::ParGridFunction>(&f.parSpace());
        } else {
            first = std::make_unique<mfem::GridFunction>(&f.space());
            trial = std::make_unique<mfem::GridFunction>(&f.space());
        }
        *first = 8;
        *trial = 9;
        f.bindExternal(*first, owner);
        f.acceptCurrent();
        f.bindTrialView(*trial, owner);
        require(f.acceptedTrueDofs().Min() == 8 && f.solution().Min() == 9,
                "Trial view borrowed current data as Accepted");
        auto field_point = f.checkpointState();
        f.bindExternal(*first, other_owner);
        bool owner_rejected = false;
        try {
            field_point->restore();
        } catch (const std::exception &e) {
            owner_rejected = std::string(e.what()).find("owner") != std::string::npos;
        }
        require(owner_rejected, "Rollback borrowed a replacement owner's Accepted state");
        f.bindExternal(*first, owner);
        f.acceptCurrent();
        rejected = false;
        try {
            buildEquationGroup(group, {&cfg}, {duplicate}, fields, runtime, false);
        } catch (const std::exception &e) {
            rejected =
                std::string(e.what()).find("Duplicate member contribution") != std::string::npos;
        }
        require(rejected, "Ambiguous contribution names were accepted");
    }
    // A rank-local restore error cannot skip later participants or allow retry.
    for (bool grouped : {true, false}) {
        auto fault = std::make_shared<Fault>();
        fault->phase = "restore";
        fault->member = 1;
        fault->rank = runtime.size() - 1;
        Scenario s(runtime, grouped, fault);
        CouplingConfig cfg = coupling;
        cfg.fault_injection.enabled = true;
        cfg.fault_injection.rank = runtime.size() - 1;
        cfg.fault_injection.subsystem = s.participants.back()->name();
        cfg.fault_injection.iteration = 1;
        TimeDriver driver(
            runtime,
            timeConfig(out / (grouped ? "restore-error-group" : "restore-error-partition")), cfg,
            s.participants, {}, "restore-error", {}, &s.schedule);
        bool failed = false;
        try {
            driver.run();
        } catch (const std::exception &e) {
            failed = std::string(e.what()).find("rollback incomplete") != std::string::npos;
        }
        require(failed, "Driver hid incomplete rollback");
        require(driver.state().time == 0 && driver.state().accepted_steps == 0,
                "Failed recovery published time");
        for (int i = 0; i < 2; ++i)
            require(s.models[i]->property->data().Min() == i + 2 &&
                        s.models[i]->marker->Min() == i + 1,
                    "Recovery failure skipped another material participant");
        failed = false;
        try {
            driver.run();
        } catch (const std::exception &e) {
            failed = std::string(e.what()).find("Cannot resume") != std::string::npos;
        }
        require(failed, "Driver resumed an incomplete recovery");
    }
    // Failed recovery is surfaced, rather than silently reported as complete.
    {
        StateTransaction tx;
        int second = 7;
        tx.add("second", stateSnapshot([&] { second = 0; }));
        tx.add("bad",
               stateSnapshot([] { throw std::runtime_error("deliberate restore failure"); }));
        bool failed = false;
        try {
            tx.restore();
        } catch (const std::exception &e) {
            failed = std::string(e.what()).find("incomplete") != std::string::npos;
        }
        require(failed && second == 0,
                "Recovery stopped before remaining members or hid its failure");
    }
    if (runtime.isRoot())
        std::cout
            << "GROUP_TRANSACTION_ACCEPTED 96 phase/member/step failures plus retry, mixed H1/L2 "
               "views, constraints, scoped checkpoints, qdata, Accepted and BDF2 history"
            << std::endl;
}
} // namespace
int main(int argc, char **argv) {
    try {
        const std::string device = argc > 1 ? argv[1] : "cpu";
        RuntimeContext runtime(argc, argv, device, "round_robin_shared");
        std::filesystem::path base = argc > 2 ? argv[2] : "results/group-transaction";
        unsigned long long stamp = 0;
        if (runtime.isRoot())
            stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
        MPI_Bcast(&stamp, 1, MPI_UNSIGNED_LONG_LONG, 0, runtime.communicator());
        const auto out = base / ("run-" + std::to_string(stamp));
        if (runtime.isRoot()) {
            std::filesystem::create_directories(out);
            std::ofstream(base / "last-run.txt") << out.string() << '\n';
        }
        runtime.barrier();
        run(runtime, out);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }
}
