#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/time_driver.hpp"
#include "nexus/time/transient_system.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void require(bool cond, const char* msg) {
    if (!cond) throw std::runtime_error(msg);
}

std::string readText(const std::filesystem::path& p) {
    std::ifstream in(p);
    if (!in) throw std::runtime_error("Cannot open " + p.string());
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

void writeText(const std::filesystem::path& p, const std::string& s) {
    std::filesystem::create_directories(p.parent_path());
    std::ofstream out(p);
    if (!out) throw std::runtime_error("Cannot write " + p.string());
    out << s;
}

std::vector<double> readCsvTimes(const std::filesystem::path& csv) {
    std::ifstream in(csv);
    if (!in) throw std::runtime_error("Missing CSV: " + csv.string());
    std::string line;
    std::getline(in, line); // header
    std::vector<double> times;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const auto comma = line.find(',');
        times.push_back(std::stod(comma == std::string::npos ? line : line.substr(0, comma)));
    }
    return times;
}

double extractMetricNumber(const std::string& json, const std::string& key) {
    const std::string needle = "\"" + key + "\": ";
    const auto pos = json.find(needle);
    if (pos == std::string::npos) throw std::runtime_error("Missing metric key: " + key);
    const auto start = pos + needle.size();
    const auto end = json.find_first_of(",}\n", start);
    return std::stod(json.substr(start, end - start));
}

void testRelativeTimeSnapping(Nexus::RuntimeContext& runtime) {
    // 1. dt=0.005, final=2.0, max_steps=400 on CompiledTransientSystem (bdf_order=2):
    //    must complete in exact 400 steps with state.time == 2.0 and keep BDF2 order 2.
    {
        Nexus::MeshRegistry meshes;
        meshes.create({"m", "", 3, 3});
        Nexus::FieldRegistry fields;
        fields.create({"u", "m", "H1", 1, 1, 1.0, "", "temperature", "K"}, meshes);

        Nexus::EquationDefinition def;
        def.fields = {"u"};
        def.contributions.push_back({"diff", "", "u", "u", Nexus::StateLevel::Current,
                                     Nexus::NumericalTerm::Diffusion, 0.1, false, false, true});
        def.contributions.push_back({"mass", "", "u", "u", Nexus::StateLevel::Current,
                                     Nexus::NumericalTerm::Mass, 1.0, false, true, true});
        def.essential.push_back({"u", {1, 2, 3, 4}, 0.0});

        Nexus::SystemConfig syscfg;
        syscfg.name = "heat";
        syscfg.assembly = "partial";
        syscfg.solver.type = "cg";
        syscfg.solver.preconditioner = "jacobi";
        syscfg.solver.relative_tolerance = 1e-12;
        syscfg.execution["bdf_order"] = 2.0;

        auto sys = Nexus::buildEquationSystem(syscfg, def, fields, runtime, true);
        Nexus::TimeConfig tcfg;
        tcfg.initial = 0.0;
        tcfg.final = 2.0;
        tcfg.dt = 0.005;
        tcfg.max_steps = 400;

        Nexus::CouplingConfig ccfg;
        ccfg.scheme = "staggered_once";
        Nexus::TimeDriver driver(runtime, tcfg, ccfg, {sys.get()}, {}, "p3-snap-400");
        require(driver.run(), "dt=0.005, final=2.0, max_steps=400 must succeed");
        require(driver.state().accepted_steps == 400, "Expected exact 400 accepted steps");
        require(driver.state().time == 2.0, "Expected exact snapped final time == 2.0");
        require(sys->diagnostics().at("bdf_order_active") == 2.0,
                "Terminal snapped step must keep BDF order 2 without dropping to BDF1");
    }

    // 2. Non-divisible final=0.013, dt=0.005: 3 steps (0.005, 0.005, 0.003), exact 0.013.
    {
        Nexus::MeshRegistry meshes;
        meshes.create({"m", "", 3, 3});
        Nexus::FieldRegistry fields;
        fields.create({"u", "m", "H1", 1, 1, 1.0, "", "temperature", "K"}, meshes);

        Nexus::EquationDefinition def;
        def.fields = {"u"};
        def.contributions.push_back({"diff", "", "u", "u", Nexus::StateLevel::Current,
                                     Nexus::NumericalTerm::Diffusion, 0.1, false, false, true});
        def.contributions.push_back({"mass", "", "u", "u", Nexus::StateLevel::Current,
                                     Nexus::NumericalTerm::Mass, 1.0, false, true, true});
        Nexus::SystemConfig syscfg;
        syscfg.name = "heat";
        syscfg.assembly = "partial";
        syscfg.solver.relative_tolerance = 1e-12;
        syscfg.execution["bdf_order"] = 2.0;

        auto sys = Nexus::buildEquationSystem(syscfg, def, fields, runtime, true);
        Nexus::TimeConfig tcfg;
        tcfg.initial = 0.0;
        tcfg.final = 0.013;
        tcfg.dt = 0.005;
        tcfg.max_steps = 3;
        Nexus::CouplingConfig ccfg;
        ccfg.scheme = "staggered_once";
        Nexus::TimeDriver driver(runtime, tcfg, ccfg, {sys.get()}, {}, "p3-nondiv");
        std::vector<double> dts;
        require(driver.run(), "non-divisible 0.013 run failed");
        require(driver.state().accepted_steps == 3, "Expected 3 steps for final=0.013, dt=0.005");
        require(std::abs(driver.state().time - 0.013) == 0.0, "Expected exact time == 0.013");
        require(sys->diagnostics().at("bdf_order_active") == 1.0,
                "Actually shortened final step (0.003) should cleanly drop to BDF1");
    }

    // 3. Very small time scale final=1e-9, dt=1e-10: exact 10 steps, exact time == 1e-9.
    {
        Nexus::MeshRegistry meshes;
        meshes.create({"m", "", 3, 3});
        Nexus::FieldRegistry fields;
        fields.create({"u", "m", "H1", 1, 1, 1.0, "", "temperature", "K"}, meshes);

        Nexus::EquationDefinition def;
        def.fields = {"u"};
        def.contributions.push_back({"diff", "", "u", "u", Nexus::StateLevel::Current,
                                     Nexus::NumericalTerm::Diffusion, 1e6, false, false, true});
        def.contributions.push_back({"mass", "", "u", "u", Nexus::StateLevel::Current,
                                     Nexus::NumericalTerm::Mass, 1.0, false, true, true});
        Nexus::SystemConfig syscfg;
        syscfg.name = "heat";
        syscfg.assembly = "partial";
        syscfg.solver.relative_tolerance = 1e-12;
        syscfg.execution["bdf_order"] = 2.0;

        auto sys = Nexus::buildEquationSystem(syscfg, def, fields, runtime, true);
        Nexus::TimeConfig tcfg;
        tcfg.initial = 0.0;
        tcfg.final = 1.0e-9;
        tcfg.dt = 1.0e-10;
        tcfg.max_steps = 10;
        Nexus::CouplingConfig ccfg;
        ccfg.scheme = "staggered_once";
        Nexus::TimeDriver driver(runtime, tcfg, ccfg, {sys.get()}, {}, "p3-tiny-scale");
        require(driver.run(), "tiny time scale run failed");
        require(driver.state().accepted_steps == 10, "Expected exact 10 steps at 1e-10 scale");
        require(driver.state().time == 1.0e-9, "Expected exact time == 1e-9");
        require(sys->diagnostics().at("bdf_order_active") == 2.0,
                "Tiny time scale must preserve BDF2 order 2 on terminal step");
    }
}

void testRestartHistoryCleanliness(const std::string& nexus_bin,
                                   const std::filesystem::path& out_root) {
    std::filesystem::remove_all(out_root);
    std::filesystem::create_directories(out_root);

    auto makeYaml = [&](const std::filesystem::path& odir, const std::string& extra_time) {
        std::ostringstream ss;
        ss << "case_version: 3\n"
           << "runtime: {device: cpu}\n"
           << "modules: [diffusion]\n"
           << "meshes: [{name: slab, nx: 4, ny: 4, lx: 1.0, ly: 1.0}]\n"
           << "fields: [{name: u, mesh: slab, family: H1, order: 1, initial_value: 1.0}]\n"
           << "systems:\n"
           << "  - name: diff\n"
           << "    type: composed\n"
           << "    equation:\n"
           << "      fields: [u]\n"
           << "      kernels:\n"
           << "        - {name: diff, type: diffusion, test_field: u, trial_field: u, coefficient: 0.2}\n"
           << "        - {name: mass, type: mass, test_field: u, trial_field: u, coefficient: 1.0, time_derivative: true}\n"
           << "        - {name: src, type: source, test_field: u, parameters: {expression: '0.5*t'}}\n"
           << "      boundary_conditions:\n"
           << "        - {name: b0, type: dirichlet, field: u, value: 0.0}\n"
           << "      observables:\n"
           << "        - {name: u_tot, type: scalar_total, test_field: u}\n"
           << "        - {name: hist_u, type: history, parameters: {columns: 'u_tot:u_tot', filename: history_u.csv}}\n"
           << "    solver: {type: cg, preconditioner: jacobi, relative_tolerance: 1.0e-12}\n"
           << "    execution: {bdf_order: 2}\n"
           << "solve: {mode: transient}\n"
           << "time:\n"
           << "  initial: 0.0\n"
           << "  dt: 0.1\n"
           << extra_time
           << "visualization: {enabled: false}\n"
           << "output: {directory: " << odir.string() << ", metrics: metrics.json, file_visualization: {enabled: false}}\n";
        return ss.str();
    };

    const auto ckpt = out_root / "ckpt";
    const auto seed_dir = out_root / "seed";
    const auto cont_dir = out_root / "cont";
    const auto rest_dir = out_root / "rest";
    const auto zero_dir = out_root / "zero";

    writeText(out_root / "seed.yaml",
              makeYaml(seed_dir, "  final: 0.3\n  max_steps: 3\n  checkpoint_interval: 3\n  checkpoint_directory: " +
                                     ckpt.string() + "\n"));
    writeText(out_root / "cont.yaml", makeYaml(cont_dir, "  final: 0.5\n  max_steps: 5\n"));
    writeText(out_root / "rest.yaml",
              makeYaml(rest_dir, "  final: 0.5\n  max_steps: 5\n  restart_from: " + ckpt.string() + "\n"));
    writeText(out_root / "zero.yaml",
              makeYaml(zero_dir, "  final: 0.3\n  max_steps: 5\n  restart_from: " + ckpt.string() + "\n"));

    auto runCli = [&](const std::string& tag) {
        const std::string cmd = "\"" + nexus_bin + "\" \"" + (out_root / (tag + ".yaml")).string() + "\" > \"" +
                                (out_root / (tag + ".log")).string() + "\" 2>&1";
        require(std::system(cmd.c_str()) == 0, ("CLI run failed for " + tag).c_str());
    };
    runCli("seed");
    runCli("cont");
    runCli("rest");
    runCli("zero");

    const auto cont_times = readCsvTimes(cont_dir / "history_u.csv");
    const auto rest_times = readCsvTimes(rest_dir / "history_u.csv");
    require(cont_times.size() == 6 && std::abs(cont_times.front() - 0.0) < 1e-14,
            "Continuous run history should have 6 rows starting at t=0.0");
    require(rest_times.size() == 2,
            "Restarted run history_u.csv must contain only post-restart steps (2 rows, no t=0 row)");
    require(std::abs(rest_times[0] - 0.4) < 1e-12 && std::abs(rest_times[1] - 0.5) < 1e-12,
            "Restarted history_u.csv first row must be t_restart + dt (0.4, 0.5)");

    require(!std::filesystem::exists(zero_dir / "history_u.csv") ||
                readCsvTimes(zero_dir / "history_u.csv").empty(),
            "Zero-step restart must not emit a spurious t=0 history row");

    const auto m_seed = readText(seed_dir / "metrics.json");
    const auto m_zero = readText(zero_dir / "metrics.json");
    const auto m_cont = readText(cont_dir / "metrics.json");
    const auto m_rest = readText(rest_dir / "metrics.json");

    require(extractMetricNumber(m_seed, "observations.u_tot.evaluations") ==
                extractMetricNumber(m_zero, "observations.u_tot.evaluations"),
            "Zero-step restart altered observation evaluation count");
    require(extractMetricNumber(m_cont, "observations.u_tot.evaluations") ==
                extractMetricNumber(m_rest, "observations.u_tot.evaluations"),
            "Continued restart observation evaluation count differs from continuous run");
    require(std::abs(extractMetricNumber(m_cont, "u_tot") - extractMetricNumber(m_rest, "u_tot")) < 1e-12,
            "Continued restart final u_tot differs from continuous run");
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: nexus_time_snap_restart <nexus_bin> <output_dir>\n";
        return 1;
    }
    const std::string nexus_bin = argv[1];
    const std::filesystem::path out_root = argv[2];
    Nexus::RuntimeContext runtime(argc, argv, "cpu");
    testRelativeTimeSnapping(runtime);
    if (runtime.isRoot()) {
        testRestartHistoryCleanliness(nexus_bin, out_root);
    }
    std::cout << "time_snap_restart_passed=1\n";
    return 0;
}
