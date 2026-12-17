#include "nexus/Components.hpp"
#include "nexus/Kernel.hpp"
#include "nexus/app/application.hpp"
#include "nexus/config/case_loader.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/time/transient_system.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace Nexus;

class NonlinearCoupleKernel : public ValueKernel {
public:
    static Parameters validParams()
    {
        Parameters p;
        return p.description("Nonlinear reaction u + u^3 - coeff * v")
            .input("self", "concentration", "1")
            .input("other", "concentration", "1")
            .requiredReal("coeff", "1", "Cross coupling coefficient");
    }
    explicit NonlinearCoupleKernel(const Parameters& p)
        : self_(p.input("self")), other_(p.input("other")), coeff_(p.real("coeff"))
    {}
    MFEM_HOST_DEVICE double value(Point p) const
    {
        const double u = p[self_];
        return u + u * u * u - coeff_ * p[other_];
    }
    MFEM_HOST_DEVICE double direction(Point p, Point dp) const
    {
        const double u = p[self_];
        return (1.0 + 3.0 * u * u) * dp[self_] - coeff_ * dp[other_];
    }

private:
    ScalarInput self_;
    ScalarInput other_;
    double coeff_;
};

class NonlinearStorageKernel : public ValueKernel {
public:
    static Parameters validParams()
    {
        Parameters p;
        return p.description("Nonlinear storage U(u) = u + u^3")
            .input("self", "concentration", "1");
    }
    explicit NonlinearStorageKernel(const Parameters& p) : self_(p.input("self")) {}
    MFEM_HOST_DEVICE double value(Point p) const
    {
        const double u = p[self_];
        return u + u * u * u;
    }
    MFEM_HOST_DEVICE double direction(Point p, Point dp) const
    {
        const double u = p[self_];
        return (1.0 + 3.0 * u * u) * dp[self_];
    }

private:
    ScalarInput self_;
};

class UnsupportedTransient final : public TransientSystem {
public:
    const std::string& name() const override { return name_; }
    const std::string& actualAssembly() const override { return name_; }
    const std::string& solverType() const override { return name_; }
    const std::string& preconditionerType() const override { return name_; }
    const SolveStatistics& statistics() const override { return stats_; }
    std::vector<Field*> fields() const override { return {}; }
    std::map<std::string, double> diagnostics() const override { return {}; }
    void setupTime(const TimeState&) override {}
    bool beginStep(const TimeState&) override { return true; }
    bool advanceStep(TimeState&) override { return true; }
    void acceptStep(const TimeState&) override {}
    void rejectStep(const TimeState&) override {}
    void saveState(const std::filesystem::path&) const override {}
    void loadState(const std::filesystem::path&, const TimeState&) override {}

private:
    std::string name_ = "unsupported_transient";
    SolveStatistics stats_;
};

void require(bool condition, const std::string& message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void registerTestModule(ComponentRegistry& registry)
{
    registry.registerModule("steady_init_test");
    Components c(registry);
    c.kernel<NonlinearCoupleKernel>("NonlinearCouple");
    c.kernel<NonlinearStorageKernel>("NonlinearStorage");
}

std::string readText(const std::filesystem::path& path)
{
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("Cannot open file: " + path.string());
    }
    return std::string((std::istreambuf_iterator<char>(in)), {});
}

void writeText(const std::filesystem::path& path, const std::string& text)
{
    std::filesystem::create_directories(path.parent_path());
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Cannot write file: " + path.string());
    }
    out << text;
    if (!out) {
        throw std::runtime_error("Failed writing file: " + path.string());
    }
}

std::size_t countLines(const std::filesystem::path& path)
{
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("Cannot open CSV: " + path.string());
    }
    std::string line;
    std::size_t count = 0;
    while (std::getline(in, line)) {
        if (!line.empty()) {
            ++count;
        }
    }
    return count;
}

double loadFinalFieldMaxDiff(const std::filesystem::path& dir_a,
                             const std::filesystem::path& dir_b,
                             const std::string& field_name,
                             int rank, bool parallel)
{
    std::ostringstream suffix;
    if (parallel) {
        suffix << ".rank" << std::setfill('0') << std::setw(6) << rank;
    }
    const auto file_a = dir_a / (field_name + suffix.str() + ".gf");
    const auto file_b = dir_b / (field_name + suffix.str() + ".gf");
    const auto text_a = readText(file_a);
    const auto text_b = readText(file_b);
    std::istringstream sa(text_a), sb(text_b);
    std::string la, lb;
    // Skip MFEM GridFunction header until data block
    while (std::getline(sa, la) && std::getline(sb, lb)) {
        while (!la.empty() && (la.back() == '\r' || la.back() == ' ')) la.pop_back();
        while (!lb.empty() && (lb.back() == '\r' || lb.back() == ' ')) lb.pop_back();
        if (la.rfind("VDim:", 0) == 0 || la.rfind("Ordering:", 0) == 0) {
            continue;
        }
        char* ea = nullptr;
        char* eb = nullptr;
        const double va = std::strtod(la.c_str(), &ea);
        const double vb = std::strtod(lb.c_str(), &eb);
        if (ea != la.c_str() && *ea == '\0' && eb != lb.c_str() && *eb == '\0') {
            double max_diff = std::abs(va - vb);
            double xa = 0.0, xb = 0.0;
            while (sa >> xa && sb >> xb) {
                max_diff = std::max(max_diff, std::abs(xa - xb));
            }
            return max_diff;
        }
    }
    throw std::runtime_error("Could not parse GridFunction data for " + field_name);
}

std::string buildMonolithicYaml(const std::string& device,
                                const std::filesystem::path& out_dir,
                                const std::string& extra_time,
                                const std::string& extra_source,
                                int newton_max_iter,
                                double u0, double v0)
{
    std::ostringstream yaml;
    yaml << "case_version: 3\n"
         << "modules: [steady_init_test]\n"
         << "runtime:\n"
         << "  device: " << device << "\n"
         << "  device_policy: round_robin_shared\n"
         << "meshes:\n"
         << "  - {name: domain, nx: 4, ny: 4, lx: 1.0, ly: 1.0, parallel: true}\n"
         << "fields:\n"
         << "  - {name: u, mesh: domain, family: H1, order: 1, quantity: concentration, unit: '1', initial_value: " << u0 << "}\n"
         << "  - {name: v, mesh: domain, family: H1, order: 1, quantity: concentration, unit: '1', initial_value: " << v0 << "}\n"
         << "systems:\n"
         << "  - name: sys_u\n"
         << "    type: composed\n"
         << "    equation:\n"
         << "      fields: [u]\n"
         << "      kernels:\n"
         << "        - {name: diff_u, type: diffusion, test_field: u, trial_field: u, coefficient: 1.0}\n"
         << "        - name: react_u\n"
         << "          type: NonlinearCouple\n"
         << "          test_field: u\n"
         << "          parameters: {coeff: 0.5}\n"
         << "          bindings:\n"
         << "            self: {field: u, unit: '1', time_level: current}\n"
         << "            other: {field: v, unit: '1', time_level: current}\n"
         << "        - {name: src_u, type: source, test_field: u, coefficient: 1.5}\n"
         << extra_source
         << "        - name: stor_u\n"
         << "          type: NonlinearStorage\n"
         << "          test_field: u\n"
         << "          bindings: {self: {field: u, unit: '1', time_level: current}}\n"
         << "          time_derivative: true\n"
         << "      observables:\n"
         << "        - {name: total_u, type: scalar_total, test_field: u}\n"
         << "        - {name: err_u, type: l2_error, test_field: u, parameters: {expression: '1', execute_on: accepted, initial: true}}\n"
         << "        - {name: hist_u, type: history, parameters: {columns: 'total_u:total,err_u:err', filename: history_u.csv}}\n"
         << "    execution: {bdf_order: 1}\n"
         << "  - name: sys_v\n"
         << "    type: composed\n"
         << "    equation:\n"
         << "      fields: [v]\n"
         << "      kernels:\n"
         << "        - {name: diff_v, type: diffusion, test_field: v, trial_field: v, coefficient: 1.0}\n"
         << "        - name: react_v\n"
         << "          type: NonlinearCouple\n"
         << "          test_field: v\n"
         << "          parameters: {coeff: 0.25}\n"
         << "          bindings:\n"
         << "            self: {field: v, unit: '1', time_level: current}\n"
         << "            other: {field: u, unit: '1', time_level: current}\n"
         << "        - {name: src_v, type: source, test_field: v, coefficient: 1.75}\n"
         << "        - name: stor_v\n"
         << "          type: NonlinearStorage\n"
         << "          test_field: v\n"
         << "          bindings: {self: {field: v, unit: '1', time_level: current}}\n"
         << "          time_derivative: true\n"
         << "      observables:\n"
         << "        - {name: total_v, type: scalar_total, test_field: v}\n"
         << "        - {name: hist_v, type: history, parameters: {columns: 'total_v:total', filename: history_v.csv}}\n"
         << "    execution: {bdf_order: 1}\n"
         << "coupling:\n"
         << "  field_scales: {u: 1.0, v: 1.0}\n"
         << "solve:\n"
         << "  mode: transient\n"
         << "  initial_state: steady\n"
         << "  groups:\n"
         << "    - name: coupled\n"
         << "      equations: [sys_u, sys_v]\n"
         << "      solve_mode: nonlinear\n"
         << "      solver: {type: gmres, preconditioner: local_ilu, relative_tolerance: 1.0e-12, absolute_tolerance: 1.0e-14, max_iterations: 200}\n"
         << "      newton: {relative_tolerance: 1.0e-12, absolute_tolerance: 1.0e-13, max_iterations: " << newton_max_iter << "}\n"
         << "time:\n"
         << "  initial: 0.0\n"
         << "  dt: 0.1\n"
         << extra_time
         << "visualization: {enabled: false}\n"
         << "output:\n"
         << "  directory: " << out_dir.string() << "\n"
         << "  metrics: metrics.json\n";
    return yaml.str();
}

std::string buildPartitionedYaml(const std::string& device,
                                 const std::filesystem::path& out_dir)
{
    std::ostringstream yaml;
    yaml << "case_version: 3\n"
         << "modules: [steady_init_test]\n"
         << "runtime:\n"
         << "  device: " << device << "\n"
         << "  device_policy: round_robin_shared\n"
         << "meshes:\n"
         << "  - {name: domain, nx: 4, ny: 4, lx: 1.0, ly: 1.0, parallel: true}\n"
         << "fields:\n"
         << "  - {name: u, mesh: domain, family: H1, order: 1, quantity: concentration, unit: '1', initial_value: 0.3}\n"
         << "  - {name: v, mesh: domain, family: H1, order: 1, quantity: concentration, unit: '1', initial_value: 1.7}\n"
         << "systems:\n"
         << "  - name: sys_u\n"
         << "    type: composed\n"
         << "    equation:\n"
         << "      fields: [u]\n"
         << "      kernels:\n"
         << "        - {name: diff_u, type: diffusion, test_field: u, trial_field: u, coefficient: 1.0}\n"
         << "        - name: react_u\n"
         << "          type: NonlinearCouple\n"
         << "          test_field: u\n"
         << "          parameters: {coeff: 0.5}\n"
         << "          bindings:\n"
         << "            self: {field: u, unit: '1', time_level: current}\n"
         << "            other: {field: v, unit: '1', time_level: snapshot, refresh: per_iteration}\n"
         << "        - {name: src_u, type: source, test_field: u, coefficient: 1.5}\n"
         << "        - name: stor_u\n"
         << "          type: NonlinearStorage\n"
         << "          test_field: u\n"
         << "          bindings: {self: {field: u, unit: '1', time_level: current}}\n"
         << "          time_derivative: true\n"
         << "      observables:\n"
         << "        - {name: err_u, type: l2_error, test_field: u, parameters: {expression: '1', execute_on: accepted, initial: true}}\n"
         << "        - {name: total_u, type: scalar_total, test_field: u}\n"
         << "        - {name: hist_u, type: history, parameters: {columns: 'total_u:total,err_u:err', filename: history_u.csv}}\n"
         << "    solver: {type: gmres, preconditioner: local_ilu, relative_tolerance: 1.0e-12, absolute_tolerance: 1.0e-14, max_iterations: 200}\n"
         << "    execution: {bdf_order: 1, newton_relative_tolerance: 1.0e-12, newton_absolute_tolerance: 1.0e-13}\n"
         << "  - name: sys_v\n"
         << "    type: composed\n"
         << "    equation:\n"
         << "      fields: [v]\n"
         << "      kernels:\n"
         << "        - {name: diff_v, type: diffusion, test_field: v, trial_field: v, coefficient: 1.0}\n"
         << "        - name: react_v\n"
         << "          type: NonlinearCouple\n"
         << "          test_field: v\n"
         << "          parameters: {coeff: 0.25}\n"
         << "          bindings:\n"
         << "            self: {field: v, unit: '1', time_level: current}\n"
         << "            other: {field: u, unit: '1', time_level: snapshot, refresh: per_iteration}\n"
         << "        - {name: src_v, type: source, test_field: v, coefficient: 1.75}\n"
         << "        - name: stor_v\n"
         << "          type: NonlinearStorage\n"
         << "          test_field: v\n"
         << "          bindings: {self: {field: v, unit: '1', time_level: current}}\n"
         << "          time_derivative: true\n"
         << "    solver: {type: gmres, preconditioner: local_ilu, relative_tolerance: 1.0e-12, absolute_tolerance: 1.0e-14, max_iterations: 200}\n"
         << "    execution: {bdf_order: 1, newton_relative_tolerance: 1.0e-12, newton_absolute_tolerance: 1.0e-13}\n"
         << "coupling:\n"
         << "  scheme: picard\n"
         << "  relaxation_method: anderson\n"
         << "  relaxation: 1.0\n"
         << "  anderson_depth: 4\n"
         << "  monitor_residual: true\n"
         << "  relative_tolerance: 1.0e-11\n"
         << "  max_iterations: 100\n"
         << "  field_scales: {u: 1.0, v: 1.0}\n"
         << "solve:\n"
         << "  mode: transient\n"
         << "  initial_state: steady\n"
         << "time:\n"
         << "  initial: 0.0\n"
         << "  final: 0.4\n"
         << "  dt: 0.1\n"
         << "  max_steps: 10\n"
         << "visualization: {enabled: false}\n"
         << "output:\n"
         << "  directory: " << out_dir.string() << "\n"
         << "  metrics: metrics.json\n";
    return yaml.str();
}

} // namespace

int main(int argc, char** argv)
{
    try {
        const std::string device = argc > 1 ? argv[1] : "cpu";
        RuntimeContext runtime(argc, argv, device, "round_robin_shared");
        unsigned long long stamp = 0;
        if (runtime.isRoot()) {
            stamp = static_cast<unsigned long long>(
                std::chrono::high_resolution_clock::now().time_since_epoch().count());
        }
        MPI_Bcast(&stamp, 1, MPI_UNSIGNED_LONG_LONG, 0, runtime.communicator());
        const auto base = std::filesystem::path("test-results") /
            ("initial-steady-" + device + "-mpi" + std::to_string(runtime.size()) +
             "-" + std::to_string(stamp));
        if (runtime.isRoot()) {
            std::filesystem::create_directories(base);
        }
        runtime.barrier();
        try {

        auto runYaml = [&](const std::string& name, const std::string& yaml_text) -> int {
            const auto yaml_path = base / (name + ".yaml");
            if (runtime.isRoot()) {
                writeText(yaml_path, yaml_text);
            }
            runtime.barrier();
            auto cfg = CaseLoader().load(yaml_path.string());
            Application app(std::move(cfg), runtime, yaml_path.string(), registerTestModule);
            return app.run();
        };

        // 1. Monolithic nonlinear coupled steady-hold with BDF1 local nonlinear storage
        {
            const auto out = base / "monolithic";
            const int rc = runYaml("monolithic",
                buildMonolithicYaml(device, out, "  final: 0.4\n  max_steps: 10\n", "", 30, 0.2, 1.8));
            require(rc == 0, "Monolithic steady-hold failed");
            if (runtime.isRoot()) {
                const auto metrics = readText(out / "metrics.json");
                require(metrics.find("\"executed\": true") != std::string::npos, "Missing initial_steady executed=true");
                require(metrics.find("\"converged\": true") != std::string::npos, "Missing initial_steady converged=true");
                require(metrics.find("\"phase_seconds\"") != std::string::npos, "Missing phase_seconds");
                const auto csv = out / "sys_u" / "history_u.csv";
                require(countLines(csv) == 6, "Expected header + 5 rows (t=0..0.4) in history_u.csv, got " + std::to_string(countLines(csv)));
                require(metrics.find("\"sys_u.observations.err_u.evaluations\": 6") != std::string::npos ||
                        metrics.find("\"sys_u.observations.err_u.evaluations\": 5") != std::string::npos,
                        "Expected 5 or 6 err_u evaluations");
                std::ifstream in(csv);
                std::string header, line;
                std::getline(in, header);
                while (std::getline(in, line)) {
                    if (line.empty()) continue;
                    std::istringstream ls(line);
                    std::string t_s, total_s, err_s;
                    std::getline(ls, t_s, ',');
                    std::getline(ls, total_s, ',');
                    std::getline(ls, err_s, ',');
                    require(std::abs(std::stod(total_s) - 1.0) < 1e-11, "Steady-hold total drifted: " + total_s);
                    require(std::stod(err_s) < 1e-11, "Steady-hold L2 error from 1.0 exceeded 1e-11: " + err_s);
                }
            }
        }

        // 2. Partitioned 2-equation cyclic coupled steady-hold (Anderson + monitor_residual)
        {
            const auto out = base / "partitioned";
            const int rc = runYaml("partitioned", buildPartitionedYaml(device, out));
            require(rc == 0, "Partitioned steady-hold failed");
            if (runtime.isRoot()) {
                const auto metrics = readText(out / "metrics.json");
                require(metrics.find("\"executed\": true") != std::string::npos, "Partitioned initial_steady not executed");
                require(metrics.find("\"converged\": true") != std::string::npos, "Partitioned initial_steady not converged");
                require(metrics.find("\"coupling_iterations\": 1,") == std::string::npos,
                        "Partitioned steady initialization did not perform multiple outer iterations");
                const auto csv = out / "sys_u" / "history_u.csv";
                require(countLines(csv) == 6, "Expected header + 5 rows in partitioned history_u.csv");
                std::ifstream in(csv);
                std::string header, line;
                std::getline(in, header);
                while (std::getline(in, line)) {
                    if (line.empty()) continue;
                    std::istringstream ls(line);
                    std::string t_s, total_s, err_s;
                    std::getline(ls, t_s, ',');
                    std::getline(ls, total_s, ',');
                    std::getline(ls, err_s, ',');
                    require(std::abs(std::stod(total_s) - 1.0) < 1e-10, "Partitioned steady-hold total drifted");
                    require(std::stod(err_s) < 1e-10, "Partitioned steady-hold L2 error exceeded 1e-10");
                }
            }
        }

        // 3. Time-dependent perturbation + V6 checkpoint restart consistency
        {
            const auto out_cont = base / "pert-cont";
            const auto ckpt_dir = base / "pert-ckpt";
            const auto out_rest = base / "pert-restart";
            const std::string src = "        - {name: pert_u, type: source, test_field: u, parameters: {expression: '-0.5*t'}}\n";
            const int rc1 = runYaml("pert-cont",
                buildMonolithicYaml(device, out_cont,
                    "  final: 0.5\n  max_steps: 10\n  checkpoint_interval: 3\n  checkpoint_directory: " + ckpt_dir.string() + "\n",
                    src, 30, 0.2, 1.8));
            require(rc1 == 0, "Continuous perturbation run failed");

            const int rc2 = runYaml("pert-restart",
                buildMonolithicYaml(device, out_rest,
                    "  final: 0.5\n  max_steps: 10\n  restart_from: " + ckpt_dir.string() + "\n",
                    src, 30, 0.2, 1.8));
            require(rc2 == 0, "Restart perturbation run failed");
            if (runtime.isRoot()) {
                const auto metrics_cont = readText(out_cont / "metrics.json");
                const auto metrics = readText(out_rest / "metrics.json");
                require(metrics.find("\"executed\": false") != std::string::npos,
                        "Restart did not skip initial_steady solve");
                require(metrics.find("\"accepted_steps\": 5") != std::string::npos,
                        "Restart accepted_steps mismatch");
                auto extractField = [](const std::string& text, const std::string& key) -> std::string {
                    const std::string k = "\"" + key + "\": ";
                    const auto pos = text.find(k);
                    if (pos == std::string::npos) return "";
                    const auto end = text.find_first_of(",}", pos + k.size());
                    return text.substr(pos + k.size(), end - (pos + k.size()));
                };
                const auto solve_calls = extractField(metrics, "solve_calls");
                require(!solve_calls.empty() && std::stoi(solve_calls) > 0,
                        "Restart solve_calls <= 0 (expected post-checkpoint steps): " + solve_calls);
                const auto eval_cont = extractField(metrics_cont, "sys_u.observations.err_u.evaluations");
                const auto eval_rest = extractField(metrics, "sys_u.observations.err_u.evaluations");
                require(!eval_cont.empty() && eval_cont == eval_rest,
                        "Restart observation evaluation count mismatch: cont=" + eval_cont + " rest=" + eval_rest);
                const auto tot_cont = extractField(metrics_cont, "sys_u.total_u");
                const auto tot_rest = extractField(metrics, "sys_u.total_u");
                require(!tot_cont.empty() && !tot_rest.empty() &&
                        std::abs(std::stod(tot_cont) - std::stod(tot_rest)) < 1e-12,
                        "Restart total_u mismatch: cont=" + tot_cont + " rest=" + tot_rest);
            }
            const double du = loadFinalFieldMaxDiff(out_cont, out_rest, "u", runtime.rank(), true);
            const double dv = loadFinalFieldMaxDiff(out_cont, out_rest, "v", runtime.rank(), true);
            require(runtime.max(du) < 1e-12 && runtime.max(dv) < 1e-12,
                    "Restarted final solution differs from continuous run");
        }

        // 4. Non-convergence rollback
        {
            const auto out = base / "fail-rollback";
            const int rc = runYaml("fail-rollback",
                buildMonolithicYaml(device, out, "  final: 0.4\n  max_steps: 10\n", "", 1, 0.2, 1.8));
            require(rc == 2, "Expected exit code 2 on non-convergent initial_steady");
            if (runtime.isRoot()) {
                const auto metrics = readText(out / "metrics.json");
                require(metrics.find("\"executed\": true") != std::string::npos &&
                        metrics.find("\"converged\": false") != std::string::npos &&
                        metrics.find("\"accepted_steps\": 0") != std::string::npos,
                        "Failed initial_steady did not record clean rollback state");
            }
        }

        // 5. Five negative rejections
        {
            auto expectLoadFail = [&](const std::string& name, const std::string& text, const std::string& needle) {
                const auto p = base / (name + ".yaml");
                if (runtime.isRoot()) writeText(p, text);
                runtime.barrier();
                bool threw = false;
                try {
                    CaseLoader().load(p.string());
                } catch (const std::exception& e) {
                    threw = std::string(e.what()).find(needle) != std::string::npos;
                }
                require(threw, "Negative case did not fail with expected message (" + needle + "): " + name);
            };
            const std::string valid = buildMonolithicYaml(device, base / "neg-unused", "  final: 0.4\n  max_steps: 10\n", "", 30, 1.0, 1.0);
            {
                std::string bad = valid;
                bad.replace(bad.find("mode: transient"), 15, "mode: steady");
                expectLoadFail("neg-steady", bad, "requires solve.mode=transient");
            }
            {
                const std::string bad = buildMonolithicYaml(
                    device, base / "neg-unused",
                    "  final: 0.4\n  max_steps: 10\n  pseudo_steady: {residual_tolerance: 1.0e-6}\n",
                    "", 30, 1.0, 1.0);
                expectLoadFail("neg-pseudo", bad, "pseudo_steady");
            }
            {
                std::string bad = valid;
                bad.replace(bad.find("initial_state: steady"), 21, "initial_state: bogus");
                expectLoadFail("neg-enum", bad, "must be none or steady");
            }
            {
                UnsupportedTransient dummy;
                bool threw = false;
                try {
                    dummy.prepareSteadyState(0.0);
                } catch (const std::exception& e) {
                    threw = std::string(e.what()).find("not supported") != std::string::npos;
                }
                require(threw, "Unsupported TransientSystem did not reject prepareSteadyState");
                threw = false;
                try {
                    dummy.solveSteadyState(0.0);
                } catch (const std::exception& e) {
                    threw = std::string(e.what()).find("not supported") != std::string::npos;
                }
                require(threw, "Unsupported TransientSystem did not reject solveSteadyState");
            }
            {
                std::ostringstream bad;
                bad << "case_version: 3\nmodules: [steady_init_test]\nruntime: {device: " << device << "}\n"
                    << "meshes: [{name: m, nx: 2, ny: 2, parallel: true}]\n"
                    << "fields: [{name: u, mesh: m, family: H1, order: 1, quantity: concentration, unit: '1', initial_value: 1.0}]\n"
                    << "systems:\n"
                    << "  - name: s\n    type: composed\n"
                    << "    equation:\n      fields: [u]\n      kernels: [{name: d, type: diffusion, test_field: u, trial_field: u, coefficient: 1.0}, {name: st, type: NonlinearStorage, test_field: u, bindings: {self: {field: u, unit: '1', time_level: current}}, time_derivative: true}]\n"
                    << "    eigenproblem:\n      left: {fields: [u], kernels: [{name: d, type: diffusion, test_field: u, trial_field: u, coefficient: 1.0}]}\n      right: {fields: [u], kernels: [{name: m, type: mass, test_field: u, trial_field: u, coefficient: 1.0}]}\n"
                    << "    initial_state: {}\n"
                    << "    execution: {bdf_order: 1}\n"
                    << "solve: {mode: transient, initial_state: steady}\n"
                    << "time: {initial: 0.0, final: 0.2, dt: 0.1, max_steps: 5}\n";
                const auto p = base / "neg-eq-init.yaml";
                if (runtime.isRoot()) writeText(p, bad.str());
                runtime.barrier();
                bool threw = false;
                std::string last_err = "<no exception>";
                try {
                    auto cfg = CaseLoader().load(p.string());
                    Application app(std::move(cfg), runtime, p.string(), registerTestModule);
                    app.run();
                } catch (const std::exception& e) {
                    last_err = e.what();
                    threw = last_err.find("equation initial_state") != std::string::npos;
                }
                require(threw, "Mixing solve.initial_state=steady with systems[].initial_state was not rejected (got: " + last_err + ")");
            }
        }

        if (runtime.isRoot()) {
            std::cout << "INITIAL_STEADY_ACCEPTED on " << device << " (mpi=" << runtime.size() << ")\n";
        }
        } catch (const std::exception& e) {
            std::cerr << e.what() << std::endl;
            int init = 0, fin = 0;
            MPI_Initialized(&init);
            MPI_Finalized(&fin);
            if (init && !fin) {
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
            return 1;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }
}
