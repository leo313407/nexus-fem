#pragma once
#include <optional>
#include <memory>

#include <map>
#include <string>
#include <variant>
#include <vector>

namespace Nexus {

struct MeshConfig {
    std::string name;
    std::string file;
    int nx = 0;
    int ny = 0;
    double lx = 1.0;
    double ly = 1.0;
    int refinement_steps = 0;
    bool parallel = false;
};

struct FieldConfig {
    std::string name;
    std::string mesh;
    std::string family = "H1";
    int order = 1;
    int components = 1;
    double initial_value = 0.0;
    std::string initial_function;
    std::string quantity, unit;
};

struct MaterialPropertyConfig {
    std::string provider;
    std::string unit;
    double value = 0.0;
    std::map<std::string, double> parameters;
    std::map<std::string, std::string> parameter_units;
    std::map<std::string, std::string> string_parameters;
    std::string execution;
    std::string staging;
    bool has_value = false;
    std::optional<std::pair<double, double>> valid_range;
    std::string provider_version;
};

struct MaterialConfig {
    std::string id;
    std::string name;
    std::string model;
    std::string phase = "solid";
    std::vector<std::string> allowed_phases;
    std::string composition_basis;
    std::string composition_source;
    std::vector<std::pair<std::string, double>> composition;
    std::map<std::string, std::string> metadata;
    std::map<std::string, MaterialPropertyConfig> properties;
};

struct MaterialMapConfig {
    std::string name;
    std::string mesh;
    struct Assignment { std::string material; std::vector<int> attributes; };
    std::vector<Assignment> assignments;
};

struct MaterialStateConfig {
    std::optional<double> value;
    std::string coupling;
    std::string field;
    std::string source;
    std::string unit;
    std::string time_level = "accepted";
    int component = 0;
    std::string refresh;
};

// A field declaration is expanded by CaseLoader before runtime objects are
// created.  The runtime therefore continues to see ordinary named fields.

struct CoefficientConfig {
    std::string name;
    std::string type;
    std::string expression;
    double value = 0.0;
    std::map<std::string, std::string> dependencies;
    struct FieldDependency {
        std::string system;
        std::string field;
        std::string purpose;
        std::string time_level = "accepted";
        std::string input;
    };
    std::map<std::string, FieldDependency> field_dependencies;
    std::map<std::string, double> parameters;
    std::vector<std::string> depends_on;
    // Table coefficient fields.  The file is resolved relative to the case file.
    std::string file;
    std::string table_reference;
    std::vector<std::string> axes;
    std::string interpolation = "linear";
    std::string extrapolation = "error";
    // Optional inline regular table.  Axis names/order remain in `axes`.
    std::vector<std::vector<double>> table_axis_values;
    std::vector<double> table_values;
};

using ComponentParameterValue =
    std::variant<double, std::vector<double>, std::string, bool>;
using ComponentParameters = std::map<std::string, ComponentParameterValue>;

struct KernelConfig {
    std::string type;
    std::string coefficient_name;
    CoefficientConfig coefficient;
    std::string trial_field;
    std::string trial_state = "current";
    std::string test_field;
    std::string output_field;
    double scale = 1.0;
    bool transpose = false;
    ComponentParameters parameters;
    // Declarative contribution instance.
    std::string name;
    std::vector<int> attributes;
    std::vector<std::string> fields;
    std::map<std::string, MaterialStateConfig> bindings;
    std::string material_map;
    std::map<std::string, MaterialStateConfig> material_state;
    bool time_derivative = false;
    std::string diagnostic_group;
    std::string representation = "auto";
    std::string mixing_precision = "fp64";
    bool preconditioning = true;
    int integration_order = -1;
    std::string integration_rule = "gauss";
};

struct BoundaryConfig {
    std::string type;
    std::string coefficient;
    std::vector<int> attributes;
    double value = 0.0;
    double h = 0.0;
    double exterior_value = 0.0;
    std::string unit;
    std::string exterior_unit;
    std::vector<double> vector_value;
    ComponentParameters parameters;
    std::string name, field;
    std::vector<std::string> fields;
    std::map<std::string, MaterialStateConfig> bindings, material_state;
    std::string material_map;
    int integration_order = -1;
    std::string integration_rule = "gauss";
};

struct LocalILUConfig {
    int fill_level = 1;
    std::string reordering = "rcm";
    std::string triangular_solve = "direct";
    int lower_iterations = 5;
    int upper_iterations = 5;
};

struct SolverConfig {
    std::string type = "cg";
    std::string preconditioner = "auto";
    double relative_tolerance = 1.0e-10;
    double absolute_tolerance = 0.0;
    double mass_relative_tolerance = 1.0e-12;
    double pressure_relative_tolerance = 1.0e-6;
    double helmholtz_relative_tolerance = 1.0e-8;
    int max_iterations = 1000;
    int print_level = 0;
    int krylov_dimension = 50;
    int chebyshev_order = 2;
    LocalILUConfig local_ilu;
};

struct EquationConfig {
    std::vector<std::string> fields;
    std::vector<KernelConfig> kernels;
    std::vector<BoundaryConfig> boundary_conditions;
    std::vector<KernelConfig> observables;
    std::vector<std::string> zero_mean_fields;
    std::vector<std::pair<std::string,std::string>> saddle_blocks;
    bool local_algebra = false; // explicit legacy serial local-DOF convention
};

struct EquationCompositionConfig {
    bool eigenproblem = false;
    EquationConfig left, right, normalization;
    double normalization_value = 1.0;
    ComponentParameters eigen_options;
    std::vector<double> audit_combination;
    bool initial_state = false;
    EquationConfig equilibrium;
    std::vector<std::string> scale_by_eigenvalue, equilibrium_scale_by_eigenvalue;
};

struct SystemConfig {
    std::string name;
    std::string type = "composed";
    std::string assembly = "auto";
    SolverConfig solver;
    EquationConfig equation;
    ComponentParameters execution; // platform numerical controls only
    // Unit metadata is kept separate from numeric values so that
    // a material thermal equation cannot silently interpret a dimensionless
    // source as W/m3.
    std::string source_unit;
    std::string material_map;
    std::map<std::string, MaterialStateConfig> material_state;
    ComponentParameters parameters; // equation-owned physical parameters
    std::map<std::string, MaterialStateConfig> bindings;
    std::shared_ptr<EquationCompositionConfig> composition;
};

struct CouplingConfig {
    std::string scheme = "auto";
    bool monitor_residual = false;
    int max_iterations = 30;
    double relative_tolerance = 1.0e-6;
    double relaxation = 1.0;
    std::string relaxation_method = "fixed";
    int anderson_depth = 4;
    // Fixed physical amplitude scales; independent of the starting guess and
    // of additive references such as absolute pressure or temperature.
    std::map<std::string,double> field_scales;
    struct FaultInjection {
        bool enabled = false;
        int rank = -1;
        std::string subsystem;
        int iteration = -1;
    } fault_injection;
    std::string mesh_relation = "same_topology";
    struct TransferRule {
        std::string source;
        std::string target;
        std::string source_field;
        std::string target_field;
        std::string purpose = "field";
        std::string frequency = "per_step";
        std::string method = "auto";
        std::string conservation = "none";
        std::string outside_policy = "error";
        double outside_value = 0.0;
        std::vector<int> target_boundary_attributes;
        std::vector<int> source_boundary_attributes;
        std::string input; // appended: explicit consumer input identity
    };
    std::vector<TransferRule> transfers;
};

/** Platform-level selection of the mathematical solution workflow. */
struct SolveConfig {
    std::string mode = "auto";
    std::string initial_state = "none";
    // Ordered algebraic consistency solves at fixed external initial fields.
    std::vector<std::string> initialize;
    struct Group {
        std::string name;
        std::vector<std::string> equations;
        std::string solve_mode = "auto";
        std::optional<SolverConfig> solver;
        struct Newton {
            std::optional<std::string> tangent;
            std::optional<double> relative_tolerance;
            std::optional<double> absolute_tolerance;
            std::optional<int> max_iterations;
            std::optional<int> max_backtracks;
            std::optional<int> preconditioner_interval;
            std::optional<int> print_level;
            std::optional<std::string> forcing_term;
            std::optional<double> forcing_eta_initial;
            std::optional<double> forcing_eta_max;
            std::optional<double> forcing_gamma;
            std::optional<double> forcing_alpha;
            std::optional<int> preconditioner_reuse_solves;
        } newton;
    };
    std::vector<Group> groups;
    struct Eigenvalue {
        std::string method = "power";
        int max_iterations = 200;
        double eigenvalue_tolerance = 1.0e-8;
        double residual_tolerance = 1.0e-8;
        double initial_eigenvalue = 1.0;
        int print_level = 0;
    } eigenvalue;
    bool automatic_mode = false;
    std::vector<std::string> explicit_eigen_options;
};

struct PseudoSteadyConfig {
    bool enabled=false;
    double residual_tolerance=1.e-8,update_tolerance=1.e-8,balance_tolerance=1.e-6;
    double min_dt=1.e-12,max_dt=1.,growth=1.,shrink=.5;
    int max_retries=10;
};
struct TimeConfig {
    PseudoSteadyConfig pseudo;
    bool enabled = false;
    double initial = 0.0;
    double final = 0.0;
    double dt = 0.0;
    int max_steps = 100000;
    int output_interval = 0;
    int checkpoint_interval = 0;
    std::string checkpoint_directory = "checkpoints";
    std::string restart_from;
};

struct OutputConfig {
    std::string directory = "results";
    std::string metrics = "metrics.json";
    struct FileVisualization {
        bool enabled = false;
        std::string format = "vtk";
        int interval = 0;
        bool high_order = false;
        int levels_of_detail = 1;
    } file_visualization;
};

struct VisualizationConfig {
    bool enabled = false;
    std::string host = "localhost";
    int port = 19916;
};

struct CaseConfig {
    int version = 3;
    std::string device = "cpu";
    std::string device_policy = "exclusive";
    std::vector<int> device_ids;
    std::vector<std::string> modules;
    std::vector<MeshConfig> meshes;
    std::vector<FieldConfig> fields;
    std::vector<MaterialConfig> materials;
    std::vector<MaterialMapConfig> material_maps;
    std::vector<CoefficientConfig> coefficients;
    std::vector<SystemConfig> systems;
    CouplingConfig coupling;
    SolveConfig solve;
    TimeConfig time;
    OutputConfig output;
    VisualizationConfig visualization;
};

} // namespace Nexus
