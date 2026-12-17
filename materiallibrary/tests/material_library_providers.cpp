#include "nexus/material/scalar_material_response.hpp"
#include <unistd.h>
#include "nexus/materiallibrary/providers/constant_provider.hpp"
#include "nexus/materiallibrary/providers/analytic_provider.hpp"
#include "nexus/materiallibrary/providers/table_provider.hpp"
#include "nexus/material/material.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace {
using Nexus::MaterialLibrary::table2DProvider;
using Nexus::MaterialLibrary::constantProvider;
using Nexus::MaterialLibrary::quadraticProvider;
using Nexus::PropertyBinding;
using Nexus::StateKey;

void check(bool condition, const std::string& message)
{
    if (!condition) throw std::runtime_error(message);
}

PropertyBinding tableBinding(const std::filesystem::path& path)
{
    PropertyBinding binding;
    binding.key = {"thermal_conductivity", 1};
    binding.unit = {"W/(m K)"};
    binding.string_parameters = {
        {"file", path.string()}, {"table_type", "long"}, {"pressure_column", "p"},
        {"temperature_column", "T"}, {"value_column", "k"},
        {"extrapolation", "error"}};
    return binding;
}

void checkTable(const std::filesystem::path& path)
{
    auto provider = table2DProvider();
    auto binding = tableBinding(path);
    provider->validateBinding(binding);
    const std::map<StateKey, double> states{{{"pressure", 1}, 500000.0},
                                             {{"temperature", 1}, 750.0}};
    // k = p/(1e6) + T/(1000), so the centre of the four-node rectangle is 1.25.
    check(std::abs(provider->evaluate(states, binding) - 1.25) < 1.0e-12,
          "2D table interpolation mismatch for " + path.string());

    auto response=provider->scalarResponse(binding);
    mfem::Array<int> attributes(1);attributes=1;
    mfem::Vector x(2),dx(2),y;x[0]=500000.;x[1]=750.;
    response->data().response->evaluate(x,nullptr,1,1,attributes,1,y);
    check(std::abs(y.HostRead()[0]-1.25)<1e-12,"Native table value differs from independent affine formula");
    for(const auto& direction: {std::pair{100000.,0.},std::pair{0.,20.},std::pair{100000.,20.}}){
        auto* direction_data=dx.HostWrite();direction_data[0]=direction.first;direction_data[1]=direction.second;
        response->data().response->evaluate(x,&dx,1,1,attributes,1,y);
        check(std::abs(y.HostRead()[0]-(direction.first/1e6+direction.second/1000.))<1e-12,"Table pressure/temperature/joint analytic direction");
    }
    auto clamp = binding;
    clamp.string_parameters["extrapolation"] = "clamp";
    auto outside = states;
    outside.at({"pressure", 1}) = 2000000.0;
    check(std::abs(provider->evaluate(outside, clamp) - 1.75) < 1.0e-12,
          "2D table clamp mismatch for " + path.string());
    auto frozen=provider->scalarResponse(clamp);x.HostReadWrite()[0]=2000000.;dx.HostWrite()[0]=100000.;dx.HostReadWrite()[1]=20.;
    frozen->data().response->evaluate(x,&dx,1,1,attributes,1,y);
    check(std::abs(y.HostRead()[0]-.02)<1e-12,"Clamp must freeze only the clipped pressure direction");

}
} // namespace

int main(int argc,char** argv)
{
    try {
        Nexus::RuntimeContext runtime(argc,argv,argc>1?argv[1]:"cpu","round_robin_shared");
        const auto root = std::filesystem::temp_directory_path() / ("nexus-material-library-providers-"+std::to_string(getpid()));
        std::filesystem::remove_all(root);
        std::filesystem::create_directories(root);

        const std::string csv =
            "p,T,k\n"
            "0,500,0.5\n0,1000,1.0\n1000000,500,1.5\n1000000,1000,2.0\n";
        const std::string txt =
            "p T k\n"
            "0 500 0.5\n0 1000 1.0\n1000000 500 1.5\n1000000 1000 2.0\n";
        const std::string yaml =
            "headers: [p, T, k]\n"
            "rows:\n"
            "  - [0, 500, 0.5]\n"
            "  - [0, 1000, 1.0]\n"
            "  - [1000000, 500, 1.5]\n"
            "  - [1000000, 1000, 2.0]\n";
        const std::string grid =
            "T/p,0,1000000\n"
            "500,0.5,1.5\n"
            "1000,1.0,2.0\n";
        const std::string yaml_grid =
            "pressure: [0, 1000000]\n"
            "temperature: [500, 1000]\n"
            "values:\n"
            "  - [0.5, 1.5]\n"
            "  - [1.0, 2.0]\n";
        for (const auto& [name, content] : {std::pair{"table.csv", csv},
                                             std::pair{"table.txt", txt},
                                             std::pair{"table.yaml", yaml}}) {
            std::ofstream(root / name) << content;
            checkTable(root / name);
        }
        std::ofstream(root / "grid.csv") << grid;
        auto grid_binding = tableBinding(root / "grid.csv");
        grid_binding.string_parameters["table_type"] = "grid";
        grid_binding.string_parameters.erase("pressure_column");
        grid_binding.string_parameters.erase("temperature_column");
        grid_binding.string_parameters.erase("value_column");
        auto grid_provider = table2DProvider(); grid_provider->validateBinding(grid_binding);
        const std::map<StateKey, double> grid_states{{{"pressure", 1}, 500000.0}, {{"temperature", 1}, 750.0}};
        check(std::abs(grid_provider->evaluate(grid_states, grid_binding) - 1.25) < 1.0e-12, "grid table interpolation mismatch");
        std::ofstream(root / "grid.yaml") << yaml_grid;
        auto yaml_binding = tableBinding(root / "grid.yaml");
        yaml_binding.string_parameters["table_type"] = "yaml_grid";
        yaml_binding.string_parameters.erase("pressure_column");
        yaml_binding.string_parameters.erase("temperature_column");
        yaml_binding.string_parameters.erase("value_column");
        auto yaml_provider = table2DProvider(); yaml_provider->validateBinding(yaml_binding);
        check(std::abs(yaml_provider->evaluate(grid_states, yaml_binding) - 1.25) < 1.0e-12, "yaml grid interpolation mismatch");

        PropertyBinding constant;
        constant.key = {"mass_density", 1};
        constant.unit = {"kg/m3"};
        constant.parameters = {{"value", 10970.0}};
        auto c = constantProvider();
        c->validateBinding(constant);
        check(std::abs(c->evaluate(0.0, constant) - 10970.0) < 1.0e-12,
              "constant provider mismatch");

        PropertyBinding quadratic;
        quadratic.key = {"specific_heat_capacity", 1};
        quadratic.unit = {"J/(kg K)"};
        quadratic.parameters = {{"a0", 330.0}, {"a1", 0.2}, {"a2", 1.0e-4},
                                {"reference_temperature", 900.0}};
        auto q = quadraticProvider();
        q->validateBinding(quadratic);
        check(std::abs(q->evaluate(1000.0, quadratic) - 351.0) < 1.0e-12,
              "quadratic provider mismatch");

        std::filesystem::remove_all(root);
        std::cout << "material_library_providers ok\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
