#include "nexus/materiallibrary/materials/uo2/uo2_material.hpp"
#include "nexus/material/material_runtime.hpp"
#include <tuple>
namespace Nexus::MaterialLibrary {
void registerMaterialModels(MaterialRuntime& runtime)
{
    // for 循环中是两个示例材料的创建并注册，仅为示例保存在此处
    for (const auto& item : {std::tuple{"RegressionFuel", 10900.0, 300.0, 3.0}, std::tuple{"RegressionModerator", 1000.0, 4180.0, 0.6}}) {
        MaterialDefinition material; material.model = std::get<0>(item); material.allowed_phases = {"solid", "liquid"};
        material.metadata = {{"source", "deterministic regression fixture; not engineering data"}, {"version", "1"}};
        for (const auto& property : {std::tuple{"mass_density", "kg/m3", std::get<1>(item)}, std::tuple{"specific_heat_capacity", "J/(kg K)", std::get<2>(item)}, std::tuple{"thermal_conductivity", "W/(m K)", std::get<3>(item)}}) {
            PropertyBinding binding; binding.key = {std::get<0>(property), 1}; binding.unit = {std::get<1>(property)};
            binding.provider = {"material_library", "material_library.constant", "1"}; binding.parameters = {{"value", std::get<2>(property)}}; binding.parameter_units = {{"value", binding.unit}};
            material.properties.emplace(binding.key, binding);
        }
        const std::string name = material.model; runtime.registerModel(name, std::move(material));
    }

    // 本文件实际为材料的统一注册入口，ML 提供的材料在此处依次注册
    runtime.registerModel("UO2Example", uo2Material());
}
}
