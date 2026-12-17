#include "nexus/neutronics/multigroup_cross_sections.hpp"

#include "nexus/config/case_config.hpp"
#include "nexus/config/numeric_data.hpp"
#include "nexus/config/numeric_table.hpp"
#include "nexus/config/system_settings.hpp"

#include <algorithm>
#include "nexus/material/material_internal.hpp"
#include "nexus/equation/equation_composition.hpp"
#include <cmath>
#include <stdexcept>

namespace Nexus {
namespace {

std::vector<double> settingData(const SystemConfig& config,
                                const std::string& vector_key,
                                const std::string& file_key)
{
    const auto values = systemVector(config, vector_key);
    const auto file = systemString(config, file_key);
    if (!values.empty() && !file.empty()) {
        throw std::runtime_error(vector_key + " and " + file_key + " are mutually exclusive");
    }
    return file.empty() ? values : loadNumericDataFile(file);
}

int tableIndex(double value, const std::string& name, int limit, int base = 0)
{
    if (!std::isfinite(value) || value < static_cast<double>(base) ||
        std::abs(value - std::round(value)) > 1.0e-12 ||
        value >= static_cast<double>(base + limit)) {
        throw std::runtime_error("Numeric table " + name + " contains an invalid index");
    }
    return static_cast<int>(std::llround(value)) - base;
}

std::string tableColumnName(const SystemConfig& config, const std::string& key,
                            const std::string& fallback)
{
    return systemString(config, key + "_column", fallback);
}

std::string optionalTableColumn(const SystemConfig& config, const NumericTable& table,
                                const std::string& setting, const std::string& fallback)
{
    const auto configured = systemString(config, setting, "");
    if (!configured.empty()) { return configured; }
    return table.hasColumn(fallback) ? fallback : std::string{};
}

std::vector<double> tableProperty(const NumericTable& table, const SystemConfig& config,
                                  const std::string& setting, const std::string& fallback,
                                  int groups, int materials)
{
    const auto column = tableColumnName(config, setting, fallback);
    if (!table.hasColumn(column)) { return {}; }
    const auto values = table.numericColumn(column);
    const auto group_column = optionalTableColumn(
        config, table, "table_group", "group");
    const auto material_column = optionalTableColumn(
        config, table, "table_material", "material");
    const int group_base = systemInteger(config, "table_group_base", 0);
    const int material_base = systemInteger(config, "table_material_base", 0);
    if (material_column.empty()) {
        if (group_column.empty()) {
            if (values.size() != static_cast<std::size_t>(groups) &&
                values.size() != static_cast<std::size_t>(groups) * materials) {
                throw std::runtime_error(column + " table column must contain G or material_count*G values");
            }
            return values;
        }
        const auto groups_in_rows = table.numericColumn(group_column);
        if (groups_in_rows.size() != values.size()) {
            throw std::runtime_error("Numeric table group column has an invalid length");
        }
        std::vector<double> result(static_cast<std::size_t>(groups), 0.0);
        std::vector<bool> seen(static_cast<std::size_t>(groups), false);
        for (std::size_t row = 0; row < values.size(); ++row) {
            const int group = tableIndex(groups_in_rows[row], group_column, groups, group_base);
            if (seen[static_cast<std::size_t>(group)]) {
                throw std::runtime_error("Numeric table contains a duplicate group row");
            }
            result[static_cast<std::size_t>(group)] = values[row];
            seen[static_cast<std::size_t>(group)] = true;
        }
        if (std::find(seen.begin(), seen.end(), false) != seen.end()) {
            throw std::runtime_error("Numeric table does not contain every group row");
        }
        return result;
    }
    const auto materials_in_rows = table.numericColumn(material_column);
    const auto groups_in_rows = group_column.empty()
        ? std::vector<double>{} : table.numericColumn(group_column);
    if (materials_in_rows.size() != values.size() ||
        (!groups_in_rows.empty() && groups_in_rows.size() != values.size())) {
        throw std::runtime_error("Numeric table index columns have an invalid length");
    }
    const std::size_t expected = static_cast<std::size_t>(groups) * materials;
    if (values.size() != expected) {
        throw std::runtime_error(column + " table column must contain material_count*G values when material is given");
    }
    std::vector<double> result(expected, 0.0);
    std::vector<bool> seen(expected, false);
    for (std::size_t row = 0; row < values.size(); ++row) {
        const int material = tableIndex(materials_in_rows[row], material_column, materials,
                                        material_base);
        const int group = groups_in_rows.empty()
            ? static_cast<int>(row % static_cast<std::size_t>(groups))
            : tableIndex(groups_in_rows[row], group_column, groups, group_base);
        const std::size_t index = static_cast<std::size_t>(material) * groups + group;
        if (seen[index]) { throw std::runtime_error("Numeric table contains a duplicate material/group row"); }
        result[index] = values[row];
        seen[index] = true;
    }
    if (std::find(seen.begin(), seen.end(), false) != seen.end()) {
        throw std::runtime_error("Numeric table does not contain every material/group row");
    }
    return result;
}

std::vector<double> tableScattering(const NumericTable& table, const SystemConfig& config,
                                    int groups, int materials)
{
    const auto target_column = optionalTableColumn(
        config, table, "scattering_target", "target");
    const auto source_column = optionalTableColumn(
        config, table, "scattering_source", "source");
    const auto value_column = optionalTableColumn(
        config, table, "scattering_value", "scatter");
    const auto material_column = optionalTableColumn(
        config, table, "scattering_material", "material");
    const int index_base = systemInteger(
        config, "scattering_index_base", systemInteger(config, "table_group_base", 0));
    const int material_base = systemInteger(config, "scattering_material_base", 0);
    const auto row_semantics = systemString(
        config, "scattering_table_rows", "target");
    if (row_semantics != "target" && row_semantics != "source") {
        throw std::runtime_error(
            "scattering_table_rows must be target or source");
    }
    const std::size_t block = static_cast<std::size_t>(groups) * groups;
    std::vector<double> result(block * materials, 0.0);
    if (!target_column.empty() && !source_column.empty() && !value_column.empty()) {
        if (row_semantics != "target") {
            throw std::runtime_error(
                "scattering_table_rows applies only to wide scattering tables");
        }
        const auto targets = table.numericColumn(target_column);
        const auto sources = table.numericColumn(source_column);
        const auto values = table.numericColumn(value_column);
        const auto material_values = material_column.empty()
            ? std::vector<double>{} : table.numericColumn(material_column);
        if (targets.size() != sources.size() || targets.size() != values.size() ||
            (!material_values.empty() && material_values.size() != values.size())) {
            throw std::runtime_error("Scattering table index/value columns have different lengths");
        }
        std::vector<bool> seen(block * materials, false);
        for (std::size_t row = 0; row < values.size(); ++row) {
            const int target = tableIndex(targets[row], target_column, groups, index_base);
            const int source = tableIndex(sources[row], source_column, groups, index_base);
            const int material = material_values.empty()
                ? 0 : tableIndex(material_values[row], material_column, materials, material_base);
            const std::size_t index = static_cast<std::size_t>(material) * block +
                static_cast<std::size_t>(target) * groups + source;
            if (seen[index]) {
                throw std::runtime_error("Scattering table contains a duplicate material/target/source row");
            }
            seen[index] = true;
            result[index] = values[row];
        }
        return result;
    }

    const auto prefix = systemString(config, "scattering_column_prefix", "");
    auto group_column = optionalTableColumn(config, table, "table_group", "group");
    if (group_column.empty() && table.hasColumn("__row__")) { group_column = "__row__"; }
    if (group_column.empty()) {
        throw std::runtime_error("Wide scattering table requires a group column");
    }
    const auto groups_in_rows = table.numericColumn(group_column);
    const auto materials_in_rows = material_column.empty()
        ? std::vector<double>{} : table.numericColumn(material_column);
    if (!materials_in_rows.empty() && materials_in_rows.size() != groups_in_rows.size()) {
        throw std::runtime_error("Wide scattering table material column has an invalid length");
    }
    for (std::size_t row = 0; row < groups_in_rows.size(); ++row) {
        const int row_group = tableIndex(
            groups_in_rows[row], group_column, groups, index_base);
        const int material = materials_in_rows.empty()
            ? 0 : tableIndex(materials_in_rows[row], material_column, materials, material_base);
        for (int column_group = 0; column_group < groups; ++column_group) {
            const auto column = prefix.empty()
                ? std::to_string(column_group + index_base)
                : prefix + std::to_string(column_group);
            if (!table.hasColumn(column)) {
                throw std::runtime_error("Wide scattering table is missing column: " + column);
            }
            const auto values = table.numericColumn(column);
            if (values.size() != groups_in_rows.size()) {
                throw std::runtime_error("Wide scattering table has inconsistent row counts");
            }
            const int target = row_semantics == "target"
                ? row_group : column_group;
            const int source = row_semantics == "target"
                ? column_group : row_group;
            result[static_cast<std::size_t>(material) * block +
                   static_cast<std::size_t>(target) * groups + source] = values[row];
        }
    }
    return result;
}

std::vector<double> expandProperty(const std::vector<double>& input,
                                   int groups, int materials,
                                   const std::string& name)
{
    if (input.empty()) { return {}; }
    const std::size_t per_material = static_cast<std::size_t>(groups);
    const std::size_t expected = per_material * static_cast<std::size_t>(materials);
    if (input.size() == per_material) {
        std::vector<double> result(expected);
        for (int material = 0; material < materials; ++material) {
            std::copy(input.begin(), input.end(),
                      result.begin() + static_cast<std::size_t>(material) * per_material);
        }
        return result;
    }
    if (input.size() != expected) {
        throw std::runtime_error(name + " must contain G or material_count*G values");
    }
    return input;
}

std::vector<double> expandScattering(const std::vector<double>& input,
                                     int groups, int materials)
{
    const std::size_t block = static_cast<std::size_t>(groups) * groups;
    if (input.empty()) { return std::vector<double>(block * materials, 0.0); }
    if (input.size() == block) {
        std::vector<double> result(block * materials);
        for (int material = 0; material < materials; ++material) {
            std::copy(input.begin(), input.end(),
                      result.begin() + static_cast<std::size_t>(material) * block);
        }
        return result;
    }
    if (input.size() != block * static_cast<std::size_t>(materials)) {
        throw std::runtime_error("scattering must contain G*G or material_count*G*G values");
    }
    return input;
}

void requireFiniteNonnegative(const std::vector<double>& values,
                              const std::string& name, bool strictly_positive = false)
{
    for (const double value : values) {
        if (!std::isfinite(value) || (strictly_positive ? value <= 0.0 : value < 0.0)) {
            throw std::runtime_error(name + " contains an invalid value");
        }
    }
}

} // namespace

double MultigroupCrossSections::property(const std::vector<double>& values,
                                         int group, int material) const
{
    return values[static_cast<std::size_t>(material) * groups + group];
}

double MultigroupCrossSections::scatter(int target, int source, int material) const
{
    const auto block = static_cast<std::size_t>(groups) * groups;
    return scattering[static_cast<std::size_t>(material) * block +
                      static_cast<std::size_t>(target) * groups + source];
}

MultigroupCrossSections loadMultigroupCrossSections(const SystemConfig& config,
                                                    const mfem::Mesh& mesh)
{
    const int groups = systemInteger(config, "groups", 2);
    if (groups < 2 || groups > 172) {
        throw std::runtime_error("multigroup diffusion groups must be in [2,172]");
    }

    MultigroupCrossSections result;
    result.groups = groups;
    const auto material_attributes = systemVector(config, "material_attributes");
    int materials = systemInteger(config, "material_count", 1);
    if (materials < 1) { throw std::runtime_error("material_count must be positive"); }
    if (!material_attributes.empty()) {
        const int max_attribute = mesh.attributes.Size() ? mesh.attributes.Max() : 0;
        if (static_cast<int>(material_attributes.size()) != max_attribute) {
            throw std::runtime_error(
                "material_attributes must provide one material id per mesh element attribute");
        }
        for (const double value : material_attributes) {
            if (!std::isfinite(value) || value < 1.0 ||
                std::abs(value - std::round(value)) > 1.0e-12) {
                throw std::runtime_error("material_attributes must contain positive integer ids");
            }
            materials = std::max(materials, static_cast<int>(std::llround(value)));
        }
    }
    result.materials = materials;
    const int max_attribute = mesh.attributes.Size() ? mesh.attributes.Max() : 1;
    result.attribute_material.assign(static_cast<std::size_t>(max_attribute), 0);
    if (!material_attributes.empty()) {
        for (int attribute = 0; attribute < max_attribute; ++attribute) {
            result.attribute_material[static_cast<std::size_t>(attribute)] =
                static_cast<int>(std::llround(material_attributes[static_cast<std::size_t>(attribute)])) - 1;
        }
    }

    const auto cross_sections_table_file = systemString(
        config, "cross_sections_table_file");
    const auto scattering_table_file = systemString(
        config, "scattering_table_file");
    NumericTable cross_sections_table;
    NumericTable scattering_table;
    const bool has_cross_sections_table = !cross_sections_table_file.empty();
    const bool has_scattering_table = !scattering_table_file.empty();
    if (has_cross_sections_table) {
        cross_sections_table = loadNumericTableFile(cross_sections_table_file);
    }
    if (has_scattering_table) {
        scattering_table = loadNumericTableFile(scattering_table_file);
    }
    const auto propertyData = [&](const std::string& name, const std::string& file,
                                  const std::string& column) {
        auto values = settingData(config, name, file);
        const auto configured_column = systemString(config, name + "_column", "");
        if (has_cross_sections_table && !configured_column.empty() &&
            !cross_sections_table.hasColumn(configured_column)) {
            throw std::runtime_error("cross_sections_table_file is missing column: " +
                                     configured_column);
        }
        if (has_cross_sections_table && cross_sections_table.hasColumn(
                tableColumnName(config, name, column))) {
            if (!values.empty()) {
                throw std::runtime_error(name + " cannot be specified both inline/file and in cross_sections_table_file");
            }
            values = tableProperty(cross_sections_table, config, name, column,
                                   groups, materials);
        }
        return values;
    };
    std::vector<double> diffusion = propertyData("diffusion", "diffusion_file", "diff");
    std::vector<double> absorption = propertyData("absorption", "absorption_file", "abs");
    std::vector<double> speed = propertyData("neutron_speed", "neutron_speed_file", "speed");
    std::vector<double> nu_fission = propertyData("nu_fission", "nu_fission_file", "nuf");
    std::vector<double> chi = propertyData("chi", "chi_file", "chi");
    std::vector<double> scattering = settingData(config, "scattering", "scattering_file");
    std::vector<double> table_scattering;
    if (has_scattering_table) {
        table_scattering = tableScattering(scattering_table, config, groups, materials);
    } else if (has_cross_sections_table) {
        table_scattering = tableScattering(cross_sections_table, config, groups, materials);
    }
    if (!table_scattering.empty()) {
        if (!scattering.empty()) {
            throw std::runtime_error(
                "scattering cannot be specified inline/file and in a table");
        }
        scattering = std::move(table_scattering);
    }

    if(diffusion.empty()||absorption.empty()||speed.empty()||nu_fission.empty()||chi.empty())
        throw std::runtime_error("Multigroup material requires explicit diffusion, absorption, neutron_speed, nu_fission and chi data");

    result.diffusion = expandProperty(diffusion, groups, materials, "diffusion");
    result.absorption = expandProperty(absorption, groups, materials, "absorption");
    result.speed = expandProperty(speed, groups, materials, "neutron_speed");
    result.nu_fission = expandProperty(nu_fission, groups, materials, "nu_fission");
    result.chi = expandProperty(chi, groups, materials, "chi");
    result.scattering = expandScattering(scattering, groups, materials);

    requireFiniteNonnegative(result.diffusion, "diffusion", true);
    requireFiniteNonnegative(result.absorption, "absorption");
    requireFiniteNonnegative(result.speed, "neutron_speed", true);
    requireFiniteNonnegative(result.nu_fission, "nu_fission");
    requireFiniteNonnegative(result.chi, "chi");
    // The current diffusion operator treats within-group scattering as part
    // of neither removal nor off-diagonal transfer.  Preserve that contract:
    // accept finite diagonal entries from transport exports (some contain
    // signed self-scattering corrections), then remove them explicitly;
    // inter-group transfer remains non-negative.
    const std::size_t scattering_block = static_cast<std::size_t>(groups) * groups;
    const double scattering_tolerance = systemReal(
        config, "scattering_tolerance", 1.0e-9);
    if (!std::isfinite(scattering_tolerance) || scattering_tolerance < 0.0) {
        throw std::runtime_error("scattering_tolerance must be finite and non-negative");
    }
    for (int material = 0; material < materials; ++material) {
        for (int target = 0; target < groups; ++target) {
            for (int source = 0; source < groups; ++source) {
                const std::size_t index = static_cast<std::size_t>(material) * scattering_block +
                    static_cast<std::size_t>(target) * groups + source;
                const double value = result.scattering[index];
                if (!std::isfinite(value) ||
                    (target != source && value < -scattering_tolerance)) {
                    throw std::runtime_error("scattering contains an invalid value at material=" +
                                             std::to_string(material) + ", target=" +
                                             std::to_string(target) + ", source=" +
                                             std::to_string(source) + ": " +
                                             std::to_string(value));
                }
                if (target == source || value < 0.0) { result.scattering[index] = 0.0; }
            }
        }
    }
    for (int material = 0; material < materials; ++material) {
        double chi_sum = 0.0;
        for (int group = 0; group < groups; ++group) {
            chi_sum += result.property(result.chi, group, material);
        }
        const double chi_tolerance = systemReal(config, "chi_tolerance", 1.0e-10);
        if (!std::isfinite(chi_tolerance) || chi_tolerance <= 0.0) {
            throw std::runtime_error("chi_tolerance must be positive and finite");
        }
        if (chi_sum <= 0.0 || std::abs(chi_sum - 1.0) > chi_tolerance) {
            throw std::runtime_error("chi must sum to one for every material");
        }
        for (int group = 0; group < groups; ++group) {
            result.chi[static_cast<std::size_t>(material) * groups + group] /= chi_sum;
        }
    }
    for (const int material : result.attribute_material) {
        if (material < 0 || material >= materials) {
            throw std::runtime_error("material_attributes references an unknown material");
        }
    }
    ComponentParameters physical{{"groups",double(groups)},{"materials",double(materials)},
        {"diffusion",result.diffusion},{"absorption",result.absorption},{"speed",result.speed},
        {"nu_fission",result.nu_fission},{"chi",result.chi},{"scattering",result.scattering},
        {"regions",std::vector<double>(result.attribute_material.begin(),result.attribute_material.end())}};
    result.identity=detail::hashText(parameterIdentity(physical));
    return result;
}

double MultigroupCrossSections::term(MultigroupMaterialTerm kind, int target,
                                    int source, int material) const
{
    switch (kind) {
    case MultigroupMaterialTerm::Diffusion:
        return property(diffusion, target, material);
    case MultigroupMaterialTerm::Scattering:
        return scatter(target, source, material);
    case MultigroupMaterialTerm::Fission:
        return property(chi, target, material) * property(nu_fission, source, material);
    case MultigroupMaterialTerm::Removal: {
        double value = property(absorption, target, material);
        for (int destination = 0; destination < groups; ++destination) {
            if (destination != target) { value += scatter(destination, target, material); }
        }
        return value;
    }
    case MultigroupMaterialTerm::InverseSpeed:
        return 1.0 / property(speed, target, material);
    }
    throw std::logic_error("Unknown multigroup material term");
}

} // namespace Nexus
