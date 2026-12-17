#include "nexus/coefficient/native_scalar_traits.hpp"
#include "nexus/diagnostics/observation_components.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <set>
#include <sstream>
namespace Nexus {
namespace {
struct History {
    std::vector<std::pair<std::string, std::string>> columns;
    std::vector<std::vector<double>> rows;
    double tolerance = 1e-13;
};
std::string trimmed(std::string value) {
    const auto first = value.find_first_not_of(" \t\n");
    if (first == std::string::npos)
        return {};
    return value.substr(first, value.find_last_not_of(" \t\n") - first + 1);
}
} // namespace
void registerPlatformObservations(ComponentRegistry &registry) {
    ContributionDescriptor history;
    history.description = "Accepted scalar observations with transactional history and CSV output";
    history.parameters.required("columns", ComponentParameterKind::String)
        .optional("filename", ComponentParameterKind::String, std::string{})
        .optional("time_tolerance", ComponentParameterKind::Scalar, 1e-13);
    registry.registerContribution(
        "history",
        [](const KernelConfig &k, const ContributionContext &c) {
            if (c.role != "ordinary")
                throw std::runtime_error(
                    "History must observe the ordinary equation acceptance boundary");
            auto data = std::make_shared<History>();
            data->tolerance = contributionReal(k, "time_tolerance");
            if (!std::isfinite(data->tolerance) || data->tolerance < 0)
                throw std::runtime_error("Invalid history time tolerance");
            std::istringstream text(contributionString(k, "columns"));
            std::string token;
            std::set<std::string> headers;
            while (std::getline(text, token, ',')) {
                const auto colon = token.find(':');
                const auto name = trimmed(token.substr(0, colon)),
                           header =
                               colon == std::string::npos ? name : trimmed(token.substr(colon + 1));
                if (name.empty() || header.empty() || !headers.insert(header).second)
                    throw std::runtime_error("History requires unique nonempty column headers");
                data->columns.push_back({name, header});
            }
            if (data->columns.empty())
                throw std::runtime_error("History requires observation columns");
            auto filename = contributionString(k, "filename");
            if (filename.empty())
                filename = memberIdentity(k.name) + ".csv";
            if (std::filesystem::path(filename).filename() != filename)
                throw std::runtime_error("History filename must not contain directories");
            EquationPiece p;
            p.owner = data;
            p.checkpoint = [data] {
                auto rows = data->rows;
                return stateSnapshot([data, rows] { data->rows = rows; });
            };
            p.observe = [data](double time, const std::map<std::string, double> &values) {
                std::vector<double> row{time};
                for (const auto &column : data->columns) {
                    auto value = values.find(column.first);
                    if (value == values.end())
                        throw std::runtime_error("Unknown accepted history observation: " +
                                                 column.first);
                    if (!std::isfinite(value->second))
                        throw std::runtime_error("Non-finite accepted history observation: " +
                                                 column.first);
                    row.push_back(value->second);
                }
                if (!data->rows.empty() &&
                    std::abs(data->rows.back().front() - time) < data->tolerance)
                    data->rows.back() = std::move(row);
                else
                    data->rows.push_back(std::move(row));
            };
            const bool root = c.runtime.isRoot();
            p.write = [data, filename, root](const std::filesystem::path &component_directory) {
                if (!root)
                    return;
                const auto directory = component_directory.parent_path();
                std::filesystem::create_directories(directory);
                std::ofstream out(directory / filename);
                out << "time";
                for (const auto &column : data->columns)
                    out << ',' << column.second;
                out << '\n' << std::setprecision(17);
                for (const auto &row : data->rows) {
                    for (std::size_t i = 0; i < row.size(); ++i) {
                        if (i)
                            out << ',';
                        out << row[i];
                    }
                    out << '\n';
                }
                if (!out)
                    throw std::runtime_error("Cannot write accepted history: " + filename);
            };
            return p;
        },
        history);
    ContributionDescriptor probe;
    declareObservationParameters(probe);
    probe.description = "Native scalar coefficient value or time observation";
    probe.parameters.optional("attribute", ComponentParameterKind::Scalar, 1.)
        .optional("time", ComponentParameterKind::Boolean, false)
        .optional("expression", ComponentParameterKind::String, std::string{})
        .optional("regional_time", ComponentParameterKind::String, std::string{});
    registry.registerContribution(
        "coefficient_value",
        [](const KernelConfig &k, const ContributionContext &c) {
            std::string field = k.test_field;
            if (field.empty()) {
                if (c.system.equation.fields.size() != 1)
                    throw std::runtime_error("Coefficient observation requires test_field");
                field = c.system.equation.fields.front();
            }
            auto value = contributionCoefficient(k, c, field);
            const int attribute = static_cast<int>(contributionReal(k, "attribute"));
            if (attribute < 1 || attribute != contributionReal(k, "attribute"))
                throw std::runtime_error(
                    "Coefficient observation attribute must be a positive integer");
            const bool time = std::get<bool>(k.parameters.at("time"));
            auto *regional = nativeRegionalConstant(value.get());
            // This explicit factory constructs the platform's final time-only
            // regional adapter. Its table is refreshed by SetTime. This does
            // not grant it the invariant capability required by static integrals.
            if (!regional && !contributionString(k, "regional_time").empty())
                regional = dynamic_cast<mfem::PWConstCoefficient *>(value.get());
            if (!time && !nativeConstant(value.get()) && !regional)
                throw std::runtime_error("Coefficient value observation requires a native constant "
                                         "or attribute coefficient");
            if (regional)
                if (attribute > regional->GetNConst())
                    throw std::runtime_error(
                        "Coefficient observation attribute is outside its data");
            EquationPiece p;
            p.owner = value;
            p.prepare = [value](double t) { value->SetTime(t); };
            p.checkpoint = [value] {
                const double t = value->GetTime();
                return stateSnapshot([value, t] { value->SetTime(t); });
            };
            p.diagnostics = [value, regional, attribute, time](const FieldRegistry &) {
                double result = value->GetTime();
                if (!time) {
                    if (auto *constant = nativeConstant(value.get()))
                        result = constant->constant;
                    else
                        result = (*regional)(attribute);
                }
                return std::map<std::string, double>{{"", result}};
            };
            return scheduleObservation(std::move(p), k);
        },
        probe);
}
} // namespace Nexus
