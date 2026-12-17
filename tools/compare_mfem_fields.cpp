#include "nexus/diagnostics/domain_integral.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct FieldSummary {
    std::string name;
    int dofs = 0;
    double cpu_mean = 0.0;
    double gpu_mean = 0.0;
    double mean_difference = 0.0;
    double mean_absolute_difference = 0.0;
    double discrete_rms_difference = 0.0;
    double maximum_absolute_difference = 0.0;
    double physical_l2_difference = 0.0;
    double relative_physical_l2_difference = 0.0;
    double absolute_p50 = 0.0;
    double absolute_p90 = 0.0;
    double absolute_p99 = 0.0;
    double absolute_p999 = 0.0;
};

double quantile(const std::vector<double>& sorted, double probability)
{
    if (sorted.empty()) { return 0.0; }
    const double position = probability * static_cast<double>(sorted.size() - 1);
    const auto lower = static_cast<std::size_t>(std::floor(position));
    const auto upper = static_cast<std::size_t>(std::ceil(position));
    const double fraction = position - static_cast<double>(lower);
    return sorted[lower] * (1.0 - fraction) + sorted[upper] * fraction;
}

void writeSignedHistogram(const std::filesystem::path& path,
                          const mfem::GridFunction& difference)
{
    constexpr int bin_count = 41;
    double maximum = 0.0;
    for (int i = 0; i < difference.Size(); ++i) {
        maximum = std::max(maximum, std::abs(difference[i]));
    }
    std::vector<std::size_t> counts(bin_count, 0);
    if (maximum == 0.0) {
        counts[bin_count / 2] = static_cast<std::size_t>(difference.Size());
    } else {
        for (int i = 0; i < difference.Size(); ++i) {
            const double normalized = (difference[i] + maximum) / (2.0 * maximum);
            const int index = std::clamp(
                static_cast<int>(normalized * bin_count), 0, bin_count - 1);
            counts[static_cast<std::size_t>(index)]++;
        }
    }
    std::ofstream output(path);
    output << "lower,upper,count,fraction\n" << std::setprecision(17);
    for (int bin = 0; bin < bin_count; ++bin) {
        const double lower = maximum == 0.0 ? 0.0 :
            -maximum + 2.0 * maximum * static_cast<double>(bin) / bin_count;
        const double upper = maximum == 0.0 ? 0.0 :
            -maximum + 2.0 * maximum * static_cast<double>(bin + 1) / bin_count;
        output << lower << ',' << upper << ',' << counts[static_cast<std::size_t>(bin)]
               << ',' << static_cast<double>(counts[static_cast<std::size_t>(bin)]) /
                    difference.Size() << '\n';
    }
}

void writeAbsoluteHistogram(const std::filesystem::path& path,
                            const std::vector<double>& absolute_difference)
{
    constexpr int bin_count = 40;
    std::size_t zero_count = 0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = 0.0;
    for (const double value : absolute_difference) {
        if (value == 0.0) { ++zero_count; }
        else { minimum = std::min(minimum, value); }
        maximum = std::max(maximum, value);
    }
    std::vector<std::size_t> counts(bin_count, 0);
    if (maximum > 0.0) {
        const double log_minimum = std::log10(minimum);
        const double log_maximum = std::log10(maximum);
        const double width = std::max(log_maximum - log_minimum, 1.0e-15);
        for (const double value : absolute_difference) {
            if (value == 0.0) { continue; }
            const int index = std::clamp(
                static_cast<int>((std::log10(value) - log_minimum) / width * bin_count),
                0, bin_count - 1);
            counts[static_cast<std::size_t>(index)]++;
        }
    }
    std::ofstream output(path);
    output << "lower,upper,count,fraction\n" << std::setprecision(17);
    output << "0,0," << zero_count << ','
           << static_cast<double>(zero_count) / absolute_difference.size() << '\n';
    if (maximum == 0.0) { return; }
    const double log_minimum = std::log10(minimum);
    const double log_maximum = std::log10(maximum);
    const double width = std::max(log_maximum - log_minimum, 1.0e-15);
    for (int bin = 0; bin < bin_count; ++bin) {
        const double lower = std::pow(10.0, log_minimum + width * bin / bin_count);
        const double upper = std::pow(10.0, log_minimum + width * (bin + 1) / bin_count);
        output << lower << ',' << upper << ',' << counts[static_cast<std::size_t>(bin)]
               << ',' << static_cast<double>(counts[static_cast<std::size_t>(bin)]) /
                    absolute_difference.size() << '\n';
    }
}

FieldSummary compareField(const std::filesystem::path& cpu_directory,
                          const std::filesystem::path& gpu_directory,
                          const std::filesystem::path& output_directory,
                          const std::string& name)
{
    const auto mesh_path = cpu_directory / (name + ".rank000000.mesh");
    std::ifstream mesh_input(mesh_path);
    if (!mesh_input) { throw std::runtime_error("Cannot read mesh: " + mesh_path.string()); }
    mfem::Mesh mesh(mesh_input, 1, 1);

    const auto cpu_path = cpu_directory / (name + ".rank000000.gf");
    const auto gpu_path = gpu_directory / (name + ".rank000000.gf");
    std::ifstream cpu_input(cpu_path), gpu_input(gpu_path);
    if (!cpu_input || !gpu_input) {
        throw std::runtime_error("Cannot read CPU/GPU field pair for " + name);
    }
    mfem::GridFunction cpu(&mesh, cpu_input);
    mfem::GridFunction gpu(&mesh, gpu_input);
    if (cpu.Size() != gpu.Size()) {
        throw std::runtime_error("CPU/GPU field sizes differ for " + name);
    }

    mfem::GridFunction difference(cpu.FESpace());
    difference = gpu;
    difference -= cpu;
    std::vector<double> absolute_difference(static_cast<std::size_t>(difference.Size()));
    double sum_absolute = 0.0;
    double sum_square = 0.0;
    double maximum_absolute = 0.0;
    for (int i = 0; i < difference.Size(); ++i) {
        const double value = std::abs(difference[i]);
        absolute_difference[static_cast<std::size_t>(i)] = value;
        sum_absolute += value;
        sum_square += value * value;
        maximum_absolute = std::max(maximum_absolute, value);
    }
    std::sort(absolute_difference.begin(), absolute_difference.end());

    mfem::ConstantCoefficient zero(0.0);
    const double physical_l2 = difference.ComputeL2Error(zero);
    const double cpu_l2 = cpu.ComputeL2Error(zero);
    const double volume = Nexus::domainVolume(*cpu.FESpace());
    FieldSummary summary;
    summary.name = name;
    summary.dofs = difference.Size();
    summary.cpu_mean = Nexus::domainIntegral(cpu) / volume;
    summary.gpu_mean = Nexus::domainIntegral(gpu) / volume;
    summary.mean_difference = Nexus::domainIntegral(difference) / volume;
    summary.mean_absolute_difference = sum_absolute / difference.Size();
    summary.discrete_rms_difference = std::sqrt(sum_square / difference.Size());
    summary.maximum_absolute_difference = maximum_absolute;
    summary.physical_l2_difference = physical_l2;
    summary.relative_physical_l2_difference = cpu_l2 > 0.0 ? physical_l2 / cpu_l2 : 0.0;
    summary.absolute_p50 = quantile(absolute_difference, 0.5);
    summary.absolute_p90 = quantile(absolute_difference, 0.9);
    summary.absolute_p99 = quantile(absolute_difference, 0.99);
    summary.absolute_p999 = quantile(absolute_difference, 0.999);

    std::ofstream difference_output(output_directory / ("difference_" + name + ".gf"));
    difference.Save(difference_output);
    writeSignedHistogram(output_directory / ("signed_histogram_" + name + ".csv"),
                         difference);
    writeAbsoluteHistogram(output_directory / ("absolute_histogram_" + name + ".csv"),
                           absolute_difference);
    return summary;
}

} // namespace

int main(int argc, char* argv[])
{
    if (argc != 4) {
        std::cerr << "Usage: nexus_compare_fields CPU_OUTPUT GPU_OUTPUT COMPARISON_OUTPUT\n";
        return 2;
    }
    try {
        const std::filesystem::path cpu_directory(argv[1]);
        const std::filesystem::path gpu_directory(argv[2]);
        const std::filesystem::path output_directory(argv[3]);
        std::filesystem::create_directories(output_directory);
        std::vector<FieldSummary> summaries;
        summaries.push_back(compareField(
            cpu_directory, gpu_directory, output_directory, "flux_fast"));
        summaries.push_back(compareField(
            cpu_directory, gpu_directory, output_directory, "flux_thermal"));

        std::ofstream output(output_directory / "summary.csv");
        output << "field,dofs,cpu_mean,gpu_mean,mean_difference,mean_absolute_difference,"
                  "discrete_rms_difference,maximum_absolute_difference,physical_l2_difference,"
                  "relative_physical_l2_difference,absolute_p50,absolute_p90,absolute_p99,"
                  "absolute_p999\n" << std::setprecision(17);
        for (const auto& value : summaries) {
            output << value.name << ',' << value.dofs << ',' << value.cpu_mean << ','
                   << value.gpu_mean << ',' << value.mean_difference << ','
                   << value.mean_absolute_difference << ',' << value.discrete_rms_difference << ','
                   << value.maximum_absolute_difference << ',' << value.physical_l2_difference << ','
                   << value.relative_physical_l2_difference << ',' << value.absolute_p50 << ','
                   << value.absolute_p90 << ',' << value.absolute_p99 << ','
                   << value.absolute_p999 << '\n';
        }
        std::filesystem::copy_file(
            cpu_directory / "flux_fast.rank000000.mesh", output_directory / "difference.mesh",
            std::filesystem::copy_options::overwrite_existing);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Field comparison failed: " << error.what() << '\n';
        return 1;
    }
}
