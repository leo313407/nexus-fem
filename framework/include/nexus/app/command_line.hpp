#pragma once

#include "nexus/config/case_config.hpp"

#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace Nexus {

class CommandLine {
public:
    static CommandLine parse(int argc, char* argv[]);
    void apply(CaseConfig& config) const;

    const std::string& casePath() const { return case_path_; }
    bool inspect() const { return inspect_; }
    bool help() const { return help_; }
    bool version() const { return version_; }
    static const char* usage();

private:
    using NamedString = std::pair<std::string, std::string>;
    using NamedInt = std::pair<std::string, int>;

    std::string case_path_;
    std::optional<std::string> device_;
    std::optional<std::string> device_policy_;
    std::optional<std::vector<int>> device_ids_;
    std::optional<bool> partial_assembly_;
    std::optional<bool> visualization_;
    std::optional<bool> file_visualization_;
    std::optional<double> dt_;
    std::optional<double> final_time_;
    std::optional<int> max_steps_;
    std::vector<NamedString> execution_, parameters_;
    std::optional<std::string> output_;
    std::optional<std::string> metrics_;
    std::vector<NamedString> meshes_;
    std::vector<NamedInt> orders_;
    std::vector<NamedInt> refinements_;
    bool inspect_ = false;
    bool help_ = false;
    bool version_ = false;
};

} // namespace Nexus
