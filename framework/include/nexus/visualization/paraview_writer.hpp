#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"

#include <map>
#include <memory>

namespace Nexus {

struct TimeState;

/// Optional platform-level writer for ParaView-compatible VTK XML output.
class ParaViewWriter {
public:
    ParaViewWriter(const OutputConfig::FileVisualization& config,
                   const std::string& output_directory,
                   RuntimeContext& runtime,
                   const MeshRegistry& meshes,
                   FieldRegistry& fields);

    bool enabled() const { return config_.enabled; }
    void writeAcceptedStep(const TimeState& state);
    void writeFinal(const TimeState& state);

private:
    void write(double time, int cycle);

    OutputConfig::FileVisualization config_;
    std::string output_directory_;
    RuntimeContext& runtime_;
    std::map<std::string, std::unique_ptr<mfem::ParaViewDataCollection>> collections_;
    int last_cycle_ = -1;
};

} // namespace Nexus
