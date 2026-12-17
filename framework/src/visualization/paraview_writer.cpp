#include "nexus/visualization/paraview_writer.hpp"
#include "nexus/time/transient_system.hpp"

#include <filesystem>
#include <stdexcept>

namespace Nexus {

ParaViewWriter::ParaViewWriter(const OutputConfig::FileVisualization& config,
                               const std::string& output_directory,
                               RuntimeContext& runtime,
                               const MeshRegistry& meshes,
                               FieldRegistry& fields)
    : config_(config), output_directory_(output_directory), runtime_(runtime)
{
    if (!config_.enabled) { return; }
    if (config_.format != "vtk") {
        throw std::runtime_error("file_visualization.format currently supports only vtk");
    }
    if (config_.interval < 0 || config_.levels_of_detail < 1) {
        throw std::runtime_error("file_visualization interval and levels_of_detail must be valid");
    }

    for (const auto& [mesh_name, mesh] : meshes.entries()) {
        collections_.emplace(mesh_name, std::make_unique<mfem::ParaViewDataCollection>(
            mesh_name, mesh.get()));
        auto& collection = *collections_.at(mesh_name);
        collection.SetPrefixPath(output_directory_ + "/");
        collection.SetDataFormat(mfem::VTKFormat::BINARY);
        collection.SetHighOrderOutput(config_.high_order);
        collection.SetLevelsOfDetail(config_.levels_of_detail);
    }
    for (const auto& [field_name, field] : fields.entries()) {
        auto found = collections_.find(field->descriptor().mesh);
        if (found == collections_.end()) {
            throw std::runtime_error("No ParaView collection for field mesh: " +
                                     field->descriptor().mesh);
        }
        found->second->RegisterField(field_name, &field->solution());
    }
}

void ParaViewWriter::writeAcceptedStep(const TimeState& state)
{
    if (!config_.enabled) { return; }
    const bool initial_state = state.accepted_steps == 0;
    if (!initial_state && (config_.interval == 0 ||
                           state.accepted_steps % config_.interval != 0)) {
        return;
    }
    write(state.time, state.accepted_steps);
}

void ParaViewWriter::writeFinal(const TimeState& state)
{
    if (!config_.enabled) { return; }
    write(state.time, state.accepted_steps);
}

void ParaViewWriter::write(double time, int cycle)
{
    if (cycle == last_cycle_) { return; }
    if (runtime_.isRoot()) { std::filesystem::create_directories(output_directory_); }
    runtime_.barrier();
    for (auto& [name, collection] : collections_) {
        const bool parallel = dynamic_cast<mfem::ParMesh*>(collection->GetMesh()) != nullptr;
        bool local_ok = true;
        std::string local_error;
        if (parallel || runtime_.isRoot()) {
            try {
                collection->SetCycle(cycle);
                collection->SetTime(time);
                collection->Save();
                if (collection->Error() != mfem::DataCollection::No_Error) {
                    local_ok = false;
                    local_error = "writer returned error state " +
                                   std::to_string(collection->Error());
                }
            } catch (const std::exception& error) {
                local_ok = false;
                local_error = error.what();
            }
        }
        if (!runtime_.allTrue(local_ok)) {
            throw std::runtime_error("ParaView VTK output failed for collection " + name +
                                     (local_error.empty() ? std::string() : ": " + local_error));
        }
        runtime_.barrier();
    }
    last_cycle_ = cycle;
}

} // namespace Nexus
