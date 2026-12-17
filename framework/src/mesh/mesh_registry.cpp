#include "nexus/mesh/mesh_registry.hpp"

#include <stdexcept>

namespace Nexus {

void MeshRegistry::create(const MeshConfig& config, MPI_Comm communicator)
{
    if (meshes_.count(config.name)) { throw std::runtime_error("Duplicate mesh: " + config.name); }
    std::unique_ptr<mfem::Mesh> serial;
    if (!config.file.empty()) {
        serial = std::make_unique<mfem::Mesh>(config.file.c_str(), 1, 1);
    } else {
        serial = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian2D(
            config.nx, config.ny, mfem::Element::QUADRILATERAL, true, config.lx, config.ly));
    }
    for (int level = 0; level < config.refinement_steps; ++level) { serial->UniformRefinement(); }
    std::unique_ptr<mfem::Mesh> mesh;
    if (config.parallel) { mesh = std::make_unique<mfem::ParMesh>(communicator, *serial); }
    else { mesh = std::move(serial); }
    descriptors_.emplace(config.name, config);
    meshes_.emplace(config.name, std::move(mesh));
}

bool MeshRegistry::isParallel(const std::string& name) const
{
    return dynamic_cast<mfem::ParMesh*>(&get(name)) != nullptr;
}

mfem::Mesh& MeshRegistry::get(const std::string& name) const
{
    const auto found = meshes_.find(name);
    if (found == meshes_.end()) { throw std::runtime_error("Unknown mesh: " + name); }
    return *found->second;
}

const MeshConfig& MeshRegistry::descriptor(const std::string& name) const
{
    const auto found = descriptors_.find(name);
    if (found == descriptors_.end()) { throw std::runtime_error("Unknown mesh descriptor: " + name); }
    return found->second;
}

bool MeshRegistry::sameTopology(const std::string& first, const std::string& second) const
{
    const auto& a = descriptor(first);
    const auto& b = descriptor(second);
    if (!a.file.empty() || !b.file.empty()) {
        return a.file == b.file && a.refinement_steps == b.refinement_steps &&
               get(first).GetNE() == get(second).GetNE();
    }
    return a.nx == b.nx && a.ny == b.ny && a.refinement_steps == b.refinement_steps &&
           a.lx == b.lx && a.ly == b.ly && get(first).GetNE() == get(second).GetNE();
}

} // namespace Nexus
