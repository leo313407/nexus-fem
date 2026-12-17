#pragma once

#include "nexus/config/case_config.hpp"
#include "mfem.hpp"

#include <map>
#include <memory>
#include <string>

namespace Nexus {

class MeshRegistry {
public:
    void create(const MeshConfig& config, MPI_Comm communicator = MPI_COMM_WORLD);
    mfem::Mesh& get(const std::string& name) const;
    const MeshConfig& descriptor(const std::string& name) const;
    bool sameTopology(const std::string& first, const std::string& second) const;
    bool isParallel(const std::string& name) const;
    const std::map<std::string, std::unique_ptr<mfem::Mesh>>& entries() const { return meshes_; }

private:
    std::map<std::string, std::unique_ptr<mfem::Mesh>> meshes_;
    std::map<std::string, MeshConfig> descriptors_;
};

} // namespace Nexus
