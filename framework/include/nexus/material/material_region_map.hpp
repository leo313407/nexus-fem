#pragma once

#include "mfem.hpp"
#include <cstdint>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <mpi.h>
namespace Nexus {
class RegionMaterialMap {
public:
    RegionMaterialMap() = default;
    RegionMaterialMap(const mfem::Mesh& mesh, const std::string& name, const std::vector<std::pair<std::string, std::vector<int>>>& assignments, const std::set<std::string>& material_names, MPI_Comm comm = MPI_COMM_WORLD);
    const std::string& name() const { return name_; }
    const mfem::Mesh* mesh() const { return mesh_; }
    long meshSequence() const { return mesh_sequence_; }
    const std::vector<int>& materialSlots() const { return element_slots_; }
    const std::vector<std::string>& materialNames() const { return slot_names_; }
    int slotForElement(int element) const { return element_slots_.at(static_cast<std::size_t>(element)); }
    std::size_t size() const { return element_slots_.size(); }
    std::uint64_t revision() const { return revision_; }
    std::string fingerprint() const;
private:
    std::string name_;
    const mfem::Mesh* mesh_ = nullptr;
    long mesh_sequence_ = -1;
    std::vector<int> element_slots_;
    std::vector<std::string> slot_names_;
    std::uint64_t revision_ = 1;
};
} // namespace Nexus
