#include "nexus/material/material_region_map.hpp"
#include "nexus/material/material_internal.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <mpi.h>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace Nexus {

RegionMaterialMap::RegionMaterialMap(
    const mfem::Mesh& mesh, const std::string& name,
    const std::vector<std::pair<std::string, std::vector<int>>>& assignments,
    const std::set<std::string>& material_names, MPI_Comm comm)
    : name_(name), mesh_(&mesh), mesh_sequence_(mesh.GetSequence())
{
    // Never throw a rank-local validation error before the matching collective.
    // In particular a missing local attribute used to strand the other ranks.
    std::string error;
    std::map<int, std::string> by_attribute;
    if (name.empty()) error = "Material map name is required";
    for (const auto& assignment : assignments) {
        if (!material_names.count(assignment.first)) error = "Material map references unknown material: " + assignment.first;
        if (assignment.second.empty()) error = "Material map assignment has no attributes";
        for (int attribute : assignment.second) {
            if (attribute <= 0) error = "Material map attributes must be positive";
            if (!by_attribute.emplace(attribute, assignment.first).second)
                error = "Duplicate material map attribute: " + std::to_string(attribute);
        }
    }
    std::set<int> local_attributes;
    for (int e = 0; e < mesh.GetNE(); ++e) local_attributes.insert(mesh.GetAttribute(e));
    std::vector<int> local(local_attributes.begin(), local_attributes.end());
    int size = 1;
    MPI_Comm_size(comm, &size);
    int count = static_cast<int>(local.size());
    std::vector<int> counts(size), offsets(size);
    MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
    int total = 0;
    for (int r = 0; r < size; ++r) { offsets[r] = total; total += counts[r]; }
    std::vector<int> all(total);
    MPI_Allgatherv(local.data(), count, MPI_INT, all.data(), counts.data(), offsets.data(), MPI_INT, comm);
    const std::set<int> global_attributes(all.begin(), all.end());
    for (const auto& [attribute, material] : by_attribute) {
        if (!global_attributes.count(attribute)) error = "Material map attribute is globally absent from volume mesh: " + std::to_string(attribute);
    }
    std::map<std::string, int> slots;
    for (int e = 0; e < mesh.GetNE(); ++e) {
        const auto found = by_attribute.find(mesh.GetAttribute(e));
        if (found == by_attribute.end()) {
            error = "Material map leaves element attribute uncovered: " + std::to_string(mesh.GetAttribute(e));
            continue;
        }
        if (!slots.count(found->second)) {
            slots.emplace(found->second, static_cast<int>(slot_names_.size()));
            slot_names_.push_back(found->second);
        }
        element_slots_.push_back(slots.at(found->second));
    }
    int local_error = !error.empty(), global_error = 0;
    MPI_Allreduce(&local_error, &global_error, 1, MPI_INT, MPI_MAX, comm);
    if (global_error) throw std::runtime_error("Collective material map validation failed: " +
        (error.empty() ? std::string("invalid map on another rank") : error));
}

std::string RegionMaterialMap::fingerprint() const
{
    std::ostringstream output;
    output << name_ << ':' << revision_ << ':';
    for (const auto slot : element_slots_) output << slot << ',';
    for (const auto& name : slot_names_) output << name << ',';
    return detail::hashText(output.str());
}

} // namespace Nexus
