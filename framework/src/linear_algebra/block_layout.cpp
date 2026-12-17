#include "nexus/linear_algebra/block_layout.hpp"

#include "nexus/field/field_registry.hpp"

#include <stdexcept>
#include <set>

namespace Nexus {

BlockLayout::BlockLayout(const std::vector<Field*>& fields, bool local_algebra)
    : local_offsets_(static_cast<int>(fields.size()) + 1),
      true_offsets_(static_cast<int>(fields.size()) + 1), local_algebra_(local_algebra)
{
    if (fields.empty()) { throw std::runtime_error("BlockLayout requires at least one field"); }
    if (local_algebra && fields.front()->isParallel()) throw std::runtime_error("Local algebra layout is restricted to serial discrete formulations");
    local_offsets_[0] = 0;
    true_offsets_[0] = 0;
    std::set<std::string> names;
    for (int i = 0; i < static_cast<int>(fields.size()); ++i) {
        if (!fields[i]) { throw std::runtime_error("BlockLayout received a null field"); }
        if (!names.insert(fields[i]->descriptor().name).second) {
            throw std::runtime_error("BlockLayout field is duplicated: " + fields[i]->descriptor().name);
        }
        if (i == 0) { parallel_ = fields[i]->isParallel(); }
        if (fields[i]->isParallel() != parallel_) {
            throw std::runtime_error("BlockLayout cannot mix serial and parallel fields");
        }
        field_names_.push_back(fields[i]->descriptor().name);
        local_offsets_[i + 1] = fields[i]->space().GetVSize();
        true_offsets_[i + 1] = fields[i]->space().GetTrueVSize();
    }
    local_offsets_.PartialSum();
    true_offsets_.PartialSum();
}

int BlockLayout::index(const std::string& field_name) const
{
    for (int i = 0; i < static_cast<int>(field_names_.size()); ++i) {
        if (field_names_[i] == field_name) { return i; }
    }
    throw std::runtime_error("BlockLayout references unknown field: " + field_name);
}

} // namespace Nexus
