#pragma once

#include "mfem.hpp"

#include <string>
#include <vector>

namespace Nexus {

class Field;

class BlockLayout {
public:
    explicit BlockLayout(const std::vector<Field*>& fields, bool local_algebra = false);

    const mfem::Array<int>& localOffsets() const { return local_offsets_; }
    const mfem::Array<int>& trueOffsets() const { return true_offsets_; }
    const mfem::Array<int>& algebraOffsets() const { return local_algebra_ ? local_offsets_ : true_offsets_; }
    bool localAlgebra() const { return local_algebra_; }
    const std::vector<std::string>& fieldNames() const { return field_names_; }
    int blocks() const { return static_cast<int>(field_names_.size()); }
    int index(const std::string& field_name) const;
    bool parallel() const { return parallel_; }

private:
    mfem::Array<int> local_offsets_;
    mfem::Array<int> true_offsets_;
    std::vector<std::string> field_names_;
    bool parallel_ = false;
    bool local_algebra_ = false;
};

} // namespace Nexus
