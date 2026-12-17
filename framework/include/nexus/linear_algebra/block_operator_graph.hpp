#pragma once

#include "nexus/config/case_config.hpp"
#include "nexus/linear_algebra/block_layout.hpp"
#include "mfem.hpp"

#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace Nexus {

class ComponentRegistry;
class Field;

struct BlockGraphEntry {
    int row = -1;
    int column = -1;
    std::size_t operator_index = 0;
    double scale = 1.0;
    bool transposed = false;
};

class AssembledBlockOperator {
public:
    AssembledBlockOperator(const mfem::Array<int>& offsets,
                           const std::vector<BlockGraphEntry>& entries,
                           const std::map<std::size_t, mfem::Operator*>& primary_operators);

    mfem::BlockOperator& op() { return op_; }
    const mfem::BlockOperator& op() const { return op_; }

private:
    mfem::BlockOperator op_;
    std::vector<std::unique_ptr<mfem::TransposeOperator>> transposes_;
    std::vector<std::unique_ptr<mfem::Operator>> sums_;
};

class BlockOperatorGraph {
public:
    BlockOperatorGraph(const SystemConfig& config, const std::vector<Field*>& fields,
                       const BlockLayout& layout, const ComponentRegistry& registry);

    const std::vector<BlockGraphEntry>& entries() const { return entries_; }
    bool symmetric() const { return symmetric_; }
    bool hasBlock(int row, int column) const;
    int nonzeroBlocks() const { return static_cast<int>(entries_.size()); }
    std::string describe() const;

    std::unique_ptr<AssembledBlockOperator> assemble(
        const mfem::Array<int>& offsets,
        const std::map<std::size_t, mfem::Operator*>& primary_operators) const;

private:
    std::vector<BlockGraphEntry> entries_;
    bool symmetric_ = false;
};

} // namespace Nexus
