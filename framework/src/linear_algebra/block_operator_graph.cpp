#include "nexus/linear_algebra/block_operator_graph.hpp"

#include "nexus/field/field_registry.hpp"
#include "nexus/registry/component_registry.hpp"

#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace Nexus {

namespace {

class SumOperator final : public mfem::Operator {
public:
    struct Term {
        mfem::Operator* operator_ptr = nullptr;
        double scale = 1.0;
    };

    SumOperator(int height, int width, std::vector<Term> terms)
        : mfem::Operator(height, width), terms_(std::move(terms))
    {
        if (terms_.empty()) {
            throw std::runtime_error("A block sum operator requires at least one term");
        }
        for (const auto& term : terms_) {
            if (!term.operator_ptr || term.operator_ptr->Height() != height ||
                term.operator_ptr->Width() != width) {
                throw std::runtime_error("Block contribution dimensions do not match");
            }
        }
    }

    void Mult(const mfem::Vector& x, mfem::Vector& y) const override
    {
        y.SetSize(height, x.GetMemory().GetMemoryType());
        y = 0.0;
        for (const auto& term : terms_) {
            term.operator_ptr->AddMult(x, y, term.scale);
        }
    }

private:
    std::vector<Term> terms_;
};

} // namespace

AssembledBlockOperator::AssembledBlockOperator(
    const mfem::Array<int>& offsets, const std::vector<BlockGraphEntry>& entries,
    const std::map<std::size_t, mfem::Operator*>& primary_operators)
    : op_(offsets)
{
    std::map<std::pair<int, int>, std::vector<SumOperator::Term>> grouped;
    for (const auto& entry : entries) {
        const auto found = primary_operators.find(entry.operator_index);
        if (found == primary_operators.end() || !found->second) {
            throw std::runtime_error("Block operator graph is missing an assembled primary operator");
        }
        mfem::Operator* block = found->second;
        if (entry.transposed) {
            transposes_.push_back(std::make_unique<mfem::TransposeOperator>(block));
            block = transposes_.back().get();
        }
        grouped[{entry.row, entry.column}].push_back({block, entry.scale});
    }
    for (auto& [position, terms] : grouped) {
        mfem::Operator* block = terms.front().operator_ptr;
        if (terms.size() > 1) {
            auto sum = std::make_unique<SumOperator>(
                block->Height(), block->Width(), std::move(terms));
            block = sum.get();
            sums_.push_back(std::move(sum));
            op_.SetBlock(position.first, position.second, block);
        } else {
            op_.SetBlock(position.first, position.second, block,
                         terms.front().scale);
        }
    }
}

BlockOperatorGraph::BlockOperatorGraph(const SystemConfig& config,
                                       const std::vector<Field*>& fields,
                                       const BlockLayout& layout,
                                       const ComponentRegistry& registry)
{
    std::map<std::string, const Field*> by_name;
    for (const auto* field : fields) { by_name.emplace(field->descriptor().name, field); }
    std::set<std::pair<int, int>> occupied;
    std::set<std::tuple<int, int, std::string>> duplicate_contributions;
    bool diagonal_blocks_symmetric = true;
    for (std::size_t i = 0; i < config.equation.kernels.size(); ++i) {
        const auto& op = config.equation.kernels[i];
        std::set<std::string> field_names;
        for (const auto* field : fields) {
            field_names.insert(field->descriptor().name);
        }
        registry.validateKernel(op, field_names);
        const auto& descriptor = registry.blockOperator(op.type);
        if (descriptor.kind == BlockOperatorKind::Linear) {
            if (op.test_field.empty() || !op.trial_field.empty() || op.transpose) {
                throw std::runtime_error("Linear block operator requires test_field only: " + op.type);
            }
            const auto found = by_name.find(op.test_field);
            if (found == by_name.end() || found->second->descriptor().family != descriptor.test_family) {
                throw std::runtime_error("Linear block operator has an incompatible test field: " + op.type);
            }
            continue;
        }
        if (op.trial_field.empty() || op.test_field.empty()) {
            throw std::runtime_error("Block operator requires trial_field and test_field: " + op.type);
        }
        const auto trial = by_name.find(op.trial_field);
        const auto test = by_name.find(op.test_field);
        if (trial == by_name.end() || test == by_name.end()) {
            throw std::runtime_error("Block operator references a field outside its system: " + op.type);
        }
        if (trial->second->descriptor().family != descriptor.trial_family ||
            test->second->descriptor().family != descriptor.test_family) {
            throw std::runtime_error("Block operator has incompatible trial/test families: " + op.type);
        }
        const int row = layout.index(op.test_field);
        const int column = layout.index(op.trial_field);
        if (!duplicate_contributions.insert({row, column, op.type}).second) {
            throw std::runtime_error("Duplicate block contribution at (" +
                                     std::to_string(row) + "," +
                                     std::to_string(column) + "): " + op.type);
        }
        occupied.insert({row, column});
        entries_.push_back({row, column, i, op.scale, false});
        if (row == column) { diagonal_blocks_symmetric = diagonal_blocks_symmetric && descriptor.symmetric; }
        if (op.transpose) {
            if (row == column) { throw std::runtime_error("A diagonal block cannot request a transpose block"); }
            if (!duplicate_contributions.insert({column, row, op.type}).second) {
                throw std::runtime_error("Duplicate transpose block contribution at (" +
                                         std::to_string(column) + "," +
                                         std::to_string(row) + "): " + op.type);
            }
            occupied.insert({column, row});
            entries_.push_back({column, row, i, op.scale, true});
        }
    }
    symmetric_ = diagonal_blocks_symmetric;
    for (const auto& entry : entries_) {
        if (entry.row == entry.column) { continue; }
        bool counterpart = false;
        for (const auto& other : entries_) {
            if (other.row == entry.column && other.column == entry.row &&
                other.operator_index == entry.operator_index && other.scale == entry.scale &&
                other.transposed != entry.transposed) {
                counterpart = true;
                break;
            }
        }
        symmetric_ = symmetric_ && counterpart;
    }
}

bool BlockOperatorGraph::hasBlock(int row, int column) const
{
    for (const auto& entry : entries_) {
        if (entry.row == row && entry.column == column) { return true; }
    }
    return false;
}

std::string BlockOperatorGraph::describe() const
{
    std::ostringstream out;
    for (std::size_t i = 0; i < entries_.size(); ++i) {
        if (i) { out << ','; }
        out << '(' << entries_[i].row << ',' << entries_[i].column;
        if (entries_[i].transposed) { out << "^T"; }
        out << ')';
    }
    return out.str();
}

std::unique_ptr<AssembledBlockOperator> BlockOperatorGraph::assemble(
    const mfem::Array<int>& offsets,
    const std::map<std::size_t, mfem::Operator*>& primary_operators) const
{
    return std::make_unique<AssembledBlockOperator>(offsets, entries_, primary_operators);
}

} // namespace Nexus
