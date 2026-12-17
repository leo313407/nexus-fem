#include "nexus/runtime/performance.hpp"
#include "nexus/discretization/assembly_result.hpp"

#include "nexus/compat/hypre_compat.hpp"
#include "nexus/discretization/block_assembly_factory.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/solver/pressure_solver_service.hpp"

#include <algorithm>
#include <cstdint>
#include <stdexcept>

namespace Nexus {
namespace {

class BatchedGroupOperator final : public mfem::Operator {
public:
    BatchedGroupOperator(const mfem::Array<int>& offsets,
                         std::vector<mfem::Operator*> diagonal,
                         std::vector<mfem::Operator*> material_mass,
                         const std::vector<double>& coupling, bool fp32)
        : mfem::Operator(offsets.Last(), offsets.Last()), offsets_(offsets),
          diagonal_(std::move(diagonal)), material_mass_(std::move(material_mass)),
          mixed_(offsets), fp32_(fp32),
          active_target_(material_mass_.size() * (offsets.Size() - 1), 0),
          groups_(offsets.Size() - 1), materials_(static_cast<int>(material_mass_.size())),
          block_size_(offsets[1] - offsets[0])
    {
        if ((!diagonal_.empty() && static_cast<int>(diagonal_.size()) != groups_) ||
            coupling.size() != static_cast<std::size_t>(groups_) * groups_ * materials_) {
            throw std::runtime_error("Invalid batched group operator dimensions");
        }
        mixed_.UseDevice(true);
        for (int material = 0; material < materials_; ++material) {
            for (int target = 0; target < groups_; ++target) {
                for (int source = 0; source < groups_; ++source) {
                    const auto index = static_cast<std::size_t>(material) * groups_ * groups_ +
                        static_cast<std::size_t>(target) * groups_ + source;
                    if (coupling[index] != 0.0) {
                        active_target_[static_cast<std::size_t>(material) * groups_ + target] = 1;
                        break;
                    }
                }
            }
        }
        row_offsets_.SetSize(materials_ * groups_ + 1);
        std::vector<int> indices;
        std::vector<double> values;
        auto* rows = row_offsets_.HostWrite();
        rows[0] = 0;
        for (int row = 0; row < materials_ * groups_; ++row) {
            for (int source = 0; source < groups_; ++source) {
                const double value = coupling[row * groups_ + source];
                if (value != 0.0) { indices.push_back(source); values.push_back(value); }
            }
            rows[row + 1] = static_cast<int>(indices.size());
        }
        columns_.SetSize(indices.size()); sparse_.SetSize(values.size());
        std::copy(indices.begin(), indices.end(), columns_.HostWrite());
        std::copy(values.begin(), values.end(), sparse_.HostWrite());
        for (auto* op : diagonal_) {
            if (!op || op->Height() != block_size_ || op->Width() != block_size_) {
                throw std::runtime_error("Batched group diagonal dimensions do not match: " +
                                         std::to_string(op ? op->Height() : -1) + " vs " +
                                         std::to_string(block_size_));
            }
        }
        for (auto* op : material_mass_) {
            if (!op || op->Height() != block_size_ || op->Width() != block_size_) {
                throw std::runtime_error("Batched group material dimensions do not match: " +
                                         std::to_string(op ? op->Height() : -1) + " vs " +
                                         std::to_string(block_size_));
            }
        }
        for (int group = 0; group < groups_; ++group) {
            if (offsets_[group + 1] - offsets_[group] != block_size_) {
                throw std::runtime_error(
                    "Batched group operator requires equal-sized field blocks");
            }
        }
    }

    void Mult(const mfem::Vector& x, mfem::Vector& y) const override
    {
        PerformanceScope profile("multigroup.operator");
        // Match MFEM's BlockOperator memory contract.  Individual block
        // vectors are aliases of the parent vectors, so device-side writes
        // must be propagated back to the parent before the result is consumed
        // by another operator (notably a block preconditioner).
        const double* input_data = x.Read();
        y.Write();
        mfem::BlockVector input(const_cast<mfem::Vector&>(x), offsets_);
        mfem::BlockVector output(y, offsets_);
        output = 0.0;
        for (int group = 0; group < static_cast<int>(diagonal_.size()); ++group) {
            diagonal_[static_cast<std::size_t>(group)]->AddMult(
                input.GetBlock(group), output.GetBlock(group));
        }
        const auto* rows = row_offsets_.Read();
        const auto* columns = columns_.Read();
        const auto* sparse = sparse_.Read();
        const bool fp32 = fp32_;
        for (int material = 0; material < materials_; ++material) {
            auto* mass = material_mass_[static_cast<std::size_t>(material)];
            double* mixed_data = mixed_.Write();
            const int groups = groups_;
            const int block_size = block_size_;
            const int material_row = material * groups;
            if (row_offsets_[material_row] == row_offsets_[material_row + groups]) continue;
            PerformanceScope mixing("multigroup.mix");
            mfem::forall(groups * block_size, [=] MFEM_HOST_DEVICE (int index) {
                const int target = index / block_size;
                const int dof = index - target * block_size;
                double value = 0.0;
                float reduced = 0.0f;
                const int row = material_row + target;
                for (int j = rows[row]; j < rows[row + 1]; ++j) {
                    const double input = input_data[columns[j] * block_size + dof];
                    if (fp32) reduced += static_cast<float>(sparse[j]) * static_cast<float>(input);
                    else value += sparse[j] * input;
                }
                if (fp32) value = reduced;
                mixed_data[index] = value;
            });
            mixing.stop();
            PerformanceScope mass_profile("multigroup.material_mass");
            mixed_.SyncToBlocks();
            for (int target = 0; target < groups_; ++target) {
                if (!active_target_[static_cast<std::size_t>(material) * groups_ + target]) {
                    continue;
                }
                mass->AddMult(mixed_.GetBlock(target), output.GetBlock(target));
            }
        }
        output.SyncFromBlocks();
    }

private:
    mfem::Array<int> offsets_;
    std::vector<mfem::Operator*> diagonal_;
    std::vector<mfem::Operator*> material_mass_;
    mfem::Array<int> row_offsets_, columns_;
    mfem::Vector sparse_;
    mutable mfem::BlockVector mixed_;
    bool fp32_;
    std::vector<std::uint8_t> active_target_;
    int groups_ = 0;
    int materials_ = 0;
    int block_size_ = 0;
};

class RankOneGroupOperator final : public mfem::Operator {
public:
    RankOneGroupOperator(const mfem::Array<int>& offsets,
                         const std::vector<mfem::Operator*>& mass,
                         const std::vector<double>& left, const std::vector<double>& right, bool fp32)
        : mfem::Operator(offsets.Last()), mass_(mass), groups_(offsets.Size()-1),
          size_(offsets[1]-offsets[0]), fp32_(fp32), left_(left.size()), right_(right.size()),
          mixed_(size_), applied_(size_) {
        MFEM_VERIFY(left.size()==mass.size()*groups_ && right.size()==left.size(), "Rank-one factors mismatch");
        for (int g=0;g<groups_;++g) MFEM_VERIFY(offsets[g+1]-offsets[g]==size_, "Unequal group spaces");
        for (auto* m : mass) MFEM_VERIFY(m && m->Width()==size_ && m->Height()==size_, "Invalid material mass");
        std::copy(left.begin(),left.end(),left_.HostWrite());
        std::copy(right.begin(),right.end(),right_.HostWrite());
        mixed_.UseDevice(true); applied_.UseDevice(true);
    }
    void Mult(const mfem::Vector& x,mfem::Vector& y) const override {
        PerformanceScope profile("multigroup.rank_one");
        // Match the device-write contract of the platform block operators.
        // Otherwise the first zero fill stages an entire group vector on host.
        y.UseDevice(true);
        y=0.0;
        const auto* input=x.Read(); const auto* l=left_.Read(); const auto* r=right_.Read();
        const int size=size_,groups=groups_; const bool fp32=fp32_;
        for (int material=0;material<static_cast<int>(mass_.size());++material) {
            auto* mixed=mixed_.Write(); const int offset=material*groups;
            mfem::forall(size,[=] MFEM_HOST_DEVICE(int i) {
                double value=0; float reduced=0;
                for (int g=0;g<groups;++g) {
                    if(fp32) reduced+=static_cast<float>(r[offset+g])*static_cast<float>(input[g*size+i]);
                    else value+=r[offset+g]*input[g*size+i];
                }
                mixed[i]=fp32 ? reduced : value;
            });
            mass_[material]->Mult(mixed_,applied_);
            const auto* applied=applied_.Read(); auto* output=y.ReadWrite();
            mfem::forall(groups*size,[=] MFEM_HOST_DEVICE(int i) {
                output[i]+=l[offset+i/size]*applied[i%size];
            });
        }
    }
private:
    std::vector<mfem::Operator*> mass_;
    int groups_,size_; bool fp32_;
    mfem::Vector left_,right_;
    mutable mfem::Vector mixed_,applied_;
};

} // namespace

AssemblyResult::AssemblyResult(const std::vector<Field*>& fields) : layout_(fields) {}
AssemblyResult::~AssemblyResult() = default;

mfem::BilinearForm& AssemblyResult::bilinear(Field& field, const std::string& assembly,
                                             std::vector<BilinearTerm> terms)
{
    if (field.isParallel()) {
        forms_.push_back(std::make_unique<mfem::ParBilinearForm>(&field.parSpace()));
    } else {
        forms_.push_back(std::make_unique<mfem::BilinearForm>(&field.space()));
    }
    auto& form = *forms_.back();
    form.SetAssemblyLevel(BlockAssemblyFactory::level(assembly));
    for (auto& term : terms) { add(form, std::move(term)); }
    return form;
}

mfem::MixedBilinearForm& AssemblyResult::mixed(Field& trial, Field& test,
                                              const std::string& assembly)
{
    if (trial.isParallel()) {
        mixed_forms_.push_back(std::make_unique<mfem::ParMixedBilinearForm>(
            &trial.parSpace(), &test.parSpace()));
    } else {
        mixed_forms_.push_back(std::make_unique<mfem::MixedBilinearForm>(
            &trial.space(), &test.space()));
    }
    mixed_forms_.back()->SetAssemblyLevel(BlockAssemblyFactory::level(assembly));
    return *mixed_forms_.back();
}

mfem::BilinearForm& AssemblyResult::registeredBilinear(
    Field& field, const std::string& assembly, const ComponentRegistry& registry,
    const std::string& type, mfem::Coefficient& value)
{
    auto& form = bilinear(field, assembly);
    registry.buildBlockBilinearOperator(type, form, value);
    form.Assemble();
    return form;
}

mfem::MixedBilinearForm& AssemblyResult::registeredMixed(
    Field& trial, Field& test, const std::string& assembly,
    const ComponentRegistry& registry, const std::string& type)
{
    auto& form = mixed(trial, test, assembly);
    registry.buildMixedOperator(type, form);
    form.Assemble();
    return form;
}

mfem::LinearForm& AssemblyResult::linear(Field& field)
{
    if (field.isParallel()) {
        loads_.push_back(std::make_unique<mfem::ParLinearForm>(&field.parSpace()));
    } else {
        loads_.push_back(std::make_unique<mfem::LinearForm>(&field.space()));
    }
    return *loads_.back();
}

mfem::Coefficient& AssemblyResult::coefficient(std::unique_ptr<mfem::Coefficient> value)
{
    coefficients_.push_back(std::move(value));
    return *coefficients_.back();
}

mfem::VectorCoefficient& AssemblyResult::vectorCoefficient(
    std::unique_ptr<mfem::VectorCoefficient> value)
{
    vector_coefficients_.push_back(std::move(value));
    return *vector_coefficients_.back();
}

mfem::Array<int>& AssemblyResult::marker(mfem::Array<int> value)
{
    markers_.push_back(std::make_unique<mfem::Array<int>>(std::move(value)));
    return *markers_.back();
}

void AssemblyResult::add(mfem::BilinearForm& form, BilinearTerm term)
{
    auto& value = coefficient(std::move(term.coefficient));
    if (term.kind == BilinearTermKind::Diffusion) {
        form.AddDomainIntegrator(new mfem::DiffusionIntegrator(value, term.integration_rule));
    } else if (term.kind == BilinearTermKind::BoundaryMass) {
        auto& attributes = marker(std::move(term.boundary_marker));
        form.AddBoundaryIntegrator(new mfem::MassIntegrator(value, term.integration_rule), attributes);
    } else {
        form.AddDomainIntegrator(new mfem::MassIntegrator(value, term.integration_rule));
    }
}

void AssemblyResult::addDomainLoad(mfem::LinearForm& form,
                                    std::unique_ptr<mfem::Coefficient> value)
{
    form.AddDomainIntegrator(new mfem::DomainLFIntegrator(coefficient(std::move(value))));
}

mfem::Operator& AssemblyResult::assemble(mfem::BilinearForm& form)
{
    form.Assemble();
    if (form.GetAssemblyLevel() == mfem::AssemblyLevel::PARTIAL) {
        return systemMatrix(form, mfem::Array<int>());
    }
    form.Finalize();
    if (auto* parallel = dynamic_cast<mfem::ParBilinearForm*>(&form)) {
        return ownOperator(std::unique_ptr<mfem::HypreParMatrix>(parallel->ParallelAssemble()));
    }
    return form.SpMat();
}

mfem::Vector& AssemblyResult::assembleLoad(mfem::LinearForm& load, mfem::MemoryType memory)
{
    load.Assemble();
    return trueLoad(load, memory);
}

mfem::Vector& AssemblyResult::trueLoad(mfem::LinearForm& load, mfem::MemoryType memory)
{
    auto value = std::make_unique<mfem::Vector>();
    if (auto* parallel = dynamic_cast<mfem::ParLinearForm*>(&load)) {
        value->SetSize(parallel->ParFESpace()->GetTrueVSize(), memory);
        parallel->ParallelAssemble(*value);
    } else {
        *value = load;
    }
    load_vectors_.push_back(std::move(value));
    return *load_vectors_.back();
}

std::vector<mfem::Operator*> AssemblyResult::materialMassOperators(
    Field& field, const std::string& assembly, int materials,
    const std::vector<int>& attribute_material)
{
    const auto& mesh = *field.space().GetMesh();
    const int attributes = mesh.attributes.Size() ? mesh.attributes.Max() : 1;
    std::vector<mfem::Operator*> result;
    for (int material = 0; material < materials; ++material) {
        auto mask = std::make_unique<mfem::PWConstCoefficient>(attributes);
        for (int attribute = 1; attribute <= attributes; ++attribute) {
            const int selected = attribute_material.empty() ? 0 : attribute_material.at(attribute - 1);
            (*mask)(attribute) = selected == material ? 1.0 : 0.0;
        }
        auto& form = bilinear(field, assembly);
        add(form, {BilinearTermKind::Mass, std::move(mask), {}});
        result.push_back(&assemble(form));
    }
    return result;
}

mfem::Operator& AssemblyResult::systemMatrix(mfem::BilinearForm& form,
                                             const mfem::Array<int>& essential)
{
    auto& handle = operatorHandle();
    form.FormSystemMatrix(essential, handle);
    return *handle;
}

mfem::Operator& AssemblyResult::rectangularSystemMatrix(
    mfem::MixedBilinearForm& form, const mfem::Array<int>& trial_essential,
    const mfem::Array<int>& test_essential)
{
    auto& handle = operatorHandle();
    form.FormRectangularSystemMatrix(trial_essential, test_essential, handle);
    return *handle;
}

mfem::Operator& AssemblyResult::formLinearSystem(
    mfem::BilinearForm& form, const mfem::Array<int>& essential,
    mfem::Vector& field, mfem::Vector& load, mfem::Vector& solution, mfem::Vector& rhs)
{
    auto& handle = operatorHandle();
    form.FormLinearSystem(essential, field, load, handle, solution, rhs);
    return *handle;
}

void AssemblyResult::subtractBoundaryLift(const mfem::Operator& unconstrained,
                                           const mfem::Vector& prescribed,
                                           mfem::Vector& rhs, double scale)
{
    mfem::Vector correction(unconstrained.Height(), rhs.GetMemory().GetMemoryType());
    unconstrained.Mult(prescribed, correction);
    rhs.Add(-scale, correction);
}

mfem::OperatorPtr& AssemblyResult::operatorHandle()
{
    handles_.push_back(std::make_unique<mfem::OperatorPtr>());
    return *handles_.back();
}

mfem::Solver* AssemblyResult::scalarPreconditioner(
    mfem::BilinearForm& form, mfem::Operator& op, const mfem::Array<int>& essential,
    const std::string& assembly, bool parallel, bool transient,
    const std::string& requested, int print_level)
{
    if (assembly == "partial") {
        if (!transient && requested != "auto" && requested != "jacobi") {
            throw std::runtime_error("Partial assembly supports preconditioner=auto|jacobi");
        }
        return &ownPreconditioner(std::make_unique<mfem::OperatorJacobiSmoother>(form, essential));
    }
    if (transient) {
        return &ownPreconditioner(std::make_unique<mfem::HypreSmoother>(
            dynamic_cast<mfem::HypreParMatrix&>(op), mfem::HypreSmoother::Jacobi));
    }
    const std::string supported = parallel ? "amg" : "jacobi";
    if (requested != "auto" && requested != supported && requested != "none") {
        throw std::runtime_error(std::string(parallel ? "Parallel" : "Serial") +
            " full assembly supports preconditioner=auto|" + supported + "|none");
    }
    if (requested == "none") { return nullptr; }
    if (parallel) {
        auto amg = std::make_unique<mfem::HypreBoomerAMG>(
            dynamic_cast<mfem::HypreParMatrix&>(op));
        amg->SetPrintLevel(print_level);
        return &ownPreconditioner(std::move(amg));
    }
    return &ownPreconditioner(std::make_unique<mfem::DSmoother>());
}

mfem::Vector& AssemblyResult::ownVector(std::unique_ptr<mfem::Vector> value)
{
    load_vectors_.push_back(std::move(value));
    return *load_vectors_.back();
}

mfem::Operator& AssemblyResult::ownOperator(std::unique_ptr<mfem::Operator> op)
{
    operators_.push_back(std::move(op));
    return *operators_.back();
}

mfem::Solver& AssemblyResult::ownPreconditioner(std::unique_ptr<mfem::Solver> solver)
{
    preconditioners_.push_back(std::move(solver));
    return *preconditioners_.back();
}

PressurePreconditioner& AssemblyResult::ownPressurePreconditioner(
    std::unique_ptr<PressurePreconditioner> solver)
{
    pressure_preconditioners_.push_back(std::move(solver));
    return *pressure_preconditioners_.back();
}

mfem::BlockOperator& AssemblyResult::compose(
    const mfem::Array<int>& offsets, const std::vector<BlockGraphEntry>& entries,
    const std::map<std::size_t, mfem::Operator*>& operators)
{
    blocks_.push_back(std::make_unique<AssembledBlockOperator>(offsets, entries, operators));
    return blocks_.back()->op();
}

mfem::Operator& AssemblyResult::composeBatched(
    const mfem::Array<int>& offsets, const std::vector<mfem::Operator*>& diagonal,
    const std::vector<mfem::Operator*>& material_mass, const std::vector<double>& coupling, bool fp32)
{
    if (offsets.Size() < 2) {
        throw std::runtime_error("Batched composition requires at least one field");
    }
    return ownOperator(std::make_unique<BatchedGroupOperator>(
        offsets, diagonal, material_mass, coupling, fp32));
}

mfem::Solver& AssemblyResult::diagonalPreconditioner(mfem::BilinearForm& form,
                                                     mfem::Operator& op,
                                                     const std::string& assembly,
                                                     bool parallel)
{
    if (parallel) {
        return ownPreconditioner(HypreCompatibility::createBoomerAmg(
            dynamic_cast<mfem::HypreParMatrix&>(op)));
    }
    if (assembly == "partial") {
        return ownPreconditioner(
            std::make_unique<mfem::OperatorJacobiSmoother>(form, marker(mfem::Array<int>())));
    }
    return ownPreconditioner(
        std::make_unique<mfem::GSSmoother>(dynamic_cast<mfem::SparseMatrix&>(op)));
}

} // namespace Nexus

namespace Nexus {
mfem::Operator& AssemblyResult::composeRankOne(const mfem::Array<int>& offsets,
    const std::vector<mfem::Operator*>& mass, const std::vector<double>& left,
    const std::vector<double>& right, bool fp32)
{
    MFEM_VERIFY(offsets.Size()>1, "Empty rank-one layout");
    return ownOperator(std::make_unique<RankOneGroupOperator>(offsets,mass,left,right,fp32));
}
}

namespace Nexus {
std::pair<mfem::Operator*, mfem::Solver*> AssemblyResult::sharedGroupDiagonal(
    const std::vector<double>& signature,
    const std::function<std::pair<mfem::Operator*, mfem::Solver*>()>& build)
{
    const auto found = shared_group_diagonals_.find(signature);
    if (found != shared_group_diagonals_.end()) return found->second;
    auto value = build();
    MFEM_VERIFY(value.first && value.second, "Invalid shared group diagonal");
    shared_group_diagonals_.emplace(signature,value);
    return value;
}
}

namespace Nexus {
mfem::Vector& AssemblyResult::sharedGroupLoad(double value,
    const std::function<mfem::Vector&()>& build)
{
    const auto found = shared_group_loads_.find(value);
    if (found != shared_group_loads_.end()) return *found->second;
    auto& load = build(); shared_group_loads_[value] = &load; return load;
}
}
