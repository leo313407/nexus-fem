#pragma once
#include <functional>
#include <map>
#include <utility>

#include "nexus/linear_algebra/block_operator_graph.hpp"

#include <memory>
#include <string>
#include <vector>

namespace Nexus {

class Field;
class PressurePreconditioner;

enum class BilinearTermKind { Diffusion, Mass, BoundaryMass };

// Coefficients are bound to the caller's state before the contribution is added.
struct BilinearTerm {
    BilinearTermKind kind;
    std::unique_ptr<mfem::Coefficient> coefficient;
    mfem::Array<int> boundary_marker;
    const mfem::IntegrationRule* integration_rule = nullptr;
};

// The result owns the MFEM objects that borrow from one another during a solve.
// Field spaces are owned by the field registry and outlive this result.
class AssemblyResult {
public:
    explicit AssemblyResult(const std::vector<Field*>& fields);
    ~AssemblyResult();

    const BlockLayout& layout() const { return layout_; }
    mfem::BilinearForm& bilinear(Field& field, const std::string& assembly,
                                 std::vector<BilinearTerm> terms = {});
    mfem::MixedBilinearForm& mixed(Field& trial, Field& test, const std::string& assembly);
    mfem::LinearForm& linear(Field& field);
    mfem::BilinearForm& registeredBilinear(Field& field, const std::string& assembly,
                                           const ComponentRegistry& registry,
                                           const std::string& type,
                                           mfem::Coefficient& value);
    mfem::MixedBilinearForm& registeredMixed(Field& trial, Field& test,
                                             const std::string& assembly,
                                             const ComponentRegistry& registry,
                                             const std::string& type);
    mfem::Coefficient& coefficient(std::unique_ptr<mfem::Coefficient> value);
    mfem::VectorCoefficient& vectorCoefficient(std::unique_ptr<mfem::VectorCoefficient> value);
    mfem::Array<int>& marker(mfem::Array<int> value);

    void addDomainLoad(mfem::LinearForm& form, std::unique_ptr<mfem::Coefficient> value);

    mfem::Operator& assemble(mfem::BilinearForm& form);
    mfem::Vector& assembleLoad(mfem::LinearForm& load, mfem::MemoryType memory);
    mfem::Vector& trueLoad(mfem::LinearForm& assembled, mfem::MemoryType memory);
    std::vector<mfem::Operator*> materialMassOperators(
        Field& field, const std::string& assembly, int materials,
        const std::vector<int>& attribute_material);
    mfem::Operator& systemMatrix(mfem::BilinearForm& form,
                                 const mfem::Array<int>& essential);
    mfem::Operator& rectangularSystemMatrix(mfem::MixedBilinearForm& form,
                                            const mfem::Array<int>& trial_essential,
                                            const mfem::Array<int>& test_essential);
    mfem::Operator& formLinearSystem(mfem::BilinearForm& form,
                                     const mfem::Array<int>& essential,
                                     mfem::Vector& field, mfem::Vector& load,
                                     mfem::Vector& solution, mfem::Vector& rhs);
    static void subtractBoundaryLift(const mfem::Operator& unconstrained,
                                     const mfem::Vector& prescribed,
                                     mfem::Vector& rhs, double scale = 1.0);
    mfem::Solver* scalarPreconditioner(mfem::BilinearForm& form, mfem::Operator& op,
                                       const mfem::Array<int>& essential,
                                       const std::string& assembly, bool parallel,
                                       bool transient, const std::string& requested,
                                       int print_level);
    mfem::Vector& ownVector(std::unique_ptr<mfem::Vector> value);
    mfem::Operator& ownOperator(std::unique_ptr<mfem::Operator> op);
    mfem::Solver& ownPreconditioner(std::unique_ptr<mfem::Solver> solver);
    PressurePreconditioner& ownPressurePreconditioner(
        std::unique_ptr<PressurePreconditioner> solver);
    mfem::BlockOperator& compose(const mfem::Array<int>& offsets,
                                 const std::vector<BlockGraphEntry>& entries,
                                 const std::map<std::size_t, mfem::Operator*>& operators);
    // coupling is indexed by material, target block, then source block.
    mfem::Operator& composeBatched(const mfem::Array<int>& offsets,
                                   const std::vector<mfem::Operator*>& diagonal,
                                   const std::vector<mfem::Operator*>& material_mass,
                                   const std::vector<double>& coupling, bool fp32 = false);
    mfem::Operator& composeRankOne(const mfem::Array<int>& offsets,
        const std::vector<mfem::Operator*>& mass, const std::vector<double>& left,
        const std::vector<double>& right, bool fp32 = false);
    // The caller declares an exact numerical signature after validating equal group spaces.
    mfem::Vector& sharedGroupLoad(double value, const std::function<mfem::Vector&()>& build);
    std::pair<mfem::Operator*, mfem::Solver*> sharedGroupDiagonal(
        const std::vector<double>& signature,
        const std::function<std::pair<mfem::Operator*, mfem::Solver*>()>& build);
    mfem::Solver& diagonalPreconditioner(mfem::BilinearForm& form,
                                         mfem::Operator& op,
                                         const std::string& assembly, bool parallel);

private:
    void add(mfem::BilinearForm& form, BilinearTerm term);
    mfem::OperatorPtr& operatorHandle();

    std::map<std::vector<double>, std::pair<mfem::Operator*, mfem::Solver*>> shared_group_diagonals_;
    std::map<double, mfem::Vector*> shared_group_loads_;
    BlockLayout layout_;
    std::vector<std::unique_ptr<mfem::Coefficient>> coefficients_;
    std::vector<std::unique_ptr<mfem::VectorCoefficient>> vector_coefficients_;
    std::vector<std::unique_ptr<mfem::Array<int>>> markers_;
    std::vector<std::unique_ptr<mfem::BilinearForm>> forms_;
    std::vector<std::unique_ptr<mfem::MixedBilinearForm>> mixed_forms_;
    std::vector<std::unique_ptr<mfem::LinearForm>> loads_;
    std::vector<std::unique_ptr<mfem::Vector>> load_vectors_;
    std::vector<std::unique_ptr<mfem::OperatorPtr>> handles_;
    std::vector<std::unique_ptr<mfem::Operator>> operators_;
    std::vector<std::unique_ptr<AssembledBlockOperator>> blocks_;
    std::vector<std::unique_ptr<mfem::Solver>> preconditioners_;
    std::vector<std::unique_ptr<PressurePreconditioner>> pressure_preconditioners_;
};

} // namespace Nexus
