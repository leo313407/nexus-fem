#pragma once

#include "mfem.hpp"
#include "nexus/equation/equation_definition.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/config/case_config.hpp"
#include "nexus/coefficient/scalar_coefficient.hpp"
#include "nexus/registry/component_parameter_schema.hpp"

#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>

namespace Nexus {

class CouplingGraph;
class CoefficientRegistry;
class Field;
class FieldRegistry;
class LinearSystem;
class RuntimeContext;
class MaterialRuntime;
struct CoefficientConfig;
struct BoundaryConfig;
struct KernelConfig;
struct SystemConfig;

enum class BlockOperatorKind { Bilinear, Mixed, Linear };

struct BlockOperatorDescriptor {
    BlockOperatorKind kind;
    std::string trial_family;
    std::string test_family;
    bool symmetric = false;
};

class ComponentRegistry {
public:
    ComponentRegistry();
    using BlockBilinearBuilder = std::function<void(mfem::BilinearForm&, mfem::Coefficient&)>;
    using MixedOperatorBuilder = std::function<void(mfem::MixedBilinearForm&)>;
    using CoefficientBuilder = std::function<std::unique_ptr<ScalarCoefficient>(
        const CoefficientConfig&, mfem::FiniteElementSpace&, Field&, CouplingGraph&,
        const std::string&)>;
    using SystemBuilder = std::function<std::unique_ptr<LinearSystem>(
        const SystemConfig&, FieldRegistry&, RuntimeContext&, ComponentRegistry&,
        CouplingGraph&, CoefficientRegistry&)>;

    using EquationDeclaration = std::function<EquationDefinition(
        const SystemConfig&, FieldRegistry&, RuntimeContext&, ComponentRegistry&,
        CouplingGraph&, CoefficientRegistry&)>;
    void registerEquation(const std::string& type, EquationDeclaration declare,
                          bool transient = false, ComponentParameterSchema schema = {});

    bool hasModule(const std::string& name)const{return modules_.count(name)!=0;}
    const ComponentParameterSchema* equationSchema(const std::string& type) const;
    SystemConfig resolveEquationConfig(const SystemConfig&, const FieldRegistry&) const;
    std::unique_ptr<LinearSystem> buildGroup(
        const SolveConfig::Group& group, const std::vector<const SystemConfig*>& equations,
        FieldRegistry& fields, RuntimeContext& runtime, CouplingGraph& coupling,
        CoefficientRegistry& coefficients);

    const std::vector<DependencyDescriptor>& dependencyDescriptors() const { return dependency_descriptors_; }
    const std::vector<FieldQuantityContract>& quantityContracts() const { return quantity_contracts_; }
    bool hasEquation(const std::string& type) const { return equations_.count(type)!=0; }
    bool equationTransient(const std::string& type) const { return equations_.at(type).transient; }
    EquationDefinition declareEquation(const SystemConfig&, FieldRegistry&, RuntimeContext&, CouplingGraph&, CoefficientRegistry&);
    void registerContribution(const std::string&,ContributionBuilder,ContributionDescriptor = {});
    bool hasContribution(const std::string& type)const{return contributions_.count(type)!=0;}
    const ContributionDescriptor& contributionDescriptor(const std::string&)const;
    EquationPiece declareContribution(const KernelConfig&,const ContributionContext&)const;
    void writeComposition(std::ostream&)const;
    void recordLoweredComposition(const std::string& system,const std::string& role,const EquationDefinition&)const;
    void registerModule(const std::string& name);
    void registerBlockBilinearOperator(const std::string& name,
                                       const std::string& family,
                                       BlockBilinearBuilder builder,
                                       bool symmetric,
                                       ComponentParameterSchema schema = {});
    void registerMixedOperator(const std::string& name,
                               const std::string& trial_family,
                               const std::string& test_family,
                               MixedOperatorBuilder builder,
                               ComponentParameterSchema schema = {});
    void registerBlockLinearOperator(const std::string& name,
                                     const std::string& test_family,
                                     ComponentParameterSchema schema = {});
    void registerCoefficient(const std::string& name, CoefficientBuilder builder = {});
    void registerBoundary(const std::string& name);
    void registerSystem(const std::string& name, SystemBuilder builder,
                        ComponentParameterSchema schema = {});
    void requireModule(const std::string& name) const;
    void requireKernel(const std::string& name) const;
    void validateKernel(const KernelConfig& config,
                        const std::set<std::string>& fields = {}) const;
    void requireCoefficient(const std::string& name) const;
    std::unique_ptr<ScalarCoefficient> buildCoefficient(
        const CoefficientConfig& config, mfem::FiniteElementSpace& space, Field& field,
        CouplingGraph& coupling, const std::string& system_name) const;
    void requireBoundary(const std::string& name) const;
    const BlockOperatorDescriptor& blockOperator(const std::string& name) const;
    void buildBlockBilinearOperator(const std::string& name, mfem::BilinearForm& form,
                                    mfem::Coefficient& coefficient) const;
    void buildMixedOperator(const std::string& name, mfem::MixedBilinearForm& form) const;
    std::unique_ptr<LinearSystem> buildSystem(const SystemConfig& config, FieldRegistry& fields,
                                               RuntimeContext& runtime, CouplingGraph& coupling,
                                               CoefficientRegistry& coefficients);
    void setMaterialRuntime(MaterialRuntime* runtime) { material_runtime_ = runtime; }
    MaterialRuntime* materialRuntime() const { return material_runtime_; }

private:
    std::set<std::string> modules_;
    std::map<std::string, BlockOperatorDescriptor> block_operator_descriptors_;
    std::map<std::string, BlockBilinearBuilder> block_bilinear_builders_;
    std::map<std::string, MixedOperatorBuilder> mixed_operator_builders_;
    std::map<std::string, ComponentParameterSchema> kernel_schemas_;
    std::set<std::string> coefficients_;
    std::map<std::string, CoefficientBuilder> coefficient_builders_;
    std::set<std::string> boundaries_;
    struct RegisteredSystem { SystemBuilder build; ComponentParameterSchema schema; };
    std::map<std::string, RegisteredSystem> systems_;
    struct RegisteredEquation { EquationDeclaration declare; bool transient; ComponentParameterSchema schema; };
    std::map<std::string, RegisteredEquation> equations_;
    mutable std::vector<DependencyDescriptor> dependency_descriptors_;
    std::vector<FieldQuantityContract> quantity_contracts_;
    MaterialRuntime* material_runtime_ = nullptr;
    struct RegisteredContribution {ContributionBuilder declare;ContributionDescriptor descriptor;};
    std::map<std::string,RegisteredContribution> contributions_;
    mutable std::vector<std::string> composition_records_;
};

} // namespace Nexus
