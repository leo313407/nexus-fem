#include "nexus/discretization/block_assembly_factory.hpp"

#include "nexus/registry/component_registry.hpp"

#include <stdexcept>

namespace Nexus {

mfem::AssemblyLevel BlockAssemblyFactory::level(const std::string& assembly)
{
    if (assembly == "full") { return mfem::AssemblyLevel::LEGACY; }
    if (assembly == "partial") { return mfem::AssemblyLevel::PARTIAL; }
    throw std::runtime_error("Block assembly must be resolved to full or partial");
}

void BlockAssemblyFactory::assembleBilinear(mfem::BilinearForm& form,
                                            const ComponentRegistry& registry,
                                            const std::string& operator_type,
                                            mfem::Coefficient& coefficient,
                                            const std::string& assembly,
                                            bool finalize)
{
    if (assembly == "partial") { form.SetAssemblyLevel(level(assembly)); }
    registry.buildBlockBilinearOperator(operator_type, form, coefficient);
    form.Assemble();
    if (assembly == "full" && finalize) { form.Finalize(); }
}

void BlockAssemblyFactory::assembleMixed(mfem::MixedBilinearForm& form,
                                         const ComponentRegistry& registry,
                                         const std::string& operator_type,
                                         const std::string& assembly,
                                         bool finalize)
{
    if (assembly == "partial") { form.SetAssemblyLevel(level(assembly)); }
    registry.buildMixedOperator(operator_type, form);
    form.Assemble();
    if (assembly == "full" && finalize) { form.Finalize(); }
}

} // namespace Nexus
