#pragma once

#include "mfem.hpp"

#include <string>

namespace Nexus {

class ComponentRegistry;

class BlockAssemblyFactory {
public:
    static mfem::AssemblyLevel level(const std::string& assembly);
    static void assembleBilinear(mfem::BilinearForm& form,
                                 const ComponentRegistry& registry,
                                 const std::string& operator_type,
                                 mfem::Coefficient& coefficient,
                                 const std::string& assembly,
                                 bool finalize = true);
    static void assembleMixed(mfem::MixedBilinearForm& form,
                              const ComponentRegistry& registry,
                              const std::string& operator_type,
                              const std::string& assembly,
                              bool finalize = true);
};

} // namespace Nexus
