#pragma once

#include "mfem.hpp"

#include <memory>
#include <string>

namespace Nexus {

struct HyprePolicyState {
    int memory_location = -1;
    int execution_policy = -1;
};

class HypreCompatibility {
public:
    static constexpr int supported_mfem_version = 40900;
    static constexpr int supported_hypre_version = 23300;

    static HyprePolicyState policy();
    static bool samePolicy(const HyprePolicyState& lhs, const HyprePolicyState& rhs);
    static bool isDevicePolicy(const HyprePolicyState& state);
    static std::string dependencyIdentity();
    static std::unique_ptr<mfem::Solver> createBoomerAmg(mfem::HypreParMatrix& matrix,
                                                      bool portable_controls = false);
};

class HyprePolicyGuard {
public:
    explicit HyprePolicyGuard(std::string consumer);
    void verify() const;
    bool unchanged() const;

private:
    std::string consumer_;
    HyprePolicyState initial_;
};

} // namespace Nexus
