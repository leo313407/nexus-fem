#include "nexus/runtime/performance.hpp"
#include "nexus/compat/hypre_compat.hpp"

#include <HYPRE_config.h>
#include <HYPRE_utilities.h>

#include <stdexcept>

static_assert(MFEM_VERSION == Nexus::HypreCompatibility::supported_mfem_version,
              "NEXUS compatibility layer requires MFEM 4.9.0");
static_assert(HYPRE_RELEASE_NUMBER == Nexus::HypreCompatibility::supported_hypre_version,
              "NEXUS compatibility layer requires HYPRE 2.33.0");

namespace Nexus {

HyprePolicyState HypreCompatibility::policy()
{
    HYPRE_MemoryLocation memory = HYPRE_MEMORY_UNDEFINED;
    HYPRE_ExecutionPolicy execution = HYPRE_EXEC_UNDEFINED;
    if (HYPRE_GetMemoryLocation(&memory) != 0 || HYPRE_GetExecutionPolicy(&execution) != 0) {
        throw std::runtime_error("HYPRE public policy query failed");
    }
    return {static_cast<int>(memory), static_cast<int>(execution)};
}

bool HypreCompatibility::samePolicy(const HyprePolicyState& lhs,
                                    const HyprePolicyState& rhs)
{
    return lhs.memory_location == rhs.memory_location &&
           lhs.execution_policy == rhs.execution_policy;
}

bool HypreCompatibility::isDevicePolicy(const HyprePolicyState& state)
{
    return state.memory_location == static_cast<int>(HYPRE_MEMORY_DEVICE) &&
           state.execution_policy == static_cast<int>(HYPRE_EXEC_DEVICE);
}

std::string HypreCompatibility::dependencyIdentity()
{
    return std::string("mfem=") + MFEM_VERSION_STRING +
           ",hypre=" + HYPRE_RELEASE_VERSION;
}

namespace {
// HYPRE builds its hierarchy lazily. Attribute that first Setup separately
// without changing its position in the solve or the unprofiled solver type.
class ProfiledBoomerAmg final : public mfem::HypreBoomerAMG {
public:
    using mfem::HypreBoomerAMG::Mult;
    explicit ProfiledBoomerAmg(mfem::HypreParMatrix& matrix) : mfem::HypreBoomerAMG(matrix) {}
    void SetOperator(const mfem::Operator& op) override {
        mfem::HypreBoomerAMG::SetOperator(op); prepared_ = false;
    }
    void Mult(const mfem::Vector& rhs, mfem::Vector& solution) const override {
        if (!prepared_) {
            if (!iterative_mode) solution = 0.0;
            PerformanceScope setup("hypre.amg_setup");
            Setup(rhs, solution); prepared_ = true;
        }
        PerformanceScope apply("hypre.amg_apply");
        mfem::HypreBoomerAMG::Mult(rhs, solution);
    }
private:
    mutable bool prepared_ = false;
};
}

std::unique_ptr<mfem::Solver>
HypreCompatibility::createBoomerAmg(mfem::HypreParMatrix& matrix, bool portable_controls)
{
    std::unique_ptr<mfem::HypreBoomerAMG> amg;
    if (Performance::enabled()) amg = std::make_unique<ProfiledBoomerAmg>(matrix);
    else amg = std::make_unique<mfem::HypreBoomerAMG>(matrix);
    if (portable_controls) {
        // One explicit recipe on host and device. MFEM's backend defaults
        // otherwise select different coarsening, aggression and smoothers.
        amg->SetCoarsening(8);          // PMIS
        amg->SetAggressiveCoarsening(0);
        amg->SetInterpolation(6);      // extended+i
        amg->SetStrengthThresh(0.25);
        amg->SetRelaxType(18);         // l1-Jacobi
        amg->SetCycleNumSweeps(1,1);
        amg->SetCycleType(1);          // V-cycle
        amg->SetMaxLevels(25);
        amg->SetMaxIter(1);
        amg->SetTol(0.);
        HYPRE_Solver handle = *amg;
        if (HYPRE_BoomerAMGSetPMaxElmts(handle,4) ||
            HYPRE_BoomerAMGSetCycleRelaxType(handle,9,3))
            throw std::runtime_error("HYPRE rejected portable AMG controls");
    }
    amg->SetPrintLevel(0);
    amg->iterative_mode = false;
    return amg;
}

HyprePolicyGuard::HyprePolicyGuard(std::string consumer)
    : consumer_(std::move(consumer)), initial_(HypreCompatibility::policy())
{
}

bool HyprePolicyGuard::unchanged() const
{
    return HypreCompatibility::samePolicy(initial_, HypreCompatibility::policy());
}

void HyprePolicyGuard::verify() const
{
    if (!unchanged()) {
        throw std::runtime_error(consumer_ + " changed the process-wide HYPRE policy");
    }
}

} // namespace Nexus
