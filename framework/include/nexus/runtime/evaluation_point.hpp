#pragma once
#include <cstdint>

namespace Nexus {

enum class EvaluationPoint { Accepted, NewtonBase, Trial };
struct EvaluationVersions {
    std::uint64_t structure=1, snapshot=0, accepted=0, newton_base=0, trial=0, rollback_epoch=0;
};

} // namespace Nexus
