#pragma once

#include <cstdint>
#include <string>
#include <stdexcept>
#include <vector>

namespace Nexus {

enum class CoefficientValueKind { Scalar, Vector, Matrix };
enum class CoefficientExecutionKind { HostEvaluated, Native, DeviceEvaluated };

inline void requireCoefficientExecution(CoefficientExecutionKind kind,
                                        bool device_runtime,
                                        bool partial_assembly,
                                        const std::string& context)
{
    if (device_runtime && partial_assembly &&
        kind == CoefficientExecutionKind::HostEvaluated) {
        throw std::runtime_error(
            context + " cannot use a host-evaluated coefficient with CUDA partial assembly");
    }
}

struct CoefficientUpdateContext {
    double time = 0.0;
    std::uint64_t revision = 0;
};

class CoefficientBase {
public:
    virtual ~CoefficientBase() = default;
    virtual CoefficientValueKind valueKind() const noexcept = 0;
    virtual CoefficientExecutionKind executionKind() const noexcept {
        return CoefficientExecutionKind::HostEvaluated;
    }
    virtual void setTime(double time) = 0;
    virtual void update(const CoefficientUpdateContext& context) {
        setTime(context.time);
    }
    virtual std::vector<std::string> propertyDependencies() const { return {}; }
};

} // namespace Nexus
