#pragma once

#include <string>

namespace Nexus {

class TimeIntegrator {
public:
    virtual ~TimeIntegrator() = default;
    virtual const std::string& name() const = 0;
    virtual double currentScale(double dt) const = 0;
    virtual double historyScale(double dt) const = 0;
    virtual double spatialScale(double dt) const = 0;
    virtual double loadScale(double dt) const = 0;
};

class BackwardEuler final : public TimeIntegrator {
public:
    const std::string& name() const override {
        static const std::string value = "backward_euler";
        return value;
    }
    double currentScale(double) const override { return 1.0; }
    double historyScale(double) const override { return 1.0; }
    double spatialScale(double dt) const override { return dt; }
    double loadScale(double dt) const override { return dt; }
};

} // namespace Nexus
