#pragma once
#include <nexus/Function.hpp>
namespace SimplifiedPWR {
class TopTemperature final : public Nexus::ScalarFunction {
public:
    static Nexus::Parameters validParams();
    explicit TopTemperature(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::FunctionPoint) const;
private:
    double offset_,amplitude_,length_;
    int axis_;
};
}
