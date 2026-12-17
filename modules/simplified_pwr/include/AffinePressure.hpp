#pragma once
#include <nexus/Function.hpp>
namespace SimplifiedPWR {
class AffinePressure final : public Nexus::ScalarFunction {
public:
    static Nexus::Parameters validParams();
    explicit AffinePressure(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::FunctionPoint) const;
private:
    double offset_,x_,z_;
};
}
