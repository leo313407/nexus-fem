#pragma once
#include <nexus/Kernel.hpp>
class CubicStorage final : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams();
    explicit CubicStorage(const Nexus::Parameters&);
    MFEM_HOST_DEVICE double value(Nexus::Point) const;
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point) const;
private:
    Nexus::ScalarInput u_;
};
