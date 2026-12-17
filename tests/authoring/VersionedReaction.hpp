#pragma once
#include <nexus/Kernel.hpp>
class VersionedReaction : public Nexus::ValueKernel {
public:
    static Nexus::Parameters validParams() {Nexus::Parameters p;return p.formulaRevision("2").affine().input("u","concentration","1");}
    explicit VersionedReaction(const Nexus::Parameters& p):u_(p.input("u")){}
    MFEM_HOST_DEVICE double value(Nexus::Point p) const {return p[u_]-1.;}
    MFEM_HOST_DEVICE double direction(Nexus::Point,Nexus::Point dp) const {return dp[u_];}
private: Nexus::ScalarInput u_;
};
