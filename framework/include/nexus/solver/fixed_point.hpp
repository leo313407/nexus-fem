#pragma once

#include "nexus/config/case_config.hpp"
#include "mfem.hpp"

#include <deque>
#include <unordered_map>
#include <vector>

namespace Nexus {

class Field;
class RuntimeContext;

class FixedPointControl {
public:
    FixedPointControl(RuntimeContext& runtime, const CouplingConfig& config,
                      const std::vector<Field*>& fields);
    void beginSweep();
    void finishFields(const std::vector<Field*>& fields);
    void finishSweep();
    bool converged() const;
    double update() const { return update_; }
    double defect() const { return defect_; }
    double relaxation() const { return relaxation_; }

private:
    struct Sample {
        mfem::Vector state;
        mfem::Vector defect;
    };

    double dot(const mfem::Vector& a, const mfem::Vector& b) const;
    void gather(mfem::Vector& state) const;
    void scatter(const mfem::Vector& state) const;
    void measure(const mfem::Vector& current, int field, double& maximum) const;
    void accelerate(const mfem::Vector& defect, mfem::Vector& next);

    RuntimeContext& runtime_;
    const CouplingConfig& config_;
    std::vector<Field*> fields_;
    std::unordered_map<Field*, int> index_;
    mfem::Array<int> offsets_;
    mfem::Vector state_;
    std::deque<Sample> history_;
    double update_ = 0.0;
    double defect_ = 0.0;
    double relaxation_;
};

} // namespace Nexus
