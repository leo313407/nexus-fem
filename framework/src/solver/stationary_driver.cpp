#include "nexus/solver/stationary_driver.hpp"

#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/solver/fixed_point.hpp"
#include "nexus/system/linear_system.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <utility>

namespace Nexus {

StationaryDriver::StationaryDriver(
    RuntimeContext& runtime, CouplingConfig coupling,
    std::vector<LinearSystem*> systems, BeforeSystem before_system,
    SystemSolve solve_system, std::string workflow_name, const DependencySchedule* schedule)
    : schedule_(schedule), runtime_(runtime), coupling_(std::move(coupling)),
      systems_(std::move(systems)), before_system_(std::move(before_system)),
      solve_system_(std::move(solve_system)),
      workflow_name_(std::move(workflow_name))
{
    if (systems_.empty()) {
        throw std::runtime_error(workflow_name_ + " workflow requires at least one system");
    }
    if (!solve_system_) {
        throw std::runtime_error(workflow_name_ + " workflow requires a system executor");
    }
}

bool StationaryDriver::run()
{
    if (before_system_) {
        for (const auto* system : systems_) {
            bool ok=true;try{before_system_(system->name(),"setup");}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}if(!runtime_.allTrue(ok))return false;
        }
    }

    if (schedule_) {
        // A stationary workflow has one step boundary. Frozen per_step inputs
        // are captured together before any producer solve, just as in TimeDriver.
        if(before_system_)for(const auto* system:systems_){bool ok=true;try{before_system_(system->name(),"per_step");}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}if(!runtime_.allTrue(ok))return false;}
        coupling_scheme_=schedule_->scheme(coupling_.scheme);
        ScheduleResult result;
        const bool success=executeSchedule(runtime_,coupling_,systems_,*schedule_,before_system_,
            [&](LinearSystem& system,int){return solve_system_(system);},result,
            [&](std::size_t block,int iteration,const FixedPointControl& fp,double residual){
                if(runtime_.isRoot()) {
                    std::cout<<std::setprecision(17)<<workflow_name_<<" Picard block "<<block<<" iteration "<<iteration
                        <<": update="<<fp.update()<<", fixed-point defect="<<fp.defect();
                    if(result.has_residual_monitor)std::cout<<", scaled_residual_l2="<<result.residual_l2
                        <<", initial_residual_l2="<<result.initial_residual_l2
                        <<", normalized_residual_l2="<<result.normalized_residual_l2;
                    else std::cout<<", subsolve_max_final_norm="<<residual;
                    std::cout<<", tolerance="<<coupling_.relative_tolerance<<std::endl;
                }
            });
        coupling_iterations_=result.iterations;coupling_relative_error_=result.update;coupling_defect_=result.defect;
        return success;
    }

    bool has_outer_system = false;
    for (const auto* system : systems_) {
        has_outer_system = has_outer_system || system->requiresOuterIteration();
    }
    coupling_scheme_ = has_outer_system ? "picard" : "staggered_once";

    if (!has_outer_system) {
        for (auto* system : systems_) {
            if (!runtime_.allTrue(solve_system_(*system))) { return false; }
        }
        if (runtime_.isRoot()) {
            std::cout << "NEXUS " << workflow_name_ << " workflow converged" << std::endl;
        }
        return true;
    }

    std::vector<Field*> fields;
    for (auto* system : systems_) {
        if (!system->requiresOuterIteration()) {
            if (!runtime_.allTrue(solve_system_(*system))) { return false; }
            continue;
        }
        const auto group = system->fields();
        fields.insert(fields.end(), group.begin(), group.end());
    }

    FixedPointControl fixed_point(runtime_, coupling_, fields);
    for (int iteration = 1; iteration <= coupling_.max_iterations; ++iteration) {
        fixed_point.beginSweep();
        for (auto* system : systems_) {
            if (!system->requiresOuterIteration()) { continue; }
            if (before_system_) { before_system_(system->name(), "per_iteration"); }
            if (!runtime_.allTrue(solve_system_(*system))) { return false; }
            fixed_point.finishFields(system->fields());
        }
        fixed_point.finishSweep();
        coupling_iterations_ = iteration;
        coupling_relative_error_ = runtime_.max(fixed_point.update());
        coupling_defect_ = fixed_point.defect();
        if (runtime_.isRoot()) {
            std::cout << workflow_name_ << " Picard iteration " << iteration
                      << ": max relative update=" << coupling_relative_error_
                      << ", fixed-point defect=" << coupling_defect_ << std::endl;
        }
        if (fixed_point.converged()) {
            bool equations_converged = true;
            for (auto* system : systems_) {
                if (!system->requiresOuterIteration()) { continue; }
                if (const auto residual = system->scaledCouplingResidual()) {
                    equations_converged = (*residual < coupling_.relative_tolerance) &&
                        equations_converged;
                }
            }
            if (!runtime_.allTrue(equations_converged)) { continue; }
            if (runtime_.isRoot()) {
                std::cout << "NEXUS " << workflow_name_
                          << " Picard converged" << std::endl;
            }
            return true;
        }
    }
    if (runtime_.isRoot()) {
        std::cerr << "[Error] " << workflow_name_ << " Picard failed after "
                  << coupling_.max_iterations << " iterations, final error="
                  << coupling_relative_error_ << std::endl;
    }
    return false;
}

} // namespace Nexus
