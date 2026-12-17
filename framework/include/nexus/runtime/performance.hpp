#pragma once

#include "mfem.hpp"
#include <chrono>
#include <algorithm>
#include <cstdlib>
#include <map>
#include <string>
#ifdef MFEM_USE_CUDA
#include <cuda_runtime_api.h>
#endif

namespace Nexus {
// Opt-in synchronized attribution. Never compare these timings with unprofiled runs.
class Performance {
public:
    struct Sample { double seconds = 0; long long calls = 0; double exclusive_seconds = 0; };
    static bool enabled() {
        static const bool value = [] { const char* p = std::getenv("NEXUS_PROFILE");
            return p && std::string(p) == "1"; }();
        return value;
    }
    static std::map<std::string, Sample>& samples() {
        static std::map<std::string, Sample> value; return value;
    }
    static bool& suspended() { static bool value=false;return value; }
    static const std::string*& context() { static const std::string* value=nullptr;return value; }
    static void sync() {
#ifdef MFEM_USE_CUDA
        if (mfem::Device::Allows(mfem::Backend::CUDA_MASK)) {
            const auto status = cudaDeviceSynchronize();
            MFEM_VERIFY(status == cudaSuccess, "Performance synchronization failed");
        }
#endif
    }
};
// seconds is inclusive. exclusive_seconds subtracts directly nested scopes;
// sum only exclusive values on ONE rank. Rank maxima do not form an additive total.
class PerformanceContext {
public:
    explicit PerformanceContext(const std::string& value):old_(Performance::context()) {Performance::context()=&value;}
    ~PerformanceContext(){Performance::context()=old_;}
private:const std::string* old_;
};
class PerformanceScope {
public:
    explicit PerformanceScope(const char* name, bool synchronize=true)
        :active_(Performance::enabled()&&!Performance::suspended()),synchronize_(synchronize) {
        if(active_) {
            if(synchronize_)Performance::sync();
            name_=Performance::context()?*Performance::context()+"."+name:name;
            parent_=top();top()=this;start_=Clock::now();
        }
    }
    ~PerformanceScope(){stop();}
    void stop(){
        if(!active_)return;if(synchronize_)Performance::sync();
        const double elapsed=std::chrono::duration<double>(Clock::now()-start_).count();
        auto& sample=Performance::samples()[name_];sample.seconds+=elapsed;++sample.calls;
        sample.exclusive_seconds+=std::max(0.0,elapsed-children_);
        if(parent_)parent_->children_+=elapsed;top()=parent_;active_=false;
    }
    static void recordChild(const char* child_name, double seconds, long long calls = 1) {
        if (!Performance::enabled() || Performance::suspended()) return;
        PerformanceScope* parent = top();
        if (!parent) return;
        const std::string full = Performance::context()
            ? *Performance::context() + "." + child_name : std::string(child_name);
        auto& sample = Performance::samples()[full];
        sample.seconds += seconds;
        sample.exclusive_seconds += seconds;
        sample.calls += calls;
        parent->children_ += seconds;
    }
private:
    static PerformanceScope*& top(){static PerformanceScope* value=nullptr;return value;}
    using Clock=std::chrono::steady_clock;
    bool active_,synchronize_;std::string name_;Clock::time_point start_;double children_=0;PerformanceScope* parent_=nullptr;
};
// Non-owning wrapper: the platform retains the underlying operator lifetime.
class PerformanceOperator final : public mfem::Solver {
public:
    PerformanceOperator(mfem::Operator& op, const char* name)
        : mfem::Solver(op.Height(), op.Width()), op_(op), name_(name) {}
    void SetOperator(const mfem::Operator& op) override { if(auto* solver=dynamic_cast<mfem::Solver*>(&op_))solver->SetOperator(op); }
    void Mult(const mfem::Vector& x, mfem::Vector& y) const override {
        PerformanceScope scope(name_); op_.Mult(x,y);
    }
private:
    mfem::Operator& op_; const char* name_;
};
} // namespace Nexus
