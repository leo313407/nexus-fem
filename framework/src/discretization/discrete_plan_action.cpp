#include "discrete_plan_impl.hpp"

namespace Nexus {
void DiscretePlan::Impl::gauges(const mfem::Vector& state,mfem::Vector& result)const {
        for(const auto& g:gauges_) {auto x=block(state,layout_,g.field);auto y=block(result,layout_,g.field);
            const double denominator=runtime_.sum(g.weights*g.constant);
            y.Add(runtime_.sum(g.weights*x)/denominator,g.constant);y.SyncAliasMemory(result);}
    }

bool DiscretePlan::Impl::residual(const mfem::Vector& state,EvaluationPoint point,mfem::Vector& value) {
        for(const auto& n:native_)if(!n.storage)throw std::runtime_error("Restored/deferred residual requires snapshotExternal");
        ++calls_["residual"];
        invalid_reason_.clear();
        PerformanceContext context(identity_);PerformanceScope profile("equation.residual");
        state_.valid_evaluations.clear();
        if(point==EvaluationPoint::NewtonBase){
            if(structureSignature()!=structure_signature_)throw std::runtime_error("Equation structure changed during evaluation; recompile at a snapshot boundary");
            ++state_.versions.newton_base;
            invalidateCpuTiledTangents();
        }else if(point==EvaluationPoint::Trial)++state_.versions.trial;
        if(state.Size()!=size())throw std::runtime_error("Equation state layout changed");
        value.SetSize(size());value.UseDevice(true);value=0.0;
        for(auto& n:native_) {
            if(!n.execute)continue;
            auto out=block(value,layout_,n.row);
            if(n.load)out.Add(-n.spec.scale,*n.load);
            else {
                mfem::Vector x;
                if(n.column<0)x=(n.spec.trial_state==StateLevel::Accepted?state_.accepted_sources:state_.external).at(n.spec.trial_field);
                else {auto view=block(state,layout_,n.column);x=view;}
                if(n.spec.time_derivative) {
                    if(time_scale_!=0.0) {x*=time_scale_;auto old=block(state_.history,layout_,n.column);x-=old;}
                    else {x=0.0;}
                }
                state_.scratch.SetSize(n.op->Height());state_.scratch.UseDevice(true);
                PerformanceScope apply("native.apply");n.op->Mult(x,state_.scratch);out.Add(n.spec.scale,state_.scratch);
            }
            out.SyncAliasMemory(value);
        }
        for(int i=0;i<static_cast<int>(local_.size());++i) {
            auto& l=local_[i];evaluate(l,state,point,l.state.scratch,local_groups_[l.binding->group].members.size()==1);
            if(l.binding->spec.admissible && !runtime_.allTrue(l.binding->spec.admissible(point==EvaluationPoint::NewtonBase?l.state.base_input:
                point==EvaluationPoint::Accepted?l.state.accepted_input:l.state.trial_input)))return false;
            accumulateLocal(l,i);
        }
        integrateLocalGroups(value);
        applyStabilizations(value,false);
        applyStructured(state,value);
        gauges(state,value);
        state_.invalid.SetSize(value.Size());state_.invalid.UseDevice(true);const auto* v=value.Read();auto* f=state_.invalid.Write();
        mfem::forall(value.Size(),[=] MFEM_HOST_DEVICE(int i){f[i]=(v[i]==v[i] && fabs(v[i])<1.0e300)?0.0:1.0;});
        const bool valid=runtime_.allTrue(state_.invalid.Sum()==0.0);
        if(!valid)for(const auto& l:local_) {
            invalid_reason_=nonfiniteLocation(l,point);
            if(!invalid_reason_.empty())break;
        }
        return valid;
    }

void DiscretePlan::Impl::action(const mfem::Vector& direction,mfem::Vector& value) {
        ++calls_["action"];
        for(const auto& n:native_)if(!n.storage)throw std::runtime_error("Deferred equation requires snapshotExternal before operator evaluation");
        PerformanceContext context(identity_);PerformanceScope profile("equation.action");
        state_.valid_evaluations.clear();
        value.SetSize(size());value.UseDevice(true);value=0.0;
        for(auto& n:native_)if(n.execute && n.op && n.column>=0) {
            const double scale=n.spec.scale*(n.spec.time_derivative?time_scale_:1.0);
            if(scale==0.0)continue;auto input=block(direction,layout_,n.column);auto out=block(value,layout_,n.row);
            state_.scratch.SetSize(n.op->Height());state_.scratch.UseDevice(true);
            PerformanceScope apply("native.apply");n.op->Mult(input,state_.scratch);out.Add(scale,state_.scratch);out.SyncAliasMemory(value);
        }
        if(!runtime_.usesDevice()&&!std::getenv("NEXUS_DISABLE_CPU_TILED_ACTION")&&cpu_tiled_) {
            applyCpuTiledAction(direction,value);
            bool has_boundary=false;
            for(int i=0;i<static_cast<int>(local_.size());++i) {
                auto& l=local_[i];
                if(!l.binding->spec.boundary)continue;
                has_boundary=true;
                pack(l,direction,l.state.direction,true);
                localDirection(l);restrictRegion(l);
                if(local_groups_[l.binding->group].members.size()==1)l.binding->test->integrate(l.state.output,l.state.scratch);
                accumulateLocal(l,i);
            }
            if(has_boundary) {
                for(auto& g:local_groups_) {
                    if(g.members.empty()||!local_[g.members.front()].binding->spec.boundary)continue;
                    const mfem::Vector* result;
                    if(g.members.size()==1)result=&local_[g.members.front()].state.scratch;
                    else {g.test->integrate(g.sum,g.result);result=&g.result;++calls_["local_group_integrations"];}
                    auto out=block(value,layout_,g.row);out+=*result;out.SyncAliasMemory(value);
                }
            }
        } else {
            for(int i=0;i<static_cast<int>(local_.size());++i) {
                auto& l=local_[i];
                pack(l,direction,l.state.direction,true);
                localDirection(l);restrictRegion(l);
                if(local_groups_[l.binding->group].members.size()==1)l.binding->test->integrate(l.state.output,l.state.scratch);
                accumulateLocal(l,i);
            }
            integrateLocalGroups(value);
            applyStabilizations(value,true);
        }
        applyStructured(direction,value);
        gauges(direction,value);
    }

void DiscretePlan::Impl::applyStructured(const mfem::Vector& state,mfem::Vector& value) {
        for(auto& s:structured_) {
            PerformanceScope measured("structured.apply");
            if(s.spec.fields==layout_.fieldNames()) {
                s.output.SetSize(size());s.output.UseDevice(true);s.op->Mult(state,s.output);value.Add(s.spec.scale,s.output);continue;
            }
            s.input.SetSize(s.offsets.Last());s.output.SetSize(s.offsets.Last());s.input.UseDevice(true);s.output.UseDevice(true);
            for(int i=0;i<static_cast<int>(s.indices.size());++i){auto b=block(state,layout_,s.indices[i]);mfem::Vector target;target.MakeRef(s.input,s.offsets[i],b.Size());target=b;target.SyncAliasMemory(s.input);}
            s.op->Mult(s.input,s.output);
            for(int i=0;i<static_cast<int>(s.indices.size());++i){auto b=block(value,layout_,s.indices[i]);mfem::Vector source;source.MakeRef(s.output,s.offsets[i],b.Size());b.Add(s.spec.scale,source);b.SyncAliasMemory(value);}
        }
    }
} // namespace Nexus
