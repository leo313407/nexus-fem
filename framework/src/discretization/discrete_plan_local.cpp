#include "discrete_plan_impl.hpp"

namespace Nexus {
const mfem::Vector& DiscretePlan::Impl::readValues(const LocalBinding& binding,int c,const mfem::Vector& state) {
        const auto& read=binding.spec.reads[c];const int i=binding.source_indices[c];
        const auto key=std::make_pair(binding.inputs[c],read.level);
        auto& q=state_.evaluation_cache[key];const bool build=state_.valid_evaluations.insert(key).second;
        ++calls_[build?"evaluation_build":"evaluation_hit"];
        if(build) {
            mfem::Vector values;
            if(read.level==StateLevel::Accepted) {
                const auto& source=state_.accepted_sources.at(read.field);
                values.MakeRef(const_cast<mfem::Vector&>(source),0,source.Size());
            } else if(i<0) {
                const auto& source=state_.external.at(read.field);
                values.MakeRef(const_cast<mfem::Vector&>(source),0,source.Size());
            } else {
                const auto& source=read.level==StateLevel::Snapshot?state_.snapshot:state;
                values.MakeRef(const_cast<mfem::Vector&>(source),layout_.algebraOffsets()[i],
                    layout_.algebraOffsets()[i+1]-layout_.algebraOffsets()[i]);
                values.UseDevice(true);
            }
            binding.inputs[c]->interpolate(values,q);
        }
        return q;
    }

void DiscretePlan::Impl::ownDirection(Local& local) {
        if(local.state.direction_borrowed) {
            local.state.direction.Destroy();local.state.direction_borrowed=false;
        }
    }

void DiscretePlan::Impl::packChannels(Local& local,const mfem::Vector& state,mfem::Vector& input,bool direction) {
        const auto& b=*local.binding;const int np=b.test->points();
        input.SetSize(np*b.spec.reads.size());input.UseDevice(true);
        for(int c=0;c<static_cast<int>(b.spec.reads.size());++c) {
            const auto& read=b.spec.reads[c];
            if(direction&&(b.source_indices[c]<0||read.level!=StateLevel::Current)) {
                auto* dest=input.ReadWrite();mfem::forall(np,[=] MFEM_HOST_DEVICE(int j){dest[c*np+j]=0.0;});continue;
            }
            const auto& q=readValues(b,c,state);auto* dest=input.ReadWrite();const auto* src=q.Read();
            const int channel=b.input_channels[c];
            mfem::forall(np,[=] MFEM_HOST_DEVICE(int j){dest[c*np+j]=src[channel*np+j];});
        }
    }

void DiscretePlan::Impl::pack(Local& local,const mfem::Vector& state,mfem::Vector& input,bool direction) {
        const auto& b=*local.binding;
        // Only an ephemeral direction borrows the per-action interpolation cache.
        // Newton base and trial inputs always retain separate owned storage.
        if(direction&&direction_views_&&b.direct_direction_view) {
            const auto& q=readValues(b,0,state);
            input.MakeRef(const_cast<mfem::Vector&>(q),0,q.Size());input.UseDevice(true);
            local.state.direction_borrowed=true;++calls_["direction_view_hits"];return;
        }
        if(direction)ownDirection(local);
        if(!grouped_pack_) {packChannels(local,state,input,direction);return;}
        const int np=b.test->points();input.SetSize(np*b.spec.reads.size());input.UseDevice(true);
        auto* dest=input.Write();
        for(const auto& group:b.read_groups) {
            const int c=group.first;const auto& read=b.spec.reads[c];
            const auto* destinations=group.destinations.Read();const int count=group.destinations.Size();
            if(direction&&(b.source_indices[c]<0||read.level!=StateLevel::Current)) {
                mfem::forall(np*count,[=] MFEM_HOST_DEVICE(int j){dest[destinations[j/np]*np+j%np]=0.0;});continue;
            }
            const auto& q=readValues(b,c,state);calls_["evaluation_hit"]+=count-1;
            const auto* src=q.Read();const auto* channels=group.channels.Read();
            mfem::forall(np*count,[=] MFEM_HOST_DEVICE(int j){dest[destinations[j/np]*np+j%np]=src[channels[j/np]*np+j%np];});
        }
    }

void DiscretePlan::Impl::evaluate(Local& l,const mfem::Vector& state,EvaluationPoint point,mfem::Vector& result,bool integrate,bool apply_storage) {
        auto& input=point==EvaluationPoint::NewtonBase?l.state.base_input:
            point==EvaluationPoint::Accepted?l.state.accepted_input:l.state.trial_input;
        if(point==EvaluationPoint::NewtonBase){invalidateCpuTiledTangents();l.state.linearization.reset();l.state.linearization_ready=false;l.state.base_revision=l.binding->spec.response->dataRevision();l.state.base_response=l.binding->spec.response->snapshot();if(!l.state.base_response)l.state.base_response=l.binding->spec.response;}
        else if(point==EvaluationPoint::Trial&&l.state.base_response&&l.state.base_revision!=l.binding->spec.response->dataRevision())throw std::runtime_error("Material data changed after Newton base; establish a new base before trial evaluation");
        const auto& response=point==EvaluationPoint::NewtonBase?l.state.base_response:l.binding->spec.response;
        pack(l,state,input);{PerformanceScope measured("point_response");response->evaluate(input,nullptr,l.binding->test->points(),l.binding->test->pointsPerElement(),
            l.binding->test->attributes(),l.binding->test->channels(),l.state.output);}
        restrictRegion(l);
        if(apply_storage && l.binding->spec.time_derivative) {
            if(time_scale_==0.)l.state.output=0.;
            else {
                if(l.state.step_storage_history.Size()!=l.state.output.Size())throw std::runtime_error("Local BDF1 storage lacks accepted history: "+l.binding->spec.name);
                l.state.output-=l.state.step_storage_history;l.state.output*=time_scale_;
            }
        }
        if(integrate)l.binding->test->integrate(l.state.output,result);
    }

void DiscretePlan::Impl::localDirection(Local& l) {
        if(!l.state.base_response||l.state.base_revision!=l.binding->spec.response->dataRevision())throw std::runtime_error("Material/tangent base unavailable or stale; evaluate NewtonBase again");
        if(!l.state.linearization_ready){l.state.linearization=l.state.base_response->linearize(l.state.base_input,l.binding->test->points(),l.binding->test->pointsPerElement(),l.binding->test->attributes(),l.binding->test->channels());l.state.linearization_ready=true;if(l.state.linearization)++calls_["local_linearization_build"];}
        if(l.state.linearization)l.state.linearization->apply(l.state.direction,l.state.output);
        else l.state.base_response->evaluate(l.state.base_input,&l.state.direction,l.binding->test->points(),l.binding->test->pointsPerElement(),l.binding->test->attributes(),l.binding->test->channels(),l.state.output);
        if(l.binding->spec.time_derivative)l.state.output*=time_scale_;
    }

void DiscretePlan::Impl::restrictRegion(Local& l)const {
        if(!l.binding->region_restricted)return;
        const auto* m=l.binding->region_mask.Read();const auto* a=l.binding->test->regionAttributes().Read();auto* v=l.state.output.ReadWrite();
        const int np=l.binding->test->points(),nq=l.binding->test->pointsPerElement();
        mfem::forall(l.state.output.Size(),[=] MFEM_HOST_DEVICE(int i){if(!m[a[(i%np)/nq]])v[i]=0.0;});
    }

void DiscretePlan::Impl::accumulateLocal(Local& l,int member) {
        auto& g=local_groups_[l.binding->group];
        if(g.members.size()==1)return;
        g.sum.SetSize(l.state.output.Size());g.sum.UseDevice(true);
        if(g.members.front()==member)g.sum=l.state.output;else g.sum+=l.state.output;
    }

void DiscretePlan::Impl::integrateLocalGroups(mfem::Vector& value) {
        for(auto& g:local_groups_) {
            const mfem::Vector* result;
            if(g.members.size()==1)result=&local_[g.members.front()].state.scratch;
            else {g.test->integrate(g.sum,g.result);result=&g.result;++calls_["local_group_integrations"];}
            auto out=block(value,layout_,g.row);out+=*result;out.SyncAliasMemory(value);
        }
    }

std::string DiscretePlan::Impl::nonfiniteLocation(const Local& l,EvaluationPoint point) const {
    const auto* output=l.state.output.HostRead();const int np=l.binding->test->points();
    for(int i=0;i<l.state.output.Size();++i)if(!std::isfinite(output[i])) {
        const int q=i%np,e=q/l.binding->test->pointsPerElement(),j=q%l.binding->test->pointsPerElement();
        mfem::Vector position;auto* mesh=l.binding->test->space().GetMesh();
        const auto& ip=l.binding->rule->IntPoint(j);
        if(l.binding->spec.boundary)mesh->GetBdrFaceTransformations(e)->Face->Transform(ip,position);
        else mesh->GetElementTransformation(e)->Transform(ip,position);
        std::ostringstream message;message<<"term="<<l.binding->spec.name<<", rank="<<runtime_.rank()<<", element="<<l.binding->test->volumeElement(e)<<", position=(";
        for(int d=0;d<position.Size();++d)message<<(d?",":"")<<position[d];message<<")";
        const auto& input=point==EvaluationPoint::NewtonBase?l.state.base_input:point==EvaluationPoint::Accepted?l.state.accepted_input:l.state.trial_input;
        const auto* values=input.HostRead();
        for(int c=0;c<static_cast<int>(l.binding->spec.reads.size());++c) {
            const auto& read=l.binding->spec.reads[c];message<<", "<<read.field<<"["<<int(read.channel)<<","<<read.component<<"]="<<values[c*np+q];
        }
        return message.str();
    }
    return {};
}

void DiscretePlan::Impl::observeResponses(const mfem::Vector& state,bool functionals_only) {
    state_.valid_evaluations.clear();
    // Output functionals read the published fields at this event. They never
    // replace a solve Snapshot or an Accepted source by a trial field.
    for(const auto& metric:metrics_)if(metric.second.binding->spec.integral)
        for(const auto& read:metric.second.binding->spec.reads)
            if(read.level==StateLevel::Current && optionalIndex(read.field)<0)
                registry_.get(read.field).solution().GetTrueDofs(state_.external[read.field]);
    for(auto& metric:metrics_) {
        auto& l=metric.second;const auto& spec=l.binding->spec;
        if(functionals_only && !spec.integral)continue;
        evaluate(l,state,EvaluationPoint::Accepted,l.state.scratch);
        double value;
        if(spec.integral)value=runtime_.sum(l.state.scratch.Sum());
        else {const double squared=l.state.output*l.state.output;value=std::sqrt(layout_.parallel()?runtime_.sum(squared):squared);}
        if(!std::isfinite(value))throw std::runtime_error("Nonfinite response observation: "+metric.first+"; "+nonfiniteLocation(l,EvaluationPoint::Accepted));
        accepted_metrics_[metric.first]=value;
        if(!spec.output_field.empty()) {
            mfem::Vector one(l.binding->test->points()),volume;one=1.;one.UseDevice(true);
            l.binding->test->integrate(one,volume);
            mfem::Vector average(l.state.scratch);auto* a=average.ReadWrite();const auto* v=volume.Read();
            mfem::forall(average.Size(),[=] MFEM_HOST_DEVICE(int i){a[i]/=v[i];});
            registry_.get(spec.output_field).solution().SetFromTrueDofs(average);
        }
    }
    observeBalances(state);
}

void DiscretePlan::Impl::observeBalances(const mfem::Vector& state) {
    if(definition_.residual_balances.empty())return;
    if(std::any_of(native_.begin(),native_.end(),[](const auto& n){return !n.storage;}))refreshNative(false);
    // This is the complete published-state equation, not the last frozen
    // subsolve. Preserve its separate iteration/Accepted storage planes.
    const auto saved_snapshot=state_.snapshot;const auto saved_external=state_.external;
    auto restore=stateSnapshot([&]{state_.snapshot=saved_snapshot;state_.external=saved_external;state_.valid_evaluations.clear();});
    state_.snapshot=state;
    for(auto& item:state_.external)registry_.get(item.first).solution().GetTrueDofs(item.second);
    mfem::Vector full;
    bool valid;
    try{valid=residual(state,EvaluationPoint::Trial,full);}
    catch(...){restore->restore();throw;}
    restore->restore();
    if(!valid)throw std::runtime_error("Nonfinite full residual balance in "+identity_+": "+invalid_reason_);
    mfem::Vector reactions(full.Size());reactions=0.;mfem::Vector essential;
    full.GetSubVector(essential_,essential);reactions.SetSubVector(essential_,essential);
    mfem::Vector free(full);free.SetSubVector(essential_,0.);
    auto sum=[&](double value){return layout_.parallel()?runtime_.sum(value):value;};
    for(const auto& item:definition_.residual_balances) {
        const auto row=index(item.second.field);auto total=block(full,layout_,row),r=block(reactions,layout_,row),f=block(free,layout_,row);
        const double reaction=sum(r.Sum()),raw=sum(total.Sum()),residual_sum=sum(f.Sum());
        const auto prefix=item.first+".";
        accepted_metrics_[prefix+"raw_pairing"]=raw;
        accepted_metrics_[prefix+"dirichlet_reaction"]=reaction;
        accepted_metrics_[prefix+"residual"]=residual_sum;
        accepted_metrics_[prefix+"free_residual_l2"]=std::sqrt(sum(f*f));
        accepted_metrics_[prefix+"residual_normalized"]=std::abs(residual_sum)/std::max({item.second.absolute_reference,std::abs(raw),std::abs(reaction)});
    }
}
} // namespace Nexus
