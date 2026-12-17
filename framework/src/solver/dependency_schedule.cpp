#include "nexus/solver/dependency_schedule.hpp"
#include "nexus/solver/fixed_point.hpp"
#include "nexus/system/linear_system.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <iostream>
namespace Nexus {
namespace {
bool active(const DependencyDescriptor& d) {
    // Declarations of available state are not evidence of a consumed input.
    if(d.origin=="material_state" || d.phase!="solve" || d.level==StateLevel::Accepted || d.level==StateLevel::History) return false;
    return d.refresh!="setup" && d.refresh!="per_step" && d.refresh!="accepted" && d.refresh!="step";
}
}
DependencySchedule DependencySchedule::build(std::vector<ScheduleNode> nodes, const std::vector<DependencyDescriptor>& deps) {
    DependencySchedule s;s.nodes=std::move(nodes);
    const auto n=s.nodes.size();std::map<std::string,std::size_t> owner;
    for(std::size_t i=0;i<n;++i)for(const auto& member:s.nodes[i].members)
        if(!owner.emplace(member,i).second)throw std::runtime_error("Equation appears in multiple schedule nodes: "+member);
    std::set<std::pair<std::size_t,std::size_t>> edges;
    for(const auto& d:deps) {
        if(!active(d) || d.source_system.empty())continue;
        const auto from=owner.find(d.source_system),to=owner.find(d.target_system);
        if(from==owner.end() || to==owner.end())throw std::runtime_error("Dependency references unknown equation: "+d.source_system+" -> "+d.target_system);
        // An explicit refreshed self-transfer is a frozen fixed-point input,
        // not a differentiated read inside a monolithic group. Direct single
        // equation FieldRead snapshots retain their subsolve-only semantics.
        const bool self_transfer=d.origin=="transfer"&&d.source_system==d.target_system&&s.nodes[from->second].members.size()==1;
        const bool self_snapshot=d.level==StateLevel::Snapshot && d.refresh=="per_iteration";
        if(from->second!=to->second||self_transfer||self_snapshot)edges.emplace(from->second,to->second);
    }
    for(std::size_t i=0;i<n;++i)if(s.nodes[i].opaque_feedback)edges.emplace(i,i);
    s.edges.assign(edges.begin(),edges.end());
    std::vector<std::vector<std::size_t>> adj(n),rev(n);
    for(auto [a,b]:edges){adj[a].push_back(b);rev[b].push_back(a);}
    std::vector<bool> seen(n);std::vector<std::size_t> order;
    std::function<void(std::size_t)> visit=[&](auto a){if(seen[a])return;seen[a]=true;for(auto b:adj[a])visit(b);order.push_back(a);};
    for(std::size_t i=0;i<n;++i)visit(i);
    std::vector<int> component(n,-1);std::vector<ScheduleBlock> blocks;
    std::function<void(std::size_t,int)> assign=[&](auto a,int c){if(component[a]>=0)return;component[a]=c;blocks[c].nodes.push_back(a);for(auto b:rev[a])assign(b,c);};
    for(auto it=order.rbegin();it!=order.rend();++it)if(component[*it]<0){blocks.emplace_back();assign(*it,blocks.size()-1);}
    std::vector<std::set<int>> downstream(blocks.size());std::vector<int> degree(blocks.size());
    for(auto [a,b]:edges)if(component[a]!=component[b] && downstream[component[a]].insert(component[b]).second)++degree[component[b]];
    for(auto& block:blocks){std::sort(block.nodes.begin(),block.nodes.end());block.cyclic=block.nodes.size()>1 || edges.count({block.nodes.front(),block.nodes.front()});}
    std::set<std::pair<std::size_t,int>> ready;
    for(int c=0;c<static_cast<int>(blocks.size());++c)if(!degree[c])ready.emplace(blocks[c].nodes.front(),c);
    while(!ready.empty()){const auto c=ready.begin()->second;ready.erase(ready.begin());s.blocks.push_back(blocks[c]);for(auto next:downstream[c])if(!--degree[next])ready.emplace(blocks[next].nodes.front(),next);}
    return s;
}
bool DependencySchedule::hasCycle() const {return std::any_of(blocks.begin(),blocks.end(),[](const auto& b){return b.cyclic;});}
std::string DependencySchedule::scheme(const std::string& requested) const {return requested=="staggered_once" || !hasCycle()?"staggered_once":"picard";}
void DependencySchedule::write(std::ostream& out) const {
    auto quote=[](const std::string& value) {
        std::ostringstream q;q<<'"';for(unsigned char c:value) {
            if(c=='"'||c=='\\')q<<'\\'<<c;
            else if(c<32)q<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<static_cast<int>(c);
            else q<<c;
        }q<<'"';return q.str();
    };
    out<<"{\"nodes\":[";bool first=true;
    for(const auto& n:nodes) {
        if(!first)out<<',';first=false;out<<"{\"name\":"<<quote(n.name)<<",\"members\":[";bool member_first=true;
        for(const auto& member:n.members){if(!member_first)out<<',';member_first=false;out<<quote(member);}
        out<<"],\"opaque_feedback\":"<<(n.opaque_feedback?"true":"false")<<'}';
    }
    out<<"],\"blocks\":[";first=true;
    for(const auto& b:blocks) {
        if(!first)out<<',';first=false;out<<"{\"nodes\":[";bool node_first=true;
        for(auto i:b.nodes){if(!node_first)out<<',';node_first=false;out<<i;}
        out<<"],\"cyclic\":"<<(b.cyclic?"true":"false")<<'}';
    }
    out<<"],\"edges\":[";first=true;
    for(auto [a,b]:edges){if(!first)out<<',';first=false;out<<'['<<a<<','<<b<<']';}out<<"]}";

}
bool executeSchedule(RuntimeContext& runtime,const CouplingConfig& config,const std::vector<LinearSystem*>& systems,
                     const DependencySchedule& schedule,const ScheduleBefore& before,const ScheduleSolve& solve,
                     ScheduleResult& result,const ScheduleObserve& observe) {
    if(systems.size()!=schedule.nodes.size())throw std::runtime_error("Schedule/participant identity mismatch");
    auto collective=[&](const std::function<bool()>& action) {
        bool success=true;
        try {success=action();}
        catch(const std::exception& error) {
            success=false;std::cerr<<"[Rank "<<runtime.rank()<<"] scheduled execution failed: "<<error.what()<<std::endl;
        }
        return runtime.allTrue(success);
    };
    auto refresh=[&](LinearSystem& system) {
        return collective([&]{if(before)before(system.name(),"per_iteration");return true;});
    };
    result={};
    for(std::size_t block_index=0;block_index<schedule.blocks.size();++block_index) {
        const auto& block=schedule.blocks[block_index];const bool iterate=block.cyclic && config.scheme!="staggered_once";
        std::vector<Field*> fields;
        if(iterate)for(auto i:block.nodes){const auto f=systems[i]->fields();fields.insert(fields.end(),f.begin(),f.end());}
        FixedPointControl fp(runtime,config,fields);bool converged=!iterate;
        result.has_residual_monitor=iterate&&config.monitor_residual;
        double largest_scaled_residual=0.;
        auto monitorResidual=[&]() {
            // All cross-member reads must see one admissible constrained state,
            // including iteration zero. Restore it before the actual sweep so
            // diagnostic monitoring cannot modify the prescribed initial guess.
            StateTransaction monitor_state(true);
            for(auto i:block.nodes)if(!collective([&] {
                monitor_state.add(systems[i]->name(),systems[i]->prepareCouplingResidual());
                return true;
            }))return false;
            for(auto i:block.nodes)if(!refresh(*systems[i]))return false;
            double squared=0.;largest_scaled_residual=0.;
            for(auto i:block.nodes) {
                if(!collective([&] {
                    const auto r=systems[i]->scaledCouplingResidual();
                    if(!r)throw std::runtime_error("Full residual monitor unavailable for "+systems[i]->name());
                    if(!std::isfinite(*r))return false;
                    squared+=(*r)*(*r);largest_scaled_residual=std::max(largest_scaled_residual,*r);
                    return true;
                }))return false;
            }
            // Each member norm is already a global MPI L2 norm. Do not sum it
            // across ranks again. This combines the equation blocks only.
            result.residual_l2=std::sqrt(squared);
            monitor_state.restore();
            return true;
        };
        if(result.has_residual_monitor) {
            if(!monitorResidual())return false;
            result.initial_residual_l2=result.residual_l2;
            result.normalized_residual_l2=result.residual_l2>0.?1.:0.;
            if(observe)observe(block_index,0,fp,result.residual_l2);
        }
        for(int iteration=1;iteration<=(iterate?config.max_iterations:1);++iteration) {
            if(iterate)fp.beginSweep();double residual=0;
            for(auto i:block.nodes)systems[i]->beginIteration();
            for(auto i:block.nodes) {
                auto& system=*systems[i];
                if(!refresh(system))return false;
                if(!collective([&]{return solve(system,iteration);}))return false;
                residual=std::max(residual,std::abs(system.statistics().final_norm));
                if(iterate)fp.finishFields(system.fields());
            }
            if(iterate)fp.finishSweep();
            for(auto i:block.nodes)if(!collective([&]{systems[i]->finishIteration();return true;}))return false;
            if(!iterate)break;
            result.iterations=std::max(result.iterations,iteration);result.update=runtime.max(fp.update());result.defect=fp.defect();
            if(result.has_residual_monitor) {
                if(!monitorResidual())return false;
                result.normalized_residual_l2=result.residual_l2/(result.initial_residual_l2>0.?result.initial_residual_l2:1.);
                residual=result.residual_l2;
            }
            if(observe)observe(block_index,iteration,fp,residual);
            converged=fp.converged();
            if(converged) {
                if(result.has_residual_monitor) {
                    converged=runtime.allTrue(largest_scaled_residual<config.relative_tolerance);
                    if(converged)break;
                    continue;
                }
                // Check the equations against all newly updated inputs, including
                // transfer buffers. setup/per_step planes are deliberately untouched.
                for(auto i:block.nodes)if(!refresh(*systems[i]))return false;
                for(auto i:block.nodes) {
                    if(!collective([&]{if(const auto r=systems[i]->scaledCouplingResidual())converged=(*r<config.relative_tolerance)&&converged;return true;}))return false;
                }
                converged=runtime.allTrue(converged);
                if(converged)break;
            }
        }
        if(!converged)return false;
    }
    return true;
}
} // namespace Nexus
