#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/diagnostics/domain_integral.hpp"

#include <chrono>
#include "nexus/runtime/performance.hpp"
#include <functional>
#include <map>
#include <stdexcept>

namespace Nexus {

std::string CouplingEdge::identity() const {
    // Length-prefixed components avoid delimiter collisions in user names.
    std::string key;for(const auto* s:{&source_system,&target_system,&source_field,&target_field,&purpose,&input})key+=std::to_string(s->size())+":"+*s;
    return key;
}
std::unique_ptr<StateSnapshot> CouplingGraph::checkpointState() {
    PerformanceScope measured("state.transfers.capture");
    auto tx=std::make_unique<StateTransaction>();
    for(auto& edge:edges_){auto* e=&edge;const mfem::Vector live(*e->target_buffer);auto accepted=std::make_shared<mfem::Vector>();if(e->accepted_buffer)*accepted=*e->accepted_buffer;
        tx->add(e->identity(),stateSnapshot([e,live,accepted]{*e->target_buffer=live;if(e->accepted_buffer&&accepted->Size())*e->accepted_buffer=*accepted;}));}
    return tx;
}
void CouplingGraph::add(CouplingEdge edge) {
    for(const auto& e:edges_) {
        if(e.identity()==edge.identity())throw std::runtime_error("Duplicate coupling connection: "+edge.identity());
        if(!edge.input.empty()&&e.target_system==edge.target_system&&e.input==edge.input)
            throw std::runtime_error("Multiple producers for coupling input: "+edge.target_system+"."+edge.input);
    }
    edges_.push_back(std::move(edge));
}
const CouplingEdge& CouplingGraph::incoming(const std::string& target,const std::string& input) const {
    if(input.empty())throw std::runtime_error("Coupling input identity must be nonempty");
    for(const auto& e:edges_)if(e.target_system==target&&e.input==input)return e;
    throw std::runtime_error("No producer for coupling input: "+target+"."+input);
}

mfem::GridFunction& CouplingGraph::bufferByInput(const std::string& target,const std::string& input) {
    return *incoming(target,input).target_buffer;
}

void CouplingGraph::refreshAccepted(CouplingEdge& edge,const FieldRegistry& fields) {
    auto& field=fields.get(edge.source_field);
    std::unique_ptr<mfem::GridFunction> source;
    if(field.isParallel())source=std::make_unique<mfem::ParGridFunction>(&field.parSpace());
    else source=std::make_unique<mfem::GridFunction>(&field.space());
    source->SetFromTrueDofs(field.acceptedTrueDofs());
    edge.transfer->apply(*source,*edge.accepted_buffer);
}
mfem::GridFunction& CouplingGraph::stateBuffer(const CouplingEdge& descriptor,StateLevel level) {
    if(level==StateLevel::Snapshot)return *descriptor.target_buffer;
    if(level!=StateLevel::Accepted)throw std::runtime_error("Transferred coefficient inputs support explicit frozen/snapshot or Accepted; Current derivatives and History are unsupported");
    if(!fields_)throw std::runtime_error("Accepted transfer requires an independent accepted field source");
    for(auto& edge:edges_)if(&edge==&descriptor) {
        if(!edge.accepted_buffer) {
            auto* space=edge.target_buffer->FESpace();
            if(auto* parallel=dynamic_cast<mfem::ParFiniteElementSpace*>(space))edge.accepted_buffer=std::make_unique<mfem::ParGridFunction>(parallel);
            else edge.accepted_buffer=std::make_unique<mfem::GridFunction>(space);
            refreshAccepted(edge,*fields_);
        }
        return *edge.accepted_buffer;
    }
    throw std::runtime_error("Foreign transfer descriptor");
}

void CouplingGraph::applyIncoming(const std::string& target_system, const FieldRegistry& fields,
                                  const std::string& frequency)
{
    for (auto& edge : edges_) {
        if (edge.target_system != target_system || edge.frequency != frequency) { continue; }
        const auto start = std::chrono::steady_clock::now();
        {PerformanceScope scope("transfer.apply");if(edge.accepted_buffer)refreshAccepted(edge,fields);edge.transfer->apply(fields.get(edge.source_field).solution(), *edge.target_buffer);}
        edge.apply_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        PerformanceScope diagnostic("transfer.observation");
        const auto& source = fields.get(edge.source_field).solution();
        if (!edge.transfer->hasVolumeDiagnostic()) {
            edge.conservation_error = 0.0;
        } else if (source.FESpace()->GetVDim() == 1) {
            const double source_integral = domainIntegral(source);
            const double target_integral = domainIntegral(*edge.target_buffer);
            edge.conservation_error = std::abs(target_integral - source_integral) /
                                      (std::abs(source_integral) + 1.0e-30);
        } else {
            edge.conservation_error = std::abs(edge.target_buffer->Norml2() - source.Norml2()) /
                                      (source.Norml2() + 1.0e-30);
        }
    }
}

mfem::GridFunction& CouplingGraph::buffer(const std::string& source,const std::string& target,const std::string& purpose) {
    mfem::GridFunction* found=nullptr;for(auto& e:edges_)if(e.source_system==source&&e.target_system==target&&(purpose.empty()||e.purpose==purpose)) {
        if(found)throw std::runtime_error("Ambiguous coupling buffer; bind an input or complete field identity: "+source+" -> "+target);
        found=e.target_buffer.get();
    }if(!found)throw std::runtime_error("No coupling edge from "+source+" to "+target+" for purpose "+purpose);return *found;
}
mfem::GridFunction& CouplingGraph::buffer(const std::string& source,const std::string& target,const std::string& field,const std::string& purpose) {
    mfem::GridFunction* found=nullptr;for(auto& e:edges_)if(e.source_system==source&&e.target_system==target&&e.source_field==field&&e.purpose==purpose) {
        if(found)throw std::runtime_error("Ambiguous coupling field buffer; bind an explicit input: "+source+" -> "+target);
        found=e.target_buffer.get();
    }if(!found)throw std::runtime_error("No coupling edge from "+source+" field "+field+" to "+target+" for purpose "+purpose);return *found;
}

bool CouplingGraph::has(const std::string& source_system, const std::string& target_system,
                        const std::string& purpose) const
{
    for (const auto& edge : edges_) {
        if (edge.source_system == source_system && edge.target_system == target_system &&
            (purpose.empty() || edge.purpose == purpose)) { return true; }
    }
    return false;
}

bool CouplingGraph::hasCycle() const
{
    std::map<std::string, std::vector<std::string>> adjacency;
    for (const auto& edge : edges_) {
        adjacency[edge.source_system].push_back(edge.target_system);
        adjacency.try_emplace(edge.target_system);
    }
    std::map<std::string, int> state;
    std::function<bool(const std::string&)> visit = [&](const std::string& node) {
        if (state[node] == 1) { return true; }
        if (state[node] == 2) { return false; }
        state[node] = 1;
        for (const auto& target : adjacency[node]) {
            if (visit(target)) { return true; }
        }
        state[node] = 2;
        return false;
    };
    for (const auto& entry : adjacency) {
        if (visit(entry.first)) { return true; }
    }
    return false;
}

} // namespace Nexus
