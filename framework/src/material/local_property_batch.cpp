#include "nexus/material/local_property_batch.hpp"
#include <tuple>
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/performance.hpp"
#include <stdexcept>

namespace Nexus {
class LocalPropertyBatch::Impl {
public:
    struct Entry { std::uint64_t revision=0; mfem::Vector input, output; mfem::Array<int> attributes; };
    using Key=std::tuple<const mfem::Mesh*,const mfem::IntegrationRule*,int,int,long,long>;
    Impl(std::shared_ptr<const LocalResponse> r,std::vector<const mfem::GridFunction*> s,int n)
        :response(std::move(r)),sources(std::move(s)),outputs(n) {
        if(!response||outputs<1)throw std::runtime_error("Invalid local property batch");
        for(auto* source:sources) {
            if(!source||source->VectorDim()!=1)throw std::runtime_error("Property batch requires scalar field sources");
            snapshots.push_back(std::make_unique<mfem::GridFunction>(const_cast<mfem::FiniteElementSpace*>(source->FESpace())));
        }
    }
    std::shared_ptr<const LocalResponse> response;
    std::vector<std::unique_ptr<FieldStateView>> views;
    std::vector<const mfem::GridFunction*> sources;
    std::vector<std::unique_ptr<mfem::GridFunction>> snapshots;
    int outputs; std::uint64_t revision=0,projections=0;
    std::map<Key,Entry> cache;
};
LocalPropertyBatch::LocalPropertyBatch(std::shared_ptr<const LocalResponse> response,
    std::vector<const mfem::GridFunction*> sources,int outputs)
    :impl_(std::make_unique<Impl>(std::move(response),std::move(sources),outputs)){capture();}
LocalPropertyBatch::LocalPropertyBatch(std::shared_ptr<const LocalResponse> response,
    const std::vector<FieldRead>& reads,FieldRegistry& fields,int outputs) {
    std::vector<std::unique_ptr<FieldStateView>> views;
    std::vector<const mfem::GridFunction*> sources;
    for(const auto& read:reads) {
        if(read.level!=StateLevel::Snapshot&&read.level!=StateLevel::Accepted)
            throw std::runtime_error("Frozen property requires explicit snapshot or accepted source");
        if(read.channel!=EvaluationChannel::Value||read.component!=0)
            throw std::runtime_error("Frozen property source requires scalar value channel");
        views.push_back(std::make_unique<FieldStateView>(fields.get(read.field),read.level));
        sources.push_back(&views.back()->values());
    }
    impl_=std::make_unique<Impl>(std::move(response),std::move(sources),outputs);
    impl_->views=std::move(views);capture();
}
const mfem::GridFunction& LocalPropertyBatch::source(std::size_t i) const {return *impl_->sources.at(i);}
LocalPropertyBatch::~LocalPropertyBatch()=default;
void LocalPropertyBatch::capture() {
    PerformanceScope measured("property.capture");
    for(auto& view:impl_->views)view->capture();
    for(std::size_t i=0;i<impl_->sources.size();++i) {
        if(impl_->sources[i]->Size()!=impl_->snapshots[i]->Size())throw std::runtime_error("Property snapshot space changed; recompile the equation");
        *impl_->snapshots[i]=*impl_->sources[i];
    }
    ++impl_->revision;
}
void LocalPropertyBatch::rebind(std::vector<const mfem::GridFunction*> sources) {
    if(sources.size()!=impl_->sources.size())throw std::runtime_error("Property source count changed; redeclare the item");
    for(std::size_t i=0;i<sources.size();++i) {
        const auto* source=sources[i];
        if(!source||source->VectorDim()!=1||source->FESpace()!=impl_->snapshots[i]->FESpace())
            throw std::runtime_error("Property source layout changed; recompile the equation");
    }
    impl_->sources=std::move(sources);
}
void LocalPropertyBatch::response(std::shared_ptr<const LocalResponse> response) {
    if(!response)throw std::runtime_error("Property response cannot be null");
    impl_->response=std::move(response);++impl_->revision;impl_->cache.clear();
}
std::unique_ptr<StateSnapshot> LocalPropertyBatch::checkpointState() {
    PerformanceScope measured("property.checkpoint");
    std::vector<mfem::Vector> snapshots;for(const auto& value:impl_->snapshots)snapshots.emplace_back(*value);
    const auto sources=impl_->sources;const auto response=impl_->response;
    auto point=std::make_unique<StateTransaction>();
    for(auto& view:impl_->views)point->add("source",view->checkpointState());
    point->add("batch",stateSnapshot([this,snapshots,sources,response]{
        rebind(sources);
        for(std::size_t i=0;i<snapshots.size();++i) {
            if(impl_->snapshots[i]->Size()!=snapshots[i].Size())throw std::runtime_error("Property snapshot layout changed during transaction");
            *impl_->snapshots[i]=snapshots[i];
        }
        impl_->response=response;++impl_->revision;impl_->cache.clear();
    }));
    return point;
}
void LocalPropertyBatch::project(int output,mfem::QuadratureFunction& values) {
    PerformanceScope measured("property.project");
    auto& p=*impl_;
    if(output<0||output>=p.outputs||values.GetVDim()!=1)throw std::runtime_error("Invalid property output channel");
    auto& space=*values.GetSpace();auto* mesh=space.GetMesh();
    if(dynamic_cast<mfem::FaceQuadratureSpace*>(&space))throw std::runtime_error("Local property batch currently supports volume quadrature only");
    const auto* rule=space.GetNE()?&space.GetIntRule(0):nullptr;
    const Impl::Key key{mesh,rule,space.GetNE(),values.Size(),mesh->GetSequence(),mesh->GetNodesSequence()};
    auto& entry=p.cache[key];
    if(entry.revision!=p.revision) {
        const int np=values.Size();entry.input.SetSize(np*p.snapshots.size());entry.input.UseDevice(true);
        for(std::size_t i=0;i<p.snapshots.size();++i) {
            if(p.snapshots[i]->FESpace()->GetMesh()!=mesh)throw std::runtime_error("Property sources must be transferred to the consumer mesh before capture");
            mfem::QuadratureFunction projected(&space);projected.ProjectGridFunction(*p.snapshots[i]);
            mfem::Vector channel;channel.MakeRef(entry.input,i*np,np);channel=projected;channel.SyncAliasMemory(entry.input);
        }
        entry.attributes.SetSize(space.GetNE());
        for(int e=0;e<space.GetNE();++e) {
            if(&space.GetIntRule(e)!=rule)throw std::runtime_error("Property batch requires a common element quadrature rule");
            entry.attributes[e]=mesh->GetAttribute(e);
        }
        p.response->evaluate(entry.input,nullptr,np,rule?rule->GetNPoints():1,entry.attributes,p.outputs,entry.output);
        entry.revision=p.revision;++p.projections;
    }
    mfem::Vector channel;channel.MakeRef(entry.output,output*values.Size(),values.Size());
    static_cast<mfem::Vector&>(values)=channel;
}
double LocalPropertyBatch::evaluate(int output,mfem::ElementTransformation& tr,const mfem::IntegrationPoint& point)const {
    const auto& p=*impl_;
    if(output<0||output>=p.outputs)throw std::runtime_error("Invalid property output channel");
    std::vector<double> input(p.snapshots.size()),result(p.outputs);
    for(std::size_t i=0;i<p.snapshots.size();++i)input[i]=p.snapshots[i]->GetValue(tr.ElementNo,point);
    p.response->evaluatePoint(input.data(),tr.ElementNo,tr.Attribute,result.data());return result[output];
}
namespace {
class BatchCoefficient final:public mfem::Coefficient {
public:
    BatchCoefficient(std::shared_ptr<LocalPropertyBatch> batch,int channel):batch_(std::move(batch)),channel_(channel){}
    double Eval(mfem::ElementTransformation& tr,const mfem::IntegrationPoint& ip)override{return batch_->evaluate(channel_,tr,ip);}
    void Project(mfem::QuadratureFunction& q)override{batch_->project(channel_,q);}
private:std::shared_ptr<LocalPropertyBatch> batch_;int channel_;
};
}
std::shared_ptr<mfem::Coefficient> LocalPropertyBatch::coefficient(int output){return std::make_shared<BatchCoefficient>(shared_from_this(),output);}
std::uint64_t LocalPropertyBatch::revision()const{return impl_->revision;}
std::uint64_t LocalPropertyBatch::projections()const{return impl_->projections;}
} // namespace Nexus
