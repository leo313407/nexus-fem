#include "nexus/material/scalar_material_response.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/material/material_runtime.hpp"
#include "nexus/material/material_unit.hpp"
#include "nexus/material/material_internal.hpp"
#include "nexus/equation/equation_definition.hpp"
#include "nexus/field/field_registry.hpp"
#include <cmath>
#include <set>
#include <cstdlib>
#include <limits>
#include <stdexcept>

namespace Nexus {
namespace {
const MaterialInputBinding& inputBinding(const MaterialUse& use,const std::string& name) {
    auto it=use.inputs.find(name);if(it==use.inputs.end())throw std::runtime_error("Missing material input binding: "+use.name+"."+name);return it->second;
}
std::uint64_t mix(std::uint64_t a,std::uint64_t b) { return a^(b+0x9e3779b97f4a7c15ULL+(a<<6)+(a>>2)); }
std::shared_ptr<const LocalResponse> captured(const std::shared_ptr<const LocalResponse>& p) {
    auto s=p->snapshot();return s?s:p;
}
void channel(const mfem::Vector& source,int from,mfem::Vector& dest,int to,int np) {
    const auto* x=source.Read();auto* y=dest.ReadWrite();
    mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){y[to*np+q]=x[from*np+q];});
}
void constant(mfem::Vector& dest,int to,int np,double value) {
    auto* y=dest.ReadWrite();mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){y[to*np+q]=value;});
}
class BoundMaterialResponse final:public LocalResponse {
public:
    BoundMaterialResponse(std::shared_ptr<ScalarMaterialResponse> source,bool positive,double lo,double hi)
        :source_(std::move(source)),positive_(positive),lo_(lo),hi_(hi){}
    std::shared_ptr<const LocalResponse> compileScalarProduct(const ScalarProductBinding& input) const override {
        auto binding = input;
        binding.positive = binding.positive || positive_;
        binding.minimum = std::max(binding.minimum, lo_);
        binding.maximum = std::min(binding.maximum, hi_);
        return source_->data().response->compileScalarProduct(binding);
    }
    std::uint64_t dataRevision()const override{return source_->revision();}
    std::shared_ptr<const LocalResponse> snapshot()const override{return std::make_shared<BoundMaterialResponse>(source_->frozen(),positive_,lo_,hi_);}
    void evaluatePoint(const double* x,int e,int a,double* y)const override {
        source_->data().response->evaluatePoint(x,e,a,y);
        if(!std::isfinite(y[0])||(positive_&&y[0]<=0)||y[0]<lo_||y[0]>hi_)y[0]=NAN;
    }
    void evaluate(const mfem::Vector& x,const mfem::Vector* dx,int np,int nq,const mfem::Array<int>& a,int outputs,mfem::Vector& y)const override {
        source_->data().response->evaluate(x,dx,np,nq,a,outputs,y);
        if(!dx){auto* v=y.ReadWrite();const double lo=lo_,hi=hi_;const bool positive=positive_;
            mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){const double k=v[q];if(!(k==k)||fabs(k)>1e300||(positive&&k<=0)||k<lo||k>hi)v[q]=NAN;});}
    }
private:std::shared_ptr<ScalarMaterialResponse> source_;bool positive_;double lo_,hi_;
};
class RegionalResponse final:public LocalResponse {
public:
    RegionalResponse(std::vector<std::shared_ptr<ScalarMaterialResponse>> laws,
        std::vector<QuantityContract> inputs,const std::vector<int>& slots)
        :laws_(std::move(laws)),inputs_(std::move(inputs)),slots_(slots.size()) {
        std::copy(slots.begin(),slots.end(),slots_.HostWrite());slots_.UseDevice();
        for(const auto& law:laws_) {
            std::vector<int> map;
            for(const auto& input:law->inputs()) {
                auto it=std::find_if(inputs_.begin(),inputs_.end(),[&](const auto& x){return x.name==input.name;});
                map.push_back(it-inputs_.begin());
            }
            maps_.push_back(std::move(map));
        }
    }
    std::shared_ptr<const LocalResponse> compileScalarProduct(const ScalarProductBinding& binding) const override {
        // A single-region map has no per-element selection. Multiple distinct
        // laws keep the general evaluator until their routing is qualified.
        if (laws_.size() != 1) return {};
        for (std::size_t i = 0; i < maps_[0].size(); ++i)
            if (maps_[0][i] != static_cast<int>(i)) return {};
        return laws_[0]->data().response->compileScalarProduct(binding);
    }
    std::uint64_t dataRevision()const override {std::uint64_t v=0;for(const auto& p:laws_)v=mix(v,p->revision());return v;}
    std::shared_ptr<const LocalResponse> snapshot()const override {
        std::vector<std::shared_ptr<ScalarMaterialResponse>> laws;for(const auto& p:laws_)laws.push_back(p->frozen());
        return std::make_shared<RegionalResponse>(std::move(laws),inputs_,std::vector<int>(slots_.HostRead(),slots_.HostRead()+slots_.Size()));
    }
    void evaluatePoint(const double* x,int element,int attribute,double* y)const override {
        const int s=slots_[element];std::vector<double> input(maps_[s].size());
        for(std::size_t j=0;j<input.size();++j)input[j]=x[maps_[s][j]];
        laws_[s]->data().response->evaluatePoint(input.data(),element,attribute,y);
    }
    void evaluate(const mfem::Vector& x,const mfem::Vector* dx,int np,int nq,
        const mfem::Array<int>& attributes,int outputs,mfem::Vector& y)const override {
        if(outputs!=1||slots_.Size()!=attributes.Size())throw std::runtime_error("Regional material layout changed; rebuild binding");
        y.SetSize(np);y.UseDevice(true);y=0.0;const int* slots=slots_.Read();
        for(int s=0;s<static_cast<int>(laws_.size());++s) {
            mfem::Vector input(np*maps_[s].size()),direction(input.Size()),value;
            input.UseDevice(true);direction.UseDevice(true);
            for(int c=0;c<static_cast<int>(maps_[s].size());++c){channel(x,maps_[s][c],input,c,np);if(dx)channel(*dx,maps_[s][c],direction,c,np);}
            if(dx&&maps_[s].empty()){value.SetSize(np);value.UseDevice(true);value=0.0;}
            else laws_[s]->data().response->evaluate(input,dx?&direction:nullptr,np,nq,attributes,1,value);
            const auto* v=value.Read();auto* out=y.ReadWrite();
            mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){if(slots[q/nq]==s)out[q]=v[q];});
        }
    }
private:
    std::vector<std::shared_ptr<ScalarMaterialResponse>> laws_;
    std::vector<QuantityContract> inputs_;
    mfem::Array<int> slots_;
    std::vector<std::vector<int>> maps_;
};

struct MaterialNode {
    std::shared_ptr<ScalarMaterialResponse> material;
    std::vector<int> slots;
    std::vector<double> values;
    std::vector<bool> active;
    bool differentiate=false;
};
class MaterialLinearization final:public LocalLinearization {
public:
    MaterialLinearization(std::shared_ptr<const LocalResponse> physics,int reads,
        const std::vector<MaterialNode>& nodes,const mfem::Vector& base,int np,int nq,
        const mfem::Array<int>& attributes,int outputs)
        :physics_(std::move(physics)),reads_(reads),nodes_(static_cast<int>(nodes.size())),np_(np),nq_(nq),outputs_(outputs),
         input_size_(base.Size()),attributes_(attributes) {
        PerformanceScope measured("material.linearization_build");
        attributes_.UseDevice();rows_.SetSize(nodes.size()+1);
        auto* rows=rows_.HostWrite();rows[0]=0;std::vector<int> slots;
        for(std::size_t j=0;j<nodes.size();++j){for(std::size_t c=0;c<nodes[j].slots.size();++c)if(nodes[j].active[c])slots.push_back(nodes[j].slots[c]);rows[j+1]=slots.size();}
        rows_host_.assign(rows,rows+rows_.Size());
        slots_host_=slots;
        slots_.SetSize(slots.size());std::copy(slots.begin(),slots.end(),slots_.HostWrite());rows_.UseDevice();slots_.UseDevice();
        composed_.SetSize(np*(reads+nodes.size()));composed_.UseDevice(true);composed_.Write();
        partials_.SetSize(np*slots.size());partials_.UseDevice(true);if(partials_.Size())partials_.Write();
        for(int c=0;c<reads;++c)channel(base,c,composed_,c,np);
        int partial=0;
        for(std::size_t j=0;j<nodes.size();++j){const auto& node=nodes[j];
            mfem::Vector input(np*node.slots.size()),direction(input.Size()),value,derivative;
            input.UseDevice(true);direction.UseDevice(true);if(input.Size())input.Write();
            for(std::size_t c=0;c<node.slots.size();++c){if(node.slots[c]<0)constant(input,c,np,node.values[c]);else channel(base,node.slots[c],input,c,np);}
            // The material's ordinary value/range checks remain active here and
            // on every residual/trial evaluation. No derivative is synthesized.
            node.material->data().response->evaluate(input,nullptr,np,nq,attributes_,1,value);channel(value,0,composed_,reads+j,np);
            for(std::size_t c=0;c<node.slots.size();++c)if(node.active[c]){
                direction=0.0;constant(direction,c,np,1.0);
                node.material->data().response->evaluate(input,&direction,np,nq,attributes_,1,derivative);
                channel(derivative,0,partials_,partial++,np);
            }
        }
        delta_.SetSize(composed_.Size());delta_.UseDevice(true);
    }
    void apply(const mfem::Vector& direction,mfem::Vector& result)const override {
        PerformanceScope measured("material.linearization_apply");
        if(direction.Size()!=input_size_)throw std::runtime_error("Material tangent direction layout changed; establish a new base");
        const auto* dx=direction.Read();const auto* derivatives=partials_.Read();
        auto* delta=delta_.Write();
        const int reads=reads_,np=np_;
        if(reads*np>0) {
            mfem::forall(reads*np,[=] MFEM_HOST_DEVICE(int i){delta[i]=dx[i];});
        }
        for(int m=0;m<nodes_;++m) {
            const int begin=rows_host_[m],end=rows_host_[m+1];
            double* dst=delta+(reads+m)*np;
            if(begin==end) {
                mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){dst[q]=0.0;});
            } else if(begin+1==end) {
                const double* d0=derivatives+begin*np;
                const double* s0=dx+slots_host_[begin]*np;
                mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){dst[q]=d0[q]*s0[q];});
            } else if(begin+2==end) {
                const double* d0=derivatives+begin*np;
                const double* d1=derivatives+(begin+1)*np;
                const double* s0=dx+slots_host_[begin]*np;
                const double* s1=dx+slots_host_[begin+1]*np;
                mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){dst[q]=d0[q]*s0[q]+d1[q]*s1[q];});
            } else {
                const auto* rows=rows_.Read();const auto* slots=slots_.Read();
                mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){
                    double value=0.0;
                    for(int k=rows[m];k<rows[m+1];++k)value+=derivatives[k*np+q]*dx[slots[k]*np+q];
                    dst[q]=value;
                });
            }
        }
        physics_->evaluate(composed_,&delta_,np_,nq_,attributes_,outputs_,result);
    }
private:
    std::shared_ptr<const LocalResponse> physics_;
    int reads_,nodes_,np_,nq_,outputs_,input_size_;
    mfem::Array<int> attributes_,rows_,slots_;
    std::vector<int> rows_host_,slots_host_;
    mfem::Vector composed_,partials_;
    mutable mfem::Vector delta_;
};

class MaterialComposition final:public LocalResponse {
public:
    using Node=MaterialNode;
    MaterialComposition(std::shared_ptr<const LocalResponse> physics,int reads,std::vector<Node> nodes)
        :physics_(std::move(physics)),reads_(reads),nodes_(std::move(nodes)){}
    std::unique_ptr<LocalLinearization> linearize(const mfem::Vector& base,int np,int nq,
        const mfem::Array<int>& attributes,int outputs)const override {
        return std::make_unique<MaterialLinearization>(physics_,reads_,nodes_,base,np,nq,attributes,outputs);
    }
    std::uint64_t dataRevision()const override {std::uint64_t v=physics_->dataRevision();for(const auto& n:nodes_)v=mix(v,n.material->revision());return v;}
    std::shared_ptr<const LocalResponse> snapshot()const override {
        auto nodes=nodes_;for(auto& n:nodes)n.material=n.material->frozen();
        return std::make_shared<MaterialComposition>(captured(physics_),reads_,std::move(nodes));
    }
    void evaluatePoint(const double* x,int e,int a,double* y)const override {
        std::vector<double> composed(reads_+nodes_.size());std::copy(x,x+reads_,composed.begin());
        for(std::size_t i=0;i<nodes_.size();++i){const auto& n=nodes_[i];std::vector<double> in(n.slots.size());
            for(std::size_t c=0;c<in.size();++c)in[c]=n.slots[c]<0?n.values[c]:x[n.slots[c]];
            n.material->data().response->evaluatePoint(in.data(),e,a,&composed[reads_+i]);}
        physics_->evaluatePoint(composed.data(),e,a,y);
    }
    void evaluate(const mfem::Vector& x,const mfem::Vector* dx,int np,int nq,
        const mfem::Array<int>& attributes,int outputs,mfem::Vector& y)const override {
        mfem::Vector composed(np*(reads_+nodes_.size())),delta(composed.Size());composed.UseDevice(true);delta.UseDevice(true);
        for(int c=0;c<reads_;++c){channel(x,c,composed,c,np);if(dx)channel(*dx,c,delta,c,np);}
        for(int j=0;j<static_cast<int>(nodes_.size());++j) {
            const auto& n=nodes_[j];mfem::Vector in(np*n.slots.size()),din(in.Size()),value,dvalue;in.UseDevice(true);din.UseDevice(true);
            for(int c=0;c<static_cast<int>(n.slots.size());++c) {
                if(n.slots[c]<0){constant(in,c,np,n.values[c]);if(dx)constant(din,c,np,0.0);}
                else {channel(x,n.slots[c],in,c,np);if(dx)channel(*dx,n.slots[c],din,c,np);}
            }
            n.material->data().response->evaluate(in,nullptr,np,nq,attributes,1,value);channel(value,0,composed,reads_+j,np);
            if(dx) {
                if(n.differentiate)n.material->data().response->evaluate(in,&din,np,nq,attributes,1,dvalue);
                else {dvalue.SetSize(np);dvalue.UseDevice(true);dvalue=0.0;}
                channel(dvalue,0,delta,reads_+j,np);
            }
        }
        physics_->evaluate(composed,dx?&delta:nullptr,np,nq,attributes,outputs,y);
    }
private:
    std::shared_ptr<const LocalResponse> physics_;int reads_;std::vector<Node> nodes_;
};
}

namespace {
class CompiledMaterialProduct final : public LocalResponse {
public:
    CompiledMaterialProduct(std::shared_ptr<ScalarMaterialResponse> material,
        ScalarProductBinding binding, std::shared_ptr<const LocalResponse> fallback)
        : material_(std::move(material)), binding_(binding), fallback_(std::move(fallback)) {}
    std::uint64_t dataRevision() const override { return material_->revision(); }
    bool compiledScalarProduct() const override { return true; }
    std::unique_ptr<LocalLinearization> linearize(const mfem::Vector& base, int np, int nq,
        const mfem::Array<int>& attributes, int outputs) const override {
        // Residual fusion must not discard the immutable-base partial cache.
        // Both paths consume the same material value/direction declaration.
        return fallback_->linearize(base, np, nq, attributes, outputs);
    }
    std::shared_ptr<const LocalResponse> snapshot() const override {
        return std::make_shared<CompiledMaterialProduct>(material_->frozen(), binding_, captured(fallback_));
    }
    void evaluatePoint(const double* x, int e, int a, double* y) const override {
        execution().evaluatePoint(x, e, a, y);
    }
    void evaluate(const mfem::Vector& x, const mfem::Vector* dx, int np, int nq,
                  const mfem::Array<int>& a, int outputs, mfem::Vector& y) const override {
        PerformanceScope measured("material.compiled_product");
        execution().evaluate(x, dx, np, nq, a, outputs, y);
    }
private:
    const LocalResponse& execution() const {
        const auto revision = material_->revision();
        if (!compiled_ || revision != revision_) {
            compiled_ = material_->data().response->compileScalarProduct(binding_);
            if (!compiled_) compiled_ = fallback_;
            revision_ = revision;
        }
        return *compiled_;
    }
    std::shared_ptr<ScalarMaterialResponse> material_;
    ScalarProductBinding binding_;
    std::shared_ptr<const LocalResponse> fallback_;
    mutable std::shared_ptr<const LocalResponse> compiled_;
    mutable std::uint64_t revision_ = 0;
};
}

ScalarMaterialResponse::ScalarMaterialResponse(std::vector<QuantityContract> inputs,QuantityContract output,Data data,DerivativeCapability derivative)
    :inputs_(std::move(inputs)),output_(std::move(output)),data_(std::move(data)),derivative_(derivative) {
    if(!data_.response||data_.identity.empty()||output_.quantity.empty()||output_.unit.empty()||output_.components!=1)throw std::runtime_error("Scalar material requires response, data identity and output quantity/unit");
    std::set<std::string> names;
    for(const auto& i:inputs_)if(i.name.empty()||i.quantity.empty()||i.unit.empty()||i.components!=1||!names.insert(i.name).second)
        throw std::runtime_error("Scalar material inputs require unique names, scalar quantities and units");
}
std::uint64_t ScalarMaterialResponse::revision()const{return mix(revision_,data_.response->dataRevision());}
ScalarMaterialResponse::Data ScalarMaterialResponse::checkpoint()const{return {captured(data_.response),data_.identity,data_.formula_revisions};}
void ScalarMaterialResponse::replace(Data data){if(!data.response||data.identity.empty())throw std::runtime_error("Invalid material data replacement");data_=std::move(data);++revision_;}
std::shared_ptr<ScalarMaterialResponse> ScalarMaterialResponse::frozen()const {
    auto out=std::make_shared<ScalarMaterialResponse>(inputs_,output_,checkpoint(),derivative_);out->revision_=revision_;return out;
}
void validateQuantity(const QuantityContract& q,const std::string& name,const FieldRegistry& fields) {
    const auto& f=fields.get(name);const auto& d=f.descriptor();
    const auto& space=f.space();const auto* element=space.GetTypicalFE();
    if(q.components!=1||d.components!=q.components||space.GetVDim()!=1||!element||element->GetRangeType()!=mfem::FiniteElement::SCALAR||
       std::find(q.families.begin(),q.families.end(),d.family)==q.families.end())
        throw std::runtime_error("Field space/component mismatch for quantity "+q.name+": "+name);
    if(!q.unit.empty()&&canonicalUnit(d.unit)!=canonicalUnit(q.unit))throw std::runtime_error("Field unit mismatch for quantity "+q.name+": "+name);
    if(!q.quantity.empty()&&d.quantity!=q.quantity)throw std::runtime_error("Field physical quantity mismatch for "+q.name+": "+name);
}
MaterialUse bindScalarMaterial(std::string name,std::shared_ptr<ScalarMaterialResponse> material,
    const std::map<std::string,MaterialStateConfig>& bindings,const FieldRegistry& fields) {
    if(!material)throw std::runtime_error("Material provider does not expose a scalar response: "+name);
    MaterialUse use;use.name=std::move(name);use.material=std::move(material);
    for(const auto& q:use.material->inputs()) {
        auto it=bindings.find(q.name);if(it==bindings.end())throw std::runtime_error("Missing material input binding: "+q.name);
        const auto& b=it->second;MaterialInputBinding in;in.value=b.value;
        if(canonicalUnit(b.unit)!=canonicalUnit(q.unit)||b.component!=0)throw std::runtime_error("Material input unit/component mismatch: "+q.name);
        if(!b.coupling.empty())throw std::runtime_error("Scalar material transfer-buffer binding is not supported; bind an explicit same-mesh field: "+q.name);
        if(b.value) {if(!b.field.empty()||!std::isfinite(*b.value))throw std::runtime_error("Invalid uniform material input: "+q.name);}
        else {
            validateQuantity(q,b.field,fields);in.read.field=b.field;in.read.input=q.name;in.read.quantity=q.quantity;in.read.unit=q.unit;
            if(b.time_level=="current")in.read.level=StateLevel::Current;
            else if(b.time_level=="snapshot")in.read.level=StateLevel::Snapshot;
            else if(b.time_level=="accepted")in.read.level=StateLevel::Accepted;
            else throw std::runtime_error("Unsupported scalar material state level: "+b.time_level);
            const std::string refresh=in.read.level==StateLevel::Current?"evaluation":in.read.level==StateLevel::Accepted?"accepted":"subsolve";
            // Snapshot remains frozen within the subsolve. per_iteration also
            // declares its feedback edge to the existing outer scheduler.
            const bool iterative_snapshot=in.read.level==StateLevel::Snapshot&&b.refresh=="per_iteration";
            if(!b.refresh.empty()&&b.refresh!=refresh&&!iterative_snapshot)throw std::runtime_error("Material input refresh conflicts with state layer: "+q.name);
            in.read.refresh=iterative_snapshot?b.refresh:refresh;
        }
        validateDirectBinding(b);
        use.inputs.emplace(q.name,std::move(in));
    }
    for(const auto& b:bindings)if(!use.inputs.count(b.first))throw std::runtime_error("Unknown material input binding: "+b.first);
    return use;
}
std::shared_ptr<ScalarMaterialResponse> regionalScalarMaterial(std::vector<std::shared_ptr<ScalarMaterialResponse>> laws,const std::vector<int>& slots) {
    if(laws.empty())throw std::runtime_error("Empty regional scalar material");
    std::vector<QuantityContract> inputs;auto output=laws.front()->output();auto capability=DerivativeCapability::Analytic;std::string identity;
    for(const auto& law:laws) {
        if(law->output().quantity!=output.quantity||canonicalUnit(law->output().unit)!=canonicalUnit(output.unit))throw std::runtime_error("Regional material output quantity/unit mismatch");
        identity+=law->data().identity+";";
        if(!law->inputs().empty()&&law->derivative()!=DerivativeCapability::Analytic)capability=DerivativeCapability::Unavailable;
        for(const auto& q:law->inputs()) {auto it=std::find_if(inputs.begin(),inputs.end(),[&](const auto& i){return i.name==q.name;});
            if(it==inputs.end())inputs.push_back(q);else if(it->quantity!=q.quantity||canonicalUnit(it->unit)!=canonicalUnit(q.unit))throw std::runtime_error("Regional material input mismatch: "+q.name);}
    }
    std::map<std::string,std::string> revisions;
    for(const auto& law:laws)for(const auto& v:law->data().formula_revisions) {
        const auto added=revisions.emplace(v);if(!added.second&&added.first->second!=v.second)throw std::runtime_error("Conflicting material formula revision: "+v.first);
    }
    for(int s:slots){if(s<0||s>=static_cast<int>(laws.size()))throw std::runtime_error("Regional material slot out of bounds");identity+=std::to_string(s)+",";}
    return std::make_shared<ScalarMaterialResponse>(inputs,output,ScalarMaterialResponse::Data{std::make_shared<RegionalResponse>(laws,inputs,slots),identity,revisions},capability);
}
MaterialUse bindScalarProperty(const SystemConfig& config,const std::string& property,const std::string& target,
    const MaterialRuntime& materials,const FieldRegistry& fields,bool boundary) {
    const auto& regions=materials.map(config.material_map);if(regions.mesh()!=fields.get(target).space().GetMesh())throw std::runtime_error("Material map and target field mesh mismatch");
    std::vector<std::shared_ptr<ScalarMaterialResponse>> laws;
    for(const auto& name:regions.materialNames()) {
        const auto& binding=materials.catalog.get(name).properties.at({property,1});auto provider=materials.providers.resolve(binding.provider);provider->validateBinding(binding);
        if(!provider->supports(PropertyExecution::DeviceNative)||binding.preferred_execution.value_or(PropertyExecution::DeviceNative)!=PropertyExecution::DeviceNative)throw std::runtime_error("Analytic scalar material path requires device_native execution: "+provider->name());
        auto law=provider->scalarResponse(binding);if(!law)throw std::runtime_error("Provider lacks scalar material response: "+provider->name());
        if(canonicalUnit(law->output().unit)!=canonicalUnit(binding.unit.text)||law->output().quantity!=property)throw std::runtime_error("Material output contract differs from property binding: "+property);
        const auto declared=provider->dependencies();
        if(declared.size()!=law->inputs().size())throw std::runtime_error("Material scalar input contract differs from provider dependencies: "+provider->name());
        for(const auto& input:law->inputs()){auto dep=std::find_if(declared.begin(),declared.end(),[&](const auto& d){return d.key.name==input.name&&canonicalUnit(d.unit.text)==canonicalUnit(input.unit);});if(dep==declared.end())throw std::runtime_error("Material input quantity/unit differs from provider dependency: "+input.name);}
        std::ostringstream identity;detail::addBindingIdentity(identity,binding,*provider);
        const auto& descriptor=materials.providers.descriptors.property(binding.key);const double limit=std::numeric_limits<double>::max();
        auto source=law;law=std::make_shared<ScalarMaterialResponse>(source->inputs(),source->output(),ScalarMaterialResponse::Data{
            std::make_shared<BoundMaterialResponse>(source,descriptor.strictly_positive,binding.valid_range?binding.valid_range->minimum:-limit,binding.valid_range?binding.valid_range->maximum:limit),
            materials.propertyIdentity(config.material_map,{property,1})+"/"+provider->dataHash()+"/"+detail::hashText(identity.str()),source->data().formula_revisions},source->derivative());
        laws.push_back(std::move(law));
    }
    auto slots=regions.materialSlots();
    if(boundary) {
        const auto volume_slots=slots;auto* mesh=fields.get(target).space().GetMesh();
        slots.resize(mesh->GetNBE());
        for(int face=0;face<mesh->GetNBE();++face) {
            int element,info;mesh->GetBdrElementAdjacentElement(face,element,info);
            slots[face]=volume_slots.at(element);
        }
    }
    auto response=regionalScalarMaterial(std::move(laws),slots);auto bindings=config.material_state;
    return bindScalarMaterial(property,std::move(response),bindings,fields);
}
std::string materialUseIdentity(const MaterialUse& use) {
    std::ostringstream out;out << std::hexfloat << "material-use-v1|" << std::quoted(use.name)
        << '|' << std::quoted(use.material->data().identity) << '|' << int(use.material->derivative());
    const auto quantity=[&](const QuantityContract& q) {
        out << '|' << std::quoted(q.name) << ':' << std::quoted(q.quantity) << ':'
            << std::quoted(canonicalUnit(q.unit)) << ':' << q.components;
        for(const auto& family:q.families)out << ':' << std::quoted(family);
    };
    quantity(use.material->output());
    for(const auto& q:use.material->inputs()) {
        quantity(q);const auto& b=use.inputs.at(q.name);out << '|' << bool(b.value);
        if(b.value)out << ':' << *b.value;
        else out << ':' << std::quoted(b.read.field) << ':' << int(b.read.level) << ':'
            << int(b.read.channel) << ':' << b.read.component << ':' << std::quoted(b.read.refresh);
    }
    for(const auto& [name,revision]:use.material->data().formula_revisions)
        out << '|' << std::quoted(name) << ':' << std::quoted(revision);
    return detail::hashText(out.str());
}
std::vector<FieldRead> materialFieldReads(const LocalContribution& c) {
    auto reads=c.reads;
    for(const auto& use:c.materials) {
        if(!use.material)throw std::runtime_error("Null scalar material in "+c.name);
        for(const auto& q:use.material->inputs()) {const auto& b=inputBinding(use,q.name);if(b.value)continue;auto r=b.read;
            r.input=use.name+"."+q.name;r.provider_identity=use.material->data().identity;r.derivative=use.material->derivative();reads.push_back(std::move(r));}
    }
    return reads;
}
LocalContribution lowerMaterialContribution(LocalContribution c,const FieldRegistry& fields) {
    if(c.materials.empty())return c;
    if(!c.response)throw std::runtime_error("Material contribution needs a physics response: "+c.name);
    const int physics_reads=c.reads.size();std::vector<MaterialComposition::Node> nodes;int slot=physics_reads;
    const bool complete_physics_dependencies=c.affine||!c.nonlinear_pairs.empty();
    std::set<std::string> names;
    for(const auto& use:c.materials) {
        if(use.name.empty()||!names.insert(use.name).second)throw std::runtime_error("Material use requires unique name: "+c.name);
        MaterialComposition::Node n;n.material=use.material;
        for(const auto& q:use.material->inputs()) {
            const auto& binding=inputBinding(use,q.name);n.slots.push_back(binding.value?-1:slot++);n.values.push_back(binding.value.value_or(0.0));n.active.push_back(!binding.value&&binding.read.level==StateLevel::Current);
            if(!binding.value){validateQuantity(q,binding.read.field,fields);n.differentiate=n.differentiate||binding.read.level==StateLevel::Current;}
        }
        if(use.inputs.size()!=use.material->inputs().size())throw std::runtime_error("Material input count mismatch: "+use.name);
        if(n.differentiate&&use.material->derivative()!=DerivativeCapability::Analytic)throw std::runtime_error("Current material dependency requires analytic derivative: "+use.name+"; select snapshot/accepted explicitly to freeze");
        if(n.differentiate){
            if(complete_physics_dependencies)for(std::size_t i=0;i<n.slots.size();++i) {
                const auto& b=inputBinding(use,use.material->inputs()[i].name);
                if(n.slots[i]>=0&&b.read.level==StateLevel::Current)c.nonlinear_pairs.push_back({n.slots[i],n.slots[i]});
            }
            else c.nonlinear_pairs.clear();
            c.affine=false;
        }
        nodes.push_back(std::move(n));
    }
    c.reads = materialFieldReads(c);
    const auto form = c.response->scalarProductForm();
    auto generic = std::make_shared<MaterialComposition>(c.response, physics_reads, nodes);
    c.response = generic;
    const char* disabled = std::getenv("NEXUS_DISABLE_SCALAR_PRODUCT_COMPILATION");
    if ((!disabled || std::string(disabled) != "1") && nodes.size() == 1 &&
        !form.factors.empty() && form.factors.size() <= 3 &&
        form.factors.size() == c.tests.size() &&
        nodes[0].slots.size() <= ScalarProductBinding::max_inputs &&
        form.coefficient_channel == physics_reads) {
        ScalarProductBinding binding;
        binding.scale = form.scale;
        binding.inputs = nodes[0].slots.size();
        binding.outputs = form.factors.size();
        for (int i = 0; i < binding.inputs; ++i) {
            binding.slots[i] = nodes[0].slots[i];
            binding.constants[i] = nodes[0].values[i];
            binding.active[i] = nodes[0].active[i];
        }
        for (int i = 0; i < binding.outputs; ++i) {
            binding.factors[i] = form.factors[i];
            if (binding.factors[i] < 0 || binding.factors[i] >= physics_reads)
                throw std::runtime_error("Scalar product refers to a missing physical input");
        }
        if (nodes[0].material->data().response->compileScalarProduct(binding))
            c.response = std::make_shared<CompiledMaterialProduct>(nodes[0].material, binding, generic);
    }
    c.materials.clear();
    return c;
}
}
