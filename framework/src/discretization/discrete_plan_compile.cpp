#include "discrete_plan_impl.hpp"

namespace Nexus {
namespace {
const mfem::IntegrationRule& localRule(const LocalContribution& spec, Field& field, int order) {
    const auto geometry=spec.boundary?field.space().GetMesh()->GetTypicalFaceGeometry():field.space().GetTypicalFE()->GetGeomType();
    if(spec.integration_rule=="gauss")return mfem::IntRules.Get(geometry,spec.integration_order>=0?spec.integration_order:3*order+2);
    if(spec.integration_rule!="nodal"||spec.integration_order!=-1)throw std::runtime_error("Invalid local quadrature selection: "+spec.name);
    if(geometry!=mfem::Geometry::SEGMENT&&geometry!=mfem::Geometry::SQUARE&&geometry!=mfem::Geometry::CUBE)
        throw std::runtime_error("Nodal quadrature requires a tensor element");
    static mfem::IntegrationRules nodal(0,mfem::Quadrature1D::GaussLobatto);
    return nodal.Get(geometry,std::max(1,2*order-1));
}
}

DiscretePlan::Impl::Impl(EquationDefinition definition,FieldRegistry& registry,RuntimeContext& runtime,std::string assembly,
         std::shared_ptr<DiscretePlanCache> cache, std::string identity)
        :definition_(std::move(definition)),registry_(registry),runtime_(runtime),fields_(bindFields(definition_,registry)),
          layout_(fields_,definition_.local_algebra),assembly_(std::move(assembly)),
          cache_(cache?std::move(cache):std::make_shared<DiscretePlanCache>()) {
        identity_=std::move(identity);
        for(const auto* name:{"construction","snapshot","native_compile","action","operator","jvp","residual","recompile","rhs","observation","output_observation","assembled_tangent","preconditioner_refresh","time_refresh","native_cache_hits","native_cache_misses","external_extract","evaluation_build","evaluation_hit"})calls_[name]=0;
        std::set<std::string> identities;
        for(auto spec:definition_.contributions) {
            if(spec.name.empty() || !identities.insert(spec.name).second)
                throw std::runtime_error("Contribution instances need unique nonempty names: "+spec.name);
            Native n;n.spec=std::move(spec);n.row=index(n.spec.test_field);
            if(!n.spec.trial_field.empty()) {
                if(n.spec.trial_state==StateLevel::History)throw std::runtime_error("Use time_derivative for native history");
                if(n.spec.trial_state==StateLevel::Current) {
                    n.column=optionalIndex(n.spec.trial_field);
                    if(n.column<0)throw std::runtime_error("Current trial field is not a group unknown: "+n.spec.trial_field+"; explicitly select snapshot or accepted");
                } else if(n.spec.time_derivative)throw std::runtime_error("Time derivative requires a Current trial field");
            }
            if(n.spec.transpose) {
                if(n.column<0) throw std::runtime_error("A transposed term must have two group unknown fields");
                std::swap(n.row,n.column);
            }
            native_.push_back(std::move(n));
        }
        std::vector<LocalContribution> lowered;
        std::map<std::string,LocalContribution> lowered_metrics;
        for(const auto& spec:definition_.local_contributions) {
            lowered.push_back(lowerMaterialContribution(spec,registry_));
            declareChannels(lowered.back());
        }
        for(const auto& metric:definition_.accepted_metrics) {
            auto spec=lowerMaterialContribution(metric.second,registry_);
            declareChannels(spec);lowered_metrics.emplace(metric.first,std::move(spec));
        }
        for(auto& spec:lowered) {
            if(spec.name.empty() || !identities.insert(spec.name).second)
                throw std::runtime_error("Contribution instances need unique nonempty names: "+spec.name);
            local_.push_back(compileLocal(std::move(spec),true));
        }
        for(auto& metric:lowered_metrics)
            metrics_.emplace(metric.first,compileLocal(std::move(metric.second),false));
        compileStabilizations();
        compileCpuTiledPlan();
        for(const auto& l:local_)for(const auto& r:l.binding->spec.reads){accepted_reads_=accepted_reads_||r.level==StateLevel::Accepted;snapshot_reads_=snapshot_reads_||r.level==StateLevel::Snapshot;}
        for(const auto& metric:metrics_)for(const auto& r:metric.second.binding->spec.reads){accepted_reads_=accepted_reads_||r.level==StateLevel::Accepted;snapshot_reads_=snapshot_reads_||r.level==StateLevel::Snapshot;}
        if(accepted_reads_)gather(state_.accepted);
        if(!definition_.lifecycle&&!definition_.defer_compilation)snapshotExternal();
        for(const auto& spec:definition_.structured_contributions) {
            if(spec.name.empty()||!identities.insert(spec.name).second)throw std::runtime_error("Structured contribution needs a unique identity");
            Structured s;s.spec=spec;std::vector<Field*> fields;
            for(const auto& name:spec.fields){s.indices.push_back(index(name));fields.push_back(&registry_.get(name));}
            if(fields.empty())throw std::runtime_error("Structured coupling requires fields");
            for(auto* field:fields)if(field->descriptor().family!=fields.front()->descriptor().family || field->descriptor().order!=fields.front()->descriptor().order || field->space().GetMesh()!=fields.front()->space().GetMesh())
                throw std::runtime_error("Structured coupling requires equivalent field spaces");
            s.storage=std::make_shared<AssemblyResult>(fields);s.offsets=s.storage->layout().trueOffsets();
            if(layout_.localAlgebra())s.offsets=s.storage->layout().localOffsets();
            std::ostringstream signature;signature<<fields.front()->space().GetMesh()<<':'<<fields.front()->space().FEColl()->Name()<<':'<<fields.front()->space().GetSequence()<<':'<<fields.front()->space().GetMesh()->GetNodesSequence()<<':'<<assembly_<<':'<<spec.regions;
            for(int region:spec.attribute_region)signature<<':'<<region;
            const auto key=signature.str();std::vector<mfem::Operator*> mass;
            auto found=cache_->mass_entries.find(key);
            if(found!=cache_->mass_entries.end())if(auto storage=found->second.storage.lock()){s.storage=std::move(storage);mass=found->second.operators;}
            if(mass.empty()){mass=s.storage->materialMassOperators(*fields.front(),assembly_,spec.regions,spec.attribute_region);cache_->mass_entries[key]={s.storage,mass};}
            s.region_mass=mass;
            if(!spec.left.empty()||!spec.right.empty())s.op=&s.storage->composeRankOne(s.offsets,mass,spec.left,spec.right,spec.fp32);
            else s.op=&s.storage->composeBatched(s.offsets,{},mass,spec.coupling,spec.fp32);
            structured_.push_back(std::move(s));
        }
        for(const auto& observable:definition_.integral_observables) {
            // Integrals only touch their declared rows. Retain shared load
            // storage instead of constructing a full-system RHS per observable.
            for(const auto& c:observable.second) {
                if(c.kind!=NumericalTerm::Source)throw std::runtime_error("An integral observable requires scalar weight/source terms");
                Native weight;weight.spec=c;weight.row=index(c.test_field);
                compileNative(weight);observable_weights_[observable.first].push_back(std::move(weight));
                ++calls_["observable_compile"];
            }
        }
        for(const auto& name:definition_.zero_mean_fields) {
            const int i=index(name);mfem::ConstantCoefficient one(1.0);
            auto gf=gridFunction(*fields_[i]);gf->ProjectCoefficient(one);
            mfem::Vector z;gf->GetTrueDofs(z);
            auto store=std::make_unique<AssemblyResult>(std::vector<Field*>{fields_[i]});
            auto& load=store->linear(*fields_[i]);load.AddDomainIntegrator(new mfem::DomainLFIntegrator(one));
            mfem::Vector weights(store->assembleLoad(load,runtime_.memoryType()));
            gauges_.push_back({i,std::move(z),std::move(weights)});
        }
        structure_signature_=structureSignature();
        affine_operator_=std::make_unique<ActionOperator>(size(),[this](const auto& x,auto& y){++calls_["operator"];action(x,y);});
    }

std::string DiscretePlan::Impl::structureSignature()const {
        std::set<std::string> names(definition_.fields.begin(),definition_.fields.end());
        for(const auto& l:definition_.local_contributions)for(const auto& r:materialFieldReads(l))names.insert(r.field);
        for(const auto& n:definition_.contributions)if(!n.trial_field.empty())names.insert(n.trial_field);
        for(const auto& m:definition_.accepted_metrics) {
            names.insert(m.second.test_field);
            if(!m.second.output_field.empty())names.insert(m.second.output_field);
            for(const auto& r:materialFieldReads(m.second))names.insert(r.field);
        }
        std::ostringstream out;
        for(const auto& name:names){auto& f=registry_.get(name);auto& s=f.space();auto& mesh=*s.GetMesh();out<<name<<':'<<&s<<':'<<f.externalGeneration()<<':'<<s.GetSequence()<<':'<<s.GetVSize()<<':'<<s.GetTrueVSize()<<':'<<mesh.GetSequence()<<':'<<mesh.GetNodesSequence()<<';';}
        return out.str();
    }

int DiscretePlan::Impl::size()const{return layout_.algebraOffsets().Last();}

int DiscretePlan::Impl::optionalIndex(const std::string& name)const {
        const auto& names=layout_.fieldNames();auto it=std::find(names.begin(),names.end(),name);
        return it==names.end()?-1:static_cast<int>(it-names.begin());
    }

int DiscretePlan::Impl::index(const std::string& name)const {
        int i=optionalIndex(name);if(i<0)throw std::runtime_error("No equation row for field "+name);return i;
    }

void DiscretePlan::Impl::declareChannels(const LocalContribution& spec) {
        auto& test=registry_.get(spec.test_field);int order=test.descriptor().order;
        for(const auto& read:spec.reads)order=std::max(order,registry_.get(read.field).descriptor().order);
        const auto& rule=localRule(spec,test,order);
        auto& test_gradient=gradient_demands_[{&test.space(),&rule}];
        for(const auto& channel:spec.tests)test_gradient=test_gradient||channel.channel==EvaluationChannel::Gradient;
        for(const auto& read:spec.reads) {
            auto& field=registry_.get(read.field);
            auto& channels=input_demands_[{&field,&rule,read.level,spec.boundary}];
            auto add=[&](EvaluationChannel channel,int component) {
                if(std::none_of(channels.begin(),channels.end(),[&](const auto& c){return c.channel==channel&&c.component==component;}))
                    channels.push_back({channel,component});
                auto& gradients=gradient_demands_[{&field.space(),&rule}];
                gradients=gradients||channel==EvaluationChannel::Gradient;
            };
            if(demand_channels_)add(read.channel,read.component);
            else {
                const int dim=field.space().GetMesh()->SpaceDimension();
                if(field.space().GetTypicalFE()->GetRangeType()==mfem::FiniteElement::VECTOR) {
                    for(int d=0;d<dim;++d)add(EvaluationChannel::Value,d);add(EvaluationChannel::Divergence,0);
                } else {
                    add(EvaluationChannel::Value,0);for(int d=0;d<dim;++d)add(EvaluationChannel::Gradient,d);
                }
            }
        }
    }

const VolumeQuadrature* DiscretePlan::Impl::basis(Field& field,const mfem::IntegrationRule& rule,
                                  const std::vector<TestChannel>& channels, bool boundary) {
        std::vector<std::pair<int,int>> channel_key;
        for(const auto& c:channels)channel_key.emplace_back(static_cast<int>(c.channel),c.component);
        const auto key=std::make_tuple(&field,&rule,channel_key,boundary);
        auto it=bases_.find(key);if(it!=bases_.end())return it->second.get();
        std::shared_ptr<const H1QuadratureData> shared;
        if (!boundary) {
            const auto data_key=std::make_pair(&field.space(), &rule);
            auto data=h1_data_.find(data_key);
            if(data==h1_data_.end()) {
                data=h1_data_.emplace(data_key,VolumeQuadrature::sharedData(field.space(),rule,gradient_demands_.at(data_key))).first;
                if(data->second)++calls_["h1_data_build"];
            } else if(data->second)++calls_["h1_data_hit"];
            shared=data->second;
        }
        auto value=std::make_unique<VolumeQuadrature>(field.space(),rule,channels,shared,boundary);
        auto* borrowed=value.get();bases_.emplace(key,std::move(value));return borrowed;
    }

DiscretePlan::Impl::Local DiscretePlan::Impl::compileLocal(LocalContribution spec,bool execution) {
        if (spec.response && spec.response->compiledScalarProduct()) ++calls_["compiled_scalar_product"];
        if(!spec.response || spec.tests.empty())throw std::runtime_error("Local contribution needs a response and test channels: "+spec.name);
        if(spec.time_derivative) {
            if(spec.boundary||spec.tests.size()!=1||spec.tests.front().channel!=EvaluationChannel::Value||spec.tests.front().component!=0)
                throw std::runtime_error("Local storage requires one scalar volume Value test: "+spec.name);
            for(const auto& r:spec.reads)if(r.level!=StateLevel::Current&&r.level!=StateLevel::Snapshot)
                throw std::runtime_error("Local storage takes Current/Snapshot inputs; its accepted response history is managed by BDF1: "+spec.name);
        }
        LocalBinding result;result.spec=std::move(spec);result.row=optionalIndex(result.spec.test_field);
        if(execution && result.row<0)throw std::runtime_error("No equation row for field "+result.spec.test_field);
        auto& test=registry_.get(result.spec.test_field);int order=test.descriptor().order;
        if(!result.spec.output_field.empty()) {
            if(execution || !result.spec.integral || result.spec.boundary || result.spec.output_field!=result.spec.test_field ||
               test.descriptor().family!="L2" || test.descriptor().order!=0 || result.spec.tests.size()!=1 ||
               result.spec.tests[0].channel!=EvaluationChannel::Value || result.row>=0)
                throw std::runtime_error("Derived output requires a distinct scalar L2 order-zero volume test/output field");
        }
        for(const auto& read:result.spec.reads) {
            auto& field=registry_.get(read.field);
            if(field.space().GetMesh()!=test.space().GetMesh())
                throw std::runtime_error("Local contribution "+result.spec.name+" requires same-mesh reads");
            order=std::max(order,field.descriptor().order);
        }
        const auto& rule=localRule(result.spec,test,order);
        result.test=basis(test,rule,result.spec.tests,result.spec.boundary);
        result.rule=&rule;
        if(!result.spec.attributes.empty()) {
            result.region_mask.SetSize((result.spec.boundary ? test.space().GetMesh()->bdr_attributes.Max() : test.space().GetMesh()->attributes.Max())+1);result.region_mask=0;
            for(int a:result.spec.attributes) {
                if(a<=0||a>=result.region_mask.Size())throw std::runtime_error("Invalid local contribution region");
                result.region_mask[a]=1;
            }
            for(int a:result.test->regionAttributes())if(!result.region_mask[a])result.region_restricted=true;
            result.region_mask.UseDevice();++calls_["region_mask_builds"];
        }
        for(const auto& read:result.spec.reads) {
            if(read.level==StateLevel::History)
                throw std::runtime_error("Read historical fields through a time-derivative contribution: "+result.spec.name);
            auto& field=registry_.get(read.field);std::vector<TestChannel> channels;
            if(execution&&read.level==StateLevel::Current&&optionalIndex(read.field)<0)throw std::runtime_error("Current field dependency is not a group unknown: "+read.field+"; explicitly select snapshot or accepted");
            const int dim=field.space().GetMesh()->SpaceDimension();
            const bool vector=field.space().GetTypicalFE()->GetRangeType()==mfem::FiniteElement::VECTOR;
            if(read.component<0 || (read.channel==EvaluationChannel::Value&&read.component>=(vector?dim:1)) ||
               (read.channel==EvaluationChannel::Gradient&&(vector||read.component>=dim)) ||
               (read.channel==EvaluationChannel::Divergence&&(!vector||read.component!=0)))
                throw std::runtime_error("Unsupported read channel/component in "+result.spec.name+": "+read.field);
            channels=input_demands_.at(std::make_tuple(&field,&rule,read.level,result.spec.boundary));
            auto selected=std::find_if(channels.begin(),channels.end(),[&](const auto& c){
                return c.channel==read.channel&&c.component==read.component;
            });
            if(selected==channels.end())throw std::logic_error("Missing compiled input channel");
            result.input_channels.push_back(static_cast<int>(selected-channels.begin()));
            result.source_indices.push_back(optionalIndex(read.field));
            result.inputs.push_back(basis(field,rule,channels,result.spec.boundary));
        }
        // Group only identical source views AND state levels. In particular,
        // Current, Snapshot and Accepted may contain deliberately different data.
        for(int c=0;c<static_cast<int>(result.spec.reads.size());++c) {
            auto group=std::find_if(result.read_groups.begin(),result.read_groups.end(),[&](const auto& g){
                return result.inputs[g.first]==result.inputs[c] &&
                       result.spec.reads[g.first].level==result.spec.reads[c].level;
            });
            if(group==result.read_groups.end()) {
                result.read_groups.emplace_back();group=std::prev(result.read_groups.end());group->first=c;
            }
            group->destinations.Append(c);group->channels.Append(result.input_channels[c]);
        }
        if(execution) {
            int group=0;
            for(;group<static_cast<int>(local_groups_.size());++group)
                if(local_groups_[group].row==result.row&&local_groups_[group].test==result.test)break;
            if(group==static_cast<int>(local_groups_.size())) {
                LocalGroup g;g.row=result.row;g.test=result.test;local_groups_.push_back(std::move(g));
            }
            result.group=group;local_groups_[group].members.push_back(local_.size());
        }
        result.direct_direction_view=result.read_groups.size()==1&&!result.inputs.empty()&&
            result.inputs.front()->channels()==static_cast<int>(result.spec.reads.size());
        for(int c=0;c<static_cast<int>(result.spec.reads.size());++c)
            result.direct_direction_view=result.direct_direction_view&&result.input_channels[c]==c&&
                result.source_indices[c]>=0&&result.spec.reads[c].level==StateLevel::Current;
        return {std::make_unique<const LocalBinding>(std::move(result)),{}};
    }
} // namespace Nexus
