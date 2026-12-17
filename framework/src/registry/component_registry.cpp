#include "nexus/config/system_settings.hpp"
#include "nexus/config/case_fingerprint.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/discretization/discrete_plan.hpp"

#include "nexus/config/case_config.hpp"
#include "nexus/config/case_loader.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/coefficient/table_scalar_coefficient.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/system/linear_system.hpp"

#include <stdexcept>
#include <sstream>
#include <iomanip>
#include <cstdlib>
#include <cmath>
#include "nexus/runtime/performance.hpp"
#include "nexus/material/material_unit.hpp"

namespace Nexus {
namespace {
std::vector<DependencyDescriptor> coefficientDependencies(const CoefficientConfig& c,const std::string& system,
    const std::string& target_field,const CouplingGraph& coupling) {
    std::vector<DependencyDescriptor> out;const auto name=c.name.empty()?"inline:"+c.type:c.name;
        for(const auto& item:c.field_dependencies){const auto& d=item.second;DependencyDescriptor r;
            r.source_system=d.system;r.target_system=system;r.source_field=d.field;r.input=item.first;r.origin="coefficient";r.term=name;r.target_field=target_field;
            r.level=dependencyStateLevel(d.time_level);
            const CouplingEdge* edge=nullptr;
            if(!d.input.empty()){edge=&coupling.incoming(system,d.input);r.input=d.input;}
            else {
                const std::string purpose=d.purpose.empty()?"coefficient:"+c.name+":"+item.first:d.purpose;
                for(const auto& candidate:coupling.edges())if(candidate.source_system==d.system&&candidate.target_system==system&&candidate.source_field==d.field&&candidate.purpose==purpose) {
                    if(edge)throw std::runtime_error("Ambiguous coefficient dependency: "+name+"."+item.first);edge=&candidate;
                }
                if(!edge&&d.purpose.empty())for(const auto& candidate:coupling.edges())if(candidate.source_system==d.system&&candidate.target_system==system&&candidate.source_field==d.field) {
                    if(edge)throw std::runtime_error("Ambiguous coefficient dependency: "+name+"."+item.first);edge=&candidate;
                }
            }
            if(edge){r.transfer_identity=edge->identity();r.source_system=edge->source_system;r.source_field=edge->source_field;r.target_field=edge->target_field;r.refresh=edge->frequency;}
            out.push_back(std::move(r));}
        for(const auto& item:c.dependencies)if(!c.field_dependencies.count(item.first)){DependencyDescriptor r;
            r.target_system=system;r.source_field=item.second;r.input=item.first;r.origin="coefficient";r.term=name;r.target_field=target_field;
            r.level=StateLevel::Snapshot;
            bool matched=false;
            for(const auto& edge:coupling.edges())if(edge.target_system==system&&(edge.source_field==item.second||edge.source_system==item.second)) {
                auto bound=r;bound.transfer_identity=edge.identity();bound.source_system=edge.source_system;bound.source_field=edge.source_field;bound.target_field=edge.target_field;bound.refresh=edge.frequency;
                out.push_back(std::move(bound));matched=true;
            }
            if(!matched)out.push_back(std::move(r));}
    return out;
}
void require(const std::set<std::string>& values, const std::string& value, const char* category)
{
    if (!values.count(value)) { throw std::runtime_error("Unknown " + std::string(category) + ": " + value); }
}

const CouplingEdge& resolveFieldDependency(const CoefficientConfig& config,
                                           const std::string& axis,
                                           const std::string& target_system,
                                           const CouplingGraph& coupling)
{
    std::string field;
    const auto shorthand = config.dependencies.find(axis);
    if (shorthand != config.dependencies.end()) field = shorthand->second;
    if (field.empty()) throw std::runtime_error("Coefficient dependency has no field: " + axis);
    const CouplingEdge* match = nullptr;
    for (const auto& edge : coupling.edges()) {
        if (edge.target_system != target_system || edge.source_field != field) continue;
        if (match) {
            throw std::runtime_error("Field dependency is not globally unique: " + field);
        }
        match = &edge;
    }
    if (!match) throw std::runtime_error("No coupling edge provides field dependency: " + field);
    return *match;
}
}

void registerPlatformBlockOperators(ComponentRegistry&);
ComponentRegistry::ComponentRegistry()
{
    registerPlatformContributions(*this);
    registerPlatformBlockOperators(*this);
    registerCoefficient("value");
    registerCoefficient("expression",
        [](const CoefficientConfig& config, mfem::FiniteElementSpace& space, Field&,
           CouplingGraph&, const std::string&) {
            if (config.expression.empty()) {
                throw std::runtime_error(
                    "Expression coefficient requires a non-empty expression");
            }
            return std::make_unique<ExpressionScalarCoefficient>(
                config.expression, config.parameters,
                space.GetMesh()->SpaceDimension());
        });
    registerCoefficient("coupled_expression",
        [](const CoefficientConfig& config, mfem::FiniteElementSpace& space, Field&,
           CouplingGraph& coupling, const std::string& system_name) {
            if (config.expression.empty()) {
                throw std::runtime_error("Coupled expression coefficient requires a non-empty expression");
            }
            std::vector<std::string> names;
            std::vector<const mfem::GridFunction*> fields;
            for (const auto& entry : config.field_dependencies) {
                const auto& dependency = entry.second;
                if (dependency.system.empty()) {
                    throw std::runtime_error("Coupled expression dependency has no source system: " + entry.first);
                }
                const std::string purpose = dependency.purpose.empty()
                    ? "coefficient:" + config.name + ":" + entry.first : dependency.purpose;
                if(!dependency.input.empty()) {
                    const auto& edge=coupling.incoming(system_name,dependency.input);
                    if(edge.source_system!=dependency.system||(!dependency.field.empty()&&edge.source_field!=dependency.field))throw std::runtime_error("Coefficient input producer mismatch: "+dependency.input);
                    names.push_back(entry.first);fields.push_back(&coupling.stateBuffer(edge,dependencyStateLevel(dependency.time_level)));continue;
                }
                if (dependency.field.empty()) {
                    throw std::runtime_error("Coupled expression dependency requires field: " + entry.first);
                }
                const CouplingEdge* match=nullptr;
                for(const auto& edge:coupling.edges())if(edge.source_system==dependency.system && edge.target_system==system_name && edge.source_field==dependency.field && edge.purpose==purpose) {
                    if(match)throw std::runtime_error("Ambiguous coefficient transfer; use input identity");match=&edge;
                }
                if(!match)throw std::runtime_error("No transfer for coefficient input: "+entry.first);
                auto& buffer=coupling.stateBuffer(*match,dependencyStateLevel(dependency.time_level));
                names.push_back(entry.first);
                fields.push_back(&buffer);
            }
            for (const auto& entry : config.dependencies) {
                if (config.field_dependencies.count(entry.first)) continue;
                const auto& edge = resolveFieldDependency(config, entry.first, system_name, coupling);
                names.push_back(entry.first);
                fields.push_back(edge.target_buffer.get());
            }
            return std::make_unique<CoupledExpressionScalarCoefficient>(
                config.expression, config.parameters, space.GetMesh()->SpaceDimension(),
                std::move(names), std::move(fields));
        });
    registerCoefficient("table",
        [](const CoefficientConfig& config, mfem::FiniteElementSpace& space, Field&,
           CouplingGraph& coupling, const std::string& system_name) {
            std::vector<const mfem::GridFunction*> fields;
            std::vector<int> field_indices;
            for (const auto& axis : config.axes) {
                const auto dependency = config.field_dependencies.find(axis);
                if (dependency == config.field_dependencies.end() && !config.dependencies.count(axis)) {
                    field_indices.push_back(-1);
                    continue;
                }
                if (dependency == config.field_dependencies.end()) {
                    const auto& edge = resolveFieldDependency(config, axis, system_name, coupling);
                    field_indices.push_back(static_cast<int>(fields.size()));
                    fields.push_back(edge.target_buffer.get());
                    continue;
                }
                const auto& d = dependency->second;
                if(!d.input.empty()) {
                    const auto& edge=coupling.incoming(system_name,d.input);
                    if(edge.source_system!=d.system||(!d.field.empty()&&edge.source_field!=d.field))throw std::runtime_error("Table input producer mismatch: "+d.input);
                    field_indices.push_back(static_cast<int>(fields.size()));fields.push_back(&coupling.stateBuffer(edge,dependencyStateLevel(d.time_level)));continue;
                }
                if (d.system.empty() || d.field.empty()) throw std::runtime_error("Table dependency requires system and field: " + axis);
                const std::string purpose = d.purpose.empty()
                    ? "coefficient:" + config.name + ":" + axis : d.purpose;
                const CouplingEdge* match=nullptr;
                for(const auto& edge:coupling.edges())if(edge.source_system==d.system && edge.target_system==system_name && edge.source_field==d.field && edge.purpose==purpose) {
                    if(match)throw std::runtime_error("Ambiguous table transfer; use input identity");match=&edge;
                }
                if(!match)throw std::runtime_error("No transfer for table input: "+axis);
                auto& buffer=coupling.stateBuffer(*match,dependencyStateLevel(d.time_level));
                field_indices.push_back(static_cast<int>(fields.size()));
                fields.push_back(&buffer);
            }
            return std::make_unique<TableScalarCoefficient>(
                config.file, config.axes, config.interpolation, config.extrapolation,
                std::move(fields), std::move(field_indices), space.GetMesh()->SpaceDimension(),
                config.table_axis_values, config.table_values);
        });
}

void ComponentRegistry::registerModule(const std::string& name) { modules_.insert(name); }
void ComponentRegistry::registerBlockBilinearOperator(const std::string& name,
                                                       const std::string& family,
                                                       BlockBilinearBuilder builder,
                                                       bool symmetric,
                                                       ComponentParameterSchema schema)
{
    if (!builder || family.empty()) {
        throw std::runtime_error("Invalid block bilinear operator registration: " + name);
    }
    if (!block_operator_descriptors_.emplace(
            name, BlockOperatorDescriptor{BlockOperatorKind::Bilinear, family, family, symmetric}).second) {
        throw std::runtime_error("Duplicate block operator registration: " + name);
    }
    block_bilinear_builders_.emplace(name, std::move(builder));
    kernel_schemas_[name] = std::move(schema);
}
void ComponentRegistry::registerMixedOperator(const std::string& name,
                                               const std::string& trial_family,
                                               const std::string& test_family,
                                               MixedOperatorBuilder builder,
                                               ComponentParameterSchema schema)
{
    if (!builder || trial_family.empty() || test_family.empty()) {
        throw std::runtime_error("Invalid mixed operator registration: " + name);
    }
    if (!block_operator_descriptors_.emplace(
            name, BlockOperatorDescriptor{BlockOperatorKind::Mixed, trial_family, test_family, false}).second) {
        throw std::runtime_error("Duplicate block operator registration: " + name);
    }
    mixed_operator_builders_.emplace(name, std::move(builder));
    kernel_schemas_[name] = std::move(schema);
}
void ComponentRegistry::registerBlockLinearOperator(const std::string& name,
                                                     const std::string& test_family,
                                                     ComponentParameterSchema schema)
{
    if (test_family.empty() || !block_operator_descriptors_.emplace(
            name, BlockOperatorDescriptor{BlockOperatorKind::Linear, "", test_family, false}).second) {
        throw std::runtime_error("Duplicate or invalid block linear operator registration: " + name);
    }
    kernel_schemas_[name] = std::move(schema);
}
void ComponentRegistry::registerCoefficient(const std::string& name, CoefficientBuilder builder)
{
    coefficients_.insert(name);
    if (builder) { coefficient_builders_[name] = std::move(builder); }
}
void ComponentRegistry::registerBoundary(const std::string& name) { boundaries_.insert(name); }
void ComponentRegistry::registerSystem(const std::string& name, SystemBuilder builder,
                                       ComponentParameterSchema schema)
{
    if (!builder) { throw std::runtime_error("Cannot register an empty system builder: " + name); }
    if (!systems_.emplace(name, RegisteredSystem{std::move(builder), std::move(schema)}).second) {
        throw std::runtime_error("Duplicate system registration: " + name);
    }
}
void ComponentRegistry::requireModule(const std::string& name) const { require(modules_, name, "module"); }
void ComponentRegistry::requireKernel(const std::string& name) const
{
    if (!block_operator_descriptors_.count(name)) {
        throw std::runtime_error("Unknown kernel: " + name);
    }
}

void ComponentRegistry::validateKernel(const KernelConfig& config,
                                       const std::set<std::string>& fields) const
{
    requireKernel(config.type);
    const auto found = kernel_schemas_.find(config.type);
    if (found != kernel_schemas_.end() && !found->second.empty()) {
        (void)found->second.resolve(config.parameters, fields);
    }
}

const BlockOperatorDescriptor& ComponentRegistry::blockOperator(const std::string& name) const
{
    const auto found = block_operator_descriptors_.find(name);
    if (found == block_operator_descriptors_.end()) {
        throw std::runtime_error("Unknown block operator: " + name);
    }
    return found->second;
}

void ComponentRegistry::buildBlockBilinearOperator(const std::string& name,
                                                    mfem::BilinearForm& form,
                                                    mfem::Coefficient& coefficient) const
{
    const auto found = block_bilinear_builders_.find(name);
    if (found == block_bilinear_builders_.end()) {
        throw std::runtime_error("Operator is not a registered block bilinear form: " + name);
    }
    found->second(form, coefficient);
}

void ComponentRegistry::buildMixedOperator(const std::string& name,
                                           mfem::MixedBilinearForm& form) const
{
    const auto found = mixed_operator_builders_.find(name);
    if (found == mixed_operator_builders_.end()) {
        throw std::runtime_error("Operator is not a registered mixed form: " + name);
    }
    found->second(form);
}

void ComponentRegistry::registerContribution(const std::string& type,ContributionBuilder builder,ContributionDescriptor descriptor)
{
    if(!builder||!contributions_.emplace(type,RegisteredContribution{std::move(builder),std::move(descriptor)}).second)
        throw std::runtime_error("Invalid or duplicate contribution registration: "+type);
}
const ContributionDescriptor& ComponentRegistry::contributionDescriptor(const std::string& type)const
{
    const auto p=contributions_.find(type);if(p==contributions_.end())throw std::runtime_error("Unknown contribution: "+type);return p->second.descriptor;
}
EquationPiece ComponentRegistry::declareContribution(const KernelConfig& source,const ContributionContext& context)const
{
    const auto& descriptor=contributionDescriptor(source.type);auto config=source;std::set<std::string> fields;
    for(const auto& f:context.fields.entries())fields.insert(f.first);
    try{config.parameters=descriptor.parameters.resolve(config.parameters,fields);}
    catch(const std::exception& e){throw std::runtime_error("Contribution "+config.name+": "+e.what());}
    std::set<std::string> ports;
    for(const auto& port:descriptor.ports) {
        const auto& q=port.quantity;if(!ports.insert(q.name).second)throw std::runtime_error("Duplicate contribution port: "+q.name);
        const auto binding=config.bindings.find(q.name);
        if(binding==config.bindings.end()){if(port.required)throw std::runtime_error("Missing contribution binding: "+config.name+"."+q.name);continue;}
        const auto& b=binding->second;
        if (!b.coupling.empty()) {
            if (!port.allow_transfer || b.time_level != "snapshot" || b.source.empty() ||
                !b.field.empty() || b.value || b.component != 0)
                throw std::runtime_error("Contribution requires an explicit same-mesh field or supported Snapshot transfer: " + q.name);
            if (canonicalUnit(b.unit) != canonicalUnit(q.unit))
                throw std::runtime_error("Transferred contribution input unit mismatch: " + q.name);
            const auto& buffer = context.coupling.buffer(b.coupling, context.system.name, b.source);
            int matches = 0;
            for (const auto& edge : context.coupling.edges()) if (edge.target_buffer.get() == &buffer) {
                ++matches;
                validateQuantity(q, edge.source_field, context.fields);
                if (!b.refresh.empty() && b.refresh != edge.frequency)
                    throw std::runtime_error("Transfer refresh differs from input binding: " + q.name);
            }
            if (matches != 1) throw std::runtime_error("Ambiguous transferred contribution input: " + q.name);
            continue;
        }
        validateDirectBinding(b);
        if(!q.unit.empty()&&canonicalUnit(q.unit)!=canonicalUnit(b.unit))throw std::runtime_error("Contribution input unit mismatch: "+q.name);
        if(b.value){if(!port.allow_value||!std::isfinite(*b.value))throw std::runtime_error("Contribution input does not accept a value: "+q.name);}
        else {
            const auto& f=context.fields.get(b.field);const auto& d=f.descriptor();
            const auto* element=f.space().GetTypicalFE();
            if(!element||std::find(q.families.begin(),q.families.end(),d.family)==q.families.end()||d.components!=q.components||f.space().GetVDim()!=q.components||
               (d.family!="RT"&&element->GetRangeType()!=mfem::FiniteElement::SCALAR)||(d.family=="RT"&&element->GetRangeType()!=mfem::FiniteElement::VECTOR))
                throw std::runtime_error("Contribution field space/component mismatch: "+q.name);
            if(!q.unit.empty()&&canonicalUnit(d.unit)!=canonicalUnit(q.unit))throw std::runtime_error("Contribution field unit mismatch: "+q.name);
            if(!q.quantity.empty()&&d.quantity!=q.quantity)throw std::runtime_error("Contribution physical quantity mismatch: "+q.name);
        }
    }
    for(const auto& b:config.bindings)if(!ports.count(b.first))throw std::runtime_error("Unknown contribution binding: "+config.name+"."+b.first);
    auto resolved_context=context;resolved_context.declaration=&source;
    auto piece=contributions_.at(config.type).declare(config,resolved_context);
    if(config.trial_state!="current") {
        const auto level=dependencyStateLevel(config.trial_state);
        if(piece.contributions.empty()||!piece.local_contributions.empty()||!piece.structured_contributions.empty()||
           std::any_of(piece.contributions.begin(),piece.contributions.end(),[&](const auto& term){return term.trial_field.empty()||term.trial_state!=level;}))
            throw std::runtime_error("trial_state requires a native bilinear trial; use declared input bindings for this contribution: "+config.name);
    }
    auto quote=[](const std::string& value){std::string s="\"";for(unsigned char c:value){switch(c){case '\\':s+="\\\\";break;case '\"':s+="\\\"";break;case '\n':s+="\\n";break;case '\r':s+="\\r";break;case '\t':s+="\\t";break;default:if(c<32){const char* h="0123456789abcdef";s+="\\u00";s+=h[c>>4];s+=h[c&15];}else s+=c;}}return s+"\"";};
    std::ostringstream record;record<<std::setprecision(17)<<"{\"stage\":\"declared_items\",\"system\":"<<quote(context.system.name)<<",\"role\":"<<quote(context.role)<<",\"instance\":"<<quote(config.name)<<",\"type\":"<<quote(config.type)<<",\"description\":"<<quote(descriptor.description)<<",\"bindings\":{";
    bool first=true;for(const auto& x:config.bindings){if(!first)record<<',';first=false;record<<quote(x.first)<<":{\"field\":"<<quote(x.second.field)<<",\"unit\":"<<quote(x.second.unit)<<",\"state\":"<<quote(x.second.time_level)<<",\"refresh\":"<<quote(x.second.refresh)<<"}";}record<<"},\"parameters\":{";first=true;for(const auto& x:config.parameters){if(!first)record<<',';first=false;record<<quote(x.first)<<':';std::visit([&](const auto& value){using T=std::decay_t<decltype(value)>;if constexpr(std::is_same_v<T,std::string>)record<<quote(value);else if constexpr(std::is_same_v<T,std::vector<double>>){record<<'[';for(std::size_t i=0;i<value.size();++i){if(i)record<<',';record<<value[i];}record<<']';}else if constexpr(std::is_same_v<T,bool>)record<<(value?"true":"false");else record<<value;},x.second);}record<<"},\"parameter_schema\":{";first=true;for(const auto& x:descriptor.parameters.definitions()){if(!first)record<<',';first=false;record<<quote(x.first)<<":{\"kind\":"<<int(x.second.kind)<<",\"required\":"<<(x.second.required?"true":"false")<<",\"description\":"<<quote(x.second.description)<<",\"unit\":"<<quote(x.second.unit)<<'}';}record<<"},\"outputs\":[";first=true;
    auto output=[&](const std::string& name,const std::string& test,const std::string& trial,const char* kind){if(!first)record<<',';first=false;record<<"{\"name\":"<<quote(config.name+(name.empty()?"":"."+name))<<",\"test\":"<<quote(test)<<",\"trial\":"<<quote(trial)<<",\"representation\":"<<quote(kind)<<"}";};
    for(const auto& x:piece.contributions)output(x.name,x.test_field,x.trial_field,"native");for(const auto& x:piece.local_contributions)output(x.name,x.test_field,"","local");for(const auto& x:piece.structured_contributions)output(x.name,"","","structured");record<<"],\"material_uses\":[";first=true;
    for(const auto& x:piece.local_contributions)for(const auto& use:x.materials){if(!first)record<<',';first=false;record<<"{\"name\":"<<quote(use.name)<<",\"identity\":"<<quote(use.material->data().identity)<<",\"revision\":"<<use.material->revision()<<"}";}record<<"]}";composition_records_.push_back(record.str());return piece;
}

void ComponentRegistry::registerEquation(const std::string& type, EquationDeclaration declare,
                                        bool transient, ComponentParameterSchema schema)
{
    if (!equations_.emplace(type, RegisteredEquation{std::move(declare), transient, std::move(schema)}).second) {
        throw std::runtime_error("Duplicate equation declaration " + type);
    }
}

void ComponentRegistry::recordLoweredComposition(const std::string& system,const std::string& role,const EquationDefinition& equation)const {
    auto quote=[](const std::string& value){std::ostringstream out;out<<'"';for(unsigned char c:value){if(c=='"'||c=='\\')out<<'\\'<<char(c);else if(c<32)out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;else out<<char(c);}out<<'"';return out.str();};
    std::ostringstream out;out<<std::setprecision(17)<<"{\"stage\":\"lowered_templates\",\"system\":"<<quote(system)<<",\"role\":"<<quote(role)<<",\"fields\":[";
    for(std::size_t i=0;i<equation.fields.size();++i){if(i)out<<',';out<<quote(equation.fields[i]);}out<<"],\"outputs\":[";bool first=true;
    auto begin=[&](const std::string& name,const char* representation){if(!first)out<<',';first=false;out<<"{\"name\":"<<quote(name)<<",\"representation\":"<<quote(representation);};
    for(const auto& c:equation.contributions){begin(c.name,"native");out<<",\"kind\":"<<int(c.kind)<<",\"test\":"<<quote(c.test_field)<<",\"trial\":"<<quote(c.trial_field)<<",\"trial_state\":"<<quote(stateLevelName(c.trial_state))<<",\"scale\":"<<c.scale<<",\"transpose\":"<<(c.transpose?"true":"false")<<",\"storage\":"<<(c.time_derivative?"true":"false")<<",\"preconditioning\":"<<(c.preconditioning?"true":"false")<<'}';}
    for(const auto& c:equation.local_contributions){begin(c.name,"local");out<<",\"test\":"<<quote(c.test_field)<<",\"integration_order\":"<<c.integration_order<<",\"reads\":[";auto reads=materialFieldReads(c);for(std::size_t i=0;i<reads.size();++i){if(i)out<<',';const auto& r=reads[i];out<<"{\"field\":"<<quote(r.field)<<",\"state\":"<<quote(stateLevelName(r.level))<<",\"channel\":"<<int(r.channel)<<",\"component\":"<<r.component<<'}';}out<<"]}";}
    for(const auto& c:equation.structured_contributions){begin(c.name,"structured");out<<",\"scale\":"<<c.scale<<",\"regions\":"<<c.regions<<",\"fields\":[";for(std::size_t i=0;i<c.fields.size();++i){if(i)out<<',';out<<quote(c.fields[i]);}out<<"],\"rank_one\":"<<(!c.left.empty()?"true":"false")<<'}';}
    out<<"],\"essential_conditions\":"<<equation.essential.size()<<",\"integral_observations\":"<<equation.integral_observables.size()<<'}';composition_records_.push_back(out.str());
}

void ComponentRegistry::writeComposition(std::ostream& out)const {out<<'[';bool first=true;for(const auto& record:composition_records_){if(!first)out<<',';first=false;out<<record;}out<<']';}

const ComponentParameterSchema* ComponentRegistry::equationSchema(const std::string& type) const
{
    const auto equation=equations_.find(type);
    if(equation!=equations_.end())return &equation->second.schema;
    const auto system=systems_.find(type);
    return system==systems_.end()?nullptr:&system->second.schema;
}
SystemConfig ComponentRegistry::resolveEquationConfig(const SystemConfig& source, const FieldRegistry& fields) const
{
    auto result=source;const auto* schema=equationSchema(source.type);
    if(!schema) {
        if(!source.parameters.empty())throw std::runtime_error("Equation does not declare a parameter schema: "+source.type);
        return result;
    }
    validateExecutionParameters(source);
    const auto& supplied = source.parameters;
    std::set<std::string> names;for(const auto& f:fields.entries())names.insert(f.first);
    try { result.parameters=schema->resolve(supplied,names); }
    catch(const std::exception& e){throw std::runtime_error("Equation "+source.name+": "+e.what());}
    return result;
}

EquationDefinition ComponentRegistry::declareEquation(const SystemConfig& config,FieldRegistry& fields,
    RuntimeContext& runtime,CouplingGraph& coupling,CoefficientRegistry& coefficients)
{
    PerformanceScope declaration_measurement("declaration");
    auto definition=equations_.at(config.type).declare(resolveEquationConfig(config,fields),fields,runtime,*this,coupling,coefficients);
    auto add_revision=[&](const auto& v){const auto added=definition.formula_revisions.emplace(v);
        if(!added.second&&added.first->second!=v.second)throw std::runtime_error("Conflicting formula revision: "+v.first);};
    auto collect=[&](const LocalContribution& c){for(const auto& use:c.materials)for(const auto& v:use.material->data().formula_revisions)add_revision(v);};
    std::function<void(const EquationDefinition&)> collect_definition=[&](const EquationDefinition& d) {
        for(const auto& v:d.formula_revisions)add_revision(v);
        for(const auto& c:d.local_contributions)collect(c);
        for(const auto& c:d.accepted_metrics)collect(c.second);
        const auto eigen=d.eigenproblem?d.eigenproblem:(d.initial_state?d.initial_state->eigenproblem:nullptr);
        if(eigen){collect_definition(eigen->left);collect_definition(eigen->right);}
        if(d.initial_state&&d.initial_state->equilibrium)collect_definition(*d.initial_state->equilibrium);
    };
    collect_definition(definition);
    for(const auto& v:coefficients.formulaRevisions(config.name))add_revision(v);
    std::set<std::string> ports;
    for(const auto& port:definition.quantities) {
        if(!ports.insert(port.quantity.name).second)throw std::runtime_error("Duplicate equation quantity port: "+port.quantity.name);
        validateQuantity(port.quantity,port.field,fields);
        auto binding=config.bindings.find(port.quantity.name);
        if(binding!=config.bindings.end()) {
            const auto& b=binding->second;
            if(b.field!=port.field||b.component!=0||b.value||!b.coupling.empty()||
               canonicalUnit(b.unit)!=canonicalUnit(port.quantity.unit))throw std::runtime_error("Equation quantity binding mismatch: "+port.quantity.name);
            const auto level=dependencyStateLevel(b.time_level);
            if(level!=port.level)throw std::runtime_error("Equation port state layer differs from declared read: "+port.quantity.name);
        }
        auto resolved=port;resolved.system=config.name;quantity_contracts_.push_back(std::move(resolved));
    }
    for(const auto& binding:config.bindings)if(!ports.count(binding.first))throw std::runtime_error("Unknown equation quantity binding: "+binding.first);
    for(const auto& c:definition.local_contributions)for(const auto& use:c.materials)for(const auto& q:use.material->inputs()){const auto& b=use.inputs.at(q.name);if(!b.value){FieldQuantityContract p;p.quantity=q;p.quantity.name=use.name+"."+q.name;p.field=b.read.field;p.role="material_input";p.level=b.read.level;p.system=config.name;p.derivative=use.material->derivative();p.requires_derivative=b.read.level==StateLevel::Current;p.refresh=b.read.refresh;quantity_contracts_.push_back(std::move(p));}}
    PerformanceScope measured("dependency.describe");auto reads=describeDependencies(definition,config.name);dependency_descriptors_.insert(dependency_descriptors_.end(),reads.begin(),reads.end());
    return definition;
}

std::unique_ptr<LinearSystem> ComponentRegistry::buildGroup(
    const SolveConfig::Group& group, const std::vector<const SystemConfig*>& equations,
    FieldRegistry& fields, RuntimeContext& runtime, CouplingGraph& coupling,
    CoefficientRegistry& coefficients)
{
    if (!equations.empty() && equations_.count(equations.front()->type)) {
        std::vector<EquationDefinition> definitions;
        bool transient = false;
        for (const auto* equation : equations) {
            const auto entry = equations_.find(equation->type);
            if (entry == equations_.end()) throw std::runtime_error("No common equation declaration for " + equation->name);
            definitions.push_back(declareEquation(*equation, fields, runtime, coupling, coefficients));
            transient = transient || entry->second.transient || hasTimeStorage(definitions.back());
        }
        return buildEquationGroup(group, equations, std::move(definitions), fields, runtime, transient);
    }
    throw std::runtime_error("Solve group requires common equation declarations");
}

std::unique_ptr<LinearSystem> ComponentRegistry::buildSystem(
    const SystemConfig& config, FieldRegistry& fields, RuntimeContext& runtime,
    CouplingGraph& coupling, CoefficientRegistry& coefficients)
{
    if (const auto equation = equations_.find(config.type); equation != equations_.end()) {
        auto d=declareEquation(config, fields, runtime, coupling, coefficients);const bool transient=equation->second.transient||hasTimeStorage(d);
        return buildEquationSystem(config,std::move(d),fields,runtime,transient);
    }
    const auto found = systems_.find(config.type);
    if (found == systems_.end()) { throw std::runtime_error("Unknown system type: " + config.type); }
    return found->second.build(resolveEquationConfig(config,fields), fields, runtime, *this, coupling, coefficients);
}
void ComponentRegistry::requireCoefficient(const std::string& name) const { require(coefficients_, name, "coefficient"); }

std::unique_ptr<ScalarCoefficient> ComponentRegistry::buildCoefficient(
    const CoefficientConfig& config, mfem::FiniteElementSpace& space, Field& field,
    CouplingGraph& coupling, const std::string& system_name) const
{
    const auto found = coefficient_builders_.find(config.type);
    if (found == coefficient_builders_.end()) {
        throw std::runtime_error("Coefficient has no registered builder: " + config.type);
    }
    auto value=found->second(config, space, field, coupling, system_name);
    auto reads=coefficientDependencies(config,system_name,field.descriptor().name,coupling);
    dependency_descriptors_.insert(dependency_descriptors_.end(),reads.begin(),reads.end());
    return value;
}
void ComponentRegistry::requireBoundary(const std::string& name) const { require(boundaries_, name, "boundary condition"); }

} // namespace Nexus
