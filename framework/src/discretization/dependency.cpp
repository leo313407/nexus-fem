#include "nexus/equation/equation_definition.hpp"
#include <stdexcept>
namespace Nexus {
StateLevel dependencyStateLevel(const std::string& s) {
    if(s=="current")return StateLevel::Current;if(s=="snapshot")return StateLevel::Snapshot;
    if(s=="accepted")return StateLevel::Accepted;if(s=="history")return StateLevel::History;
    throw std::runtime_error("Unknown dependency state level: "+s);
}
void validateDirectFieldRead(const FieldRead& read) {
    if(read.level==StateLevel::History)throw std::runtime_error("History is not supported by direct FieldRead: "+read.field);
    // Direct reads are captured at the subsolve boundary. Do not let arbitrary
    // metadata claim a setup/per_step frozen plane that DiscretePlan cannot supply.
    const auto& r=read.refresh;
    const bool common=r.empty()||r=="snapshot"||r=="subsolve"||r=="per_iteration";
    const bool allowed=common || (read.level==StateLevel::Current && r=="evaluation") ||
        (read.level==StateLevel::Accepted && r=="accepted");
    if(!allowed)throw std::runtime_error("Unsupported direct FieldRead refresh: "+r+" for "+read.field+"; boundary-frozen inputs require an explicit transfer");
}
void validateDirectBinding(const MaterialStateConfig& binding) {
    if(!binding.source.empty()&&binding.source!=binding.field)
        throw std::runtime_error("Ambiguous direct field source: "+binding.source+" differs from "+binding.field);
    // A port binds a complete scalar or native-vector FE quantity. Channel
    // selection is the weak form's responsibility, not a field offset.
    if(binding.component!=0)throw std::runtime_error("Direct field binding component must be zero");
    if(binding.value) {
        if(!binding.field.empty()||!binding.source.empty())throw std::runtime_error("Uniform input cannot also bind a field/source");
        return;
    }
    FieldRead read;read.field=binding.field;read.level=dependencyStateLevel(binding.time_level);read.refresh=binding.refresh;
    validateDirectFieldRead(read);
}
std::vector<DependencyDescriptor> describeDependencies(const EquationDefinition& d,const std::string& system) {
    auto out=d.dependency_descriptors;
    for(auto& r:out)if(r.target_system.empty())r.target_system=system;
    for(const auto& c:d.contributions)if(!c.trial_field.empty()) {
        DependencyDescriptor r;r.target_system=system;r.source_field=c.trial_field;r.target_field=c.test_field;
        r.origin="native";r.term=c.name;r.level=c.trial_state;r.require_current_owner=r.level==StateLevel::Current;r.refresh=c.time_dependent?"time":"snapshot";
        out.push_back(r);
        if(c.time_derivative){r.level=StateLevel::History;r.refresh="step";out.push_back(std::move(r));}
    }
    for(const auto& c:d.local_contributions)for(const auto& read:materialFieldReads(c)) {
        validateDirectFieldRead(read);
        DependencyDescriptor r;r.target_system=system;r.source_field=read.field;r.target_field=c.test_field;
        r.origin=read.provider_identity.empty()?"local":"material";r.term=c.name;r.level=read.level;r.channel=read.channel;r.component=read.component;
        r.require_current_owner=read.level==StateLevel::Current;r.input=read.input;r.provider_identity=read.provider_identity;if(!read.refresh.empty())r.refresh=read.refresh;
        r.derivative=read.provider_identity.empty()?DerivativeCapability::Analytic:read.derivative;out.push_back(r);
        if(c.time_derivative){r.level=StateLevel::History;r.refresh="step";r.require_current_owner=false;r.origin="local_storage";out.push_back(std::move(r));}
    }
    for(const auto& c:d.structured_contributions) {
        const std::size_t groups=c.fields.size();const bool rank_one=!c.left.empty()||!c.right.empty();
        if(c.regions<1 || (rank_one?(c.left.size()!=c.regions*groups||c.right.size()!=c.regions*groups):c.coupling.size()!=c.regions*groups*groups))
            throw std::runtime_error("Structured dependency layout invalid in "+c.name);
        for(std::size_t target=0;target<groups;++target)for(std::size_t source=0;source<groups;++source) {
            bool present=false;for(int region=0;region<c.regions&&!present;++region)
                present=rank_one?c.left[region*groups+target]*c.right[region*groups+source]!=0:
                    c.coupling[(region*groups+target)*groups+source]!=0;
            if(!present)continue;
            DependencyDescriptor r;r.target_system=system;r.source_field=c.fields[source];r.target_field=c.fields[target];
            r.origin="structured";r.term=c.name;out.push_back(std::move(r));
        }
    }
    for(const auto& metric:d.accepted_metrics)for(const auto& read:materialFieldReads(metric.second)) {
        validateDirectFieldRead(read);
        DependencyDescriptor r;r.target_system=system;r.source_field=read.field;r.target_field=metric.second.test_field;
        r.origin=read.provider_identity.empty()?"local":"material";r.term=metric.first;r.phase="observation";r.level=read.level;r.channel=read.channel;r.component=read.component;
        r.require_current_owner=read.level==StateLevel::Current;r.input=read.input;r.provider_identity=read.provider_identity;r.derivative=read.derivative;if(!read.refresh.empty())r.refresh=read.refresh;
        out.push_back(std::move(r));
    }
    if(d.initial_state) {
        EquationDefinition init;if(d.initial_state->eigenproblem)init.eigenproblem=d.initial_state->eigenproblem;
        auto reads=describeDependencies(init,system);
        if(d.initial_state->equilibrium){auto eq=describeDependencies(*d.initial_state->equilibrium,system);reads.insert(reads.end(),eq.begin(),eq.end());}
        for(auto& r:reads){r.phase="initialization";out.push_back(std::move(r));}
    }
    // Initial/eigen plans have their own numerical roles; do not erase those reads.
    if(d.eigenproblem)for(const auto& pair:{std::make_pair(&d.eigenproblem->left,"left/"),std::make_pair(&d.eigenproblem->right,"right/")}) {
        auto nested=describeDependencies(*pair.first,system);for(auto& r:nested){r.term=pair.second+r.term;out.push_back(std::move(r));}
    }
    return out;
}
namespace {
std::string quote(const std::string& value){std::string out="\"";for(unsigned char c:value){if(c=='"'||c=='\\')out+='\\';if(c=='\n')out+="\\n";else if(c=='\r')out+="\\r";else if(c=='\t')out+="\\t";else out+=c;}return out+'"';}
}
void writeDependencies(std::ostream& out,const std::vector<DependencyDescriptor>& reads) {
    out<<"[";bool first=true;for(const auto& r:reads){if(!first)out<<",";first=false;
        out<<"{\"source_system\":"<<quote(r.source_system)<<",\"target_system\":"<<quote(r.target_system)
           <<",\"source_field\":"<<quote(r.source_field)<<",\"target_field\":"<<quote(r.target_field)
           <<",\"input\":"<<quote(r.input)<<",\"origin\":"<<quote(r.origin)<<",\"term\":"<<quote(r.term)
           <<",\"level\":"<<quote(stateLevelName(r.level))<<",\"refresh\":"<<quote(r.refresh)
           <<",\"channel\":"<<static_cast<int>(r.channel)<<",\"component\":"<<r.component
           <<",\"phase\":"<<quote(r.phase)<<",\"provider_identity\":"<<quote(r.provider_identity)<<",\"derivative\":"<<static_cast<int>(r.derivative)
           <<",\"require_current_owner\":"<<(r.require_current_owner?"true":"false")<<",\"transfer_identity\":"<<quote(r.transfer_identity)
           <<"}";
    }out<<"]";
}
void writeQuantityContracts(std::ostream& out,const std::vector<FieldQuantityContract>& ports) {
    out<<"[";bool first=true;for(const auto& p:ports){if(!first)out<<",";first=false;
        out<<"{\"system\":"<<quote(p.system)<<",\"name\":"<<quote(p.quantity.name)<<",\"field\":"<<quote(p.field)
           <<",\"role\":"<<quote(p.role)<<",\"quantity\":"<<quote(p.quantity.quantity)<<",\"unit\":"<<quote(p.quantity.unit)
           <<",\"derivative\":"<<quote(p.derivative==DerivativeCapability::Analytic?"analytic":p.derivative==DerivativeCapability::Unavailable?"unavailable":"unspecified")<<",\"requires_derivative\":"<<(p.requires_derivative?"true":"false")<<",\"refresh\":"<<quote(p.refresh)<<",\"components\":"<<p.quantity.components<<",\"level\":"<<quote(stateLevelName(p.level))<<",\"description\":"<<quote(p.quantity.description)<<",\"families\":[";
        bool family_first=true;for(const auto& f:p.quantity.families){if(!family_first)out<<",";family_first=false;out<<quote(f);}out<<"]}";
    }out<<"]";
}

}
