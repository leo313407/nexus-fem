#pragma once
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>
namespace Nexus::CheckpointDetail {
using Metadata = std::map<std::string,std::string>;
inline void write(std::ostream& output,const std::string& system,const Metadata& values) {
    output << "metadata_count " << system << ' ' << values.size() << '\n';
    for(const auto& [key,value]:values)
        output << "system_metadata " << system << ' ' << key << ' ' << std::quoted(value) << '\n';
    if(!output)throw std::runtime_error("Cannot write checkpoint system metadata: "+system);
}
inline Metadata read(std::istream& input,const std::string& system) {
    std::string tag,owner;std::size_t count=0;
    input >> tag >> owner >> count;
    if(!input || tag!="metadata_count" || owner!=system)
        throw std::runtime_error("Invalid checkpoint metadata count for "+system);
    Metadata values;
    for(std::size_t i=0;i<count;++i) {
        std::string key,value;input >> tag >> owner >> key >> std::quoted(value);
        if(!input || tag!="system_metadata" || owner!=system || !values.emplace(key,value).second)
            throw std::runtime_error("Invalid or duplicate checkpoint system metadata for "+system);
    }
    return values;
}
inline void validate(const Metadata& stored,const Metadata& current,const std::string& system) {
    for(const auto& [key,value]:stored) {
        if(key=="state_generation" || (key.size()>17 && key.compare(key.size()-17,17,".state_generation")==0)) {
            if(value.empty() || value.find_first_not_of("0123456789")!=std::string::npos || std::stoull(value)==0)
                throw std::runtime_error("Invalid checkpoint state generation");
            continue; // Dynamic generation is restored and incremented by loadState.
        }
        const auto found=current.find(key);
        if(found==current.end() || found->second!=value)
            throw std::runtime_error("Checkpoint system metadata mismatch for "+system+": "+key);
    }
    for (const auto& [key,value] : current) if (!stored.count(key))
        throw std::runtime_error("Checkpoint lacks system metadata: " + key);

}
} // namespace Nexus::CheckpointDetail
