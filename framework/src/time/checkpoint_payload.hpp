#pragma once
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>

namespace Nexus::CheckpointDetail {
// Local I/O only. Validate all payloads collectively before any load callback
// can enter FE/MPI operations on one rank while another rejects a damaged file.
inline std::map<std::string, std::uint64_t> payloadHashes(const std::filesystem::path& root) {
    std::map<std::string, std::uint64_t> result;
    for(const auto& entry:std::filesystem::recursive_directory_iterator(root)) {
        if(!entry.is_regular_file())continue;
        const auto name=std::filesystem::relative(entry.path(),root).generic_string();
        if(name=="payload.index")continue;
        std::ifstream input(entry.path(),std::ios::binary);
        if(!input)throw std::runtime_error("Cannot read checkpoint payload: "+name);
        std::uint64_t hash=14695981039346656037ULL;
        char bytes[8192];
        while(input) {
            input.read(bytes,sizeof(bytes));
            for(std::streamsize i=0;i<input.gcount();++i){hash^=static_cast<unsigned char>(bytes[i]);hash*=1099511628211ULL;}
        }
        if(!input.eof())throw std::runtime_error("Cannot finish reading checkpoint payload: "+name);
        result.emplace(name,hash);
    }
    return result;
}
inline void writePayloadIndex(const std::filesystem::path& root) {
    const auto hashes=payloadHashes(root);
    std::ofstream output(root/"payload.index");
    output<<"NEXUS_PAYLOAD_V1\n"<<hashes.size()<<'\n';
    for(const auto& [name,hash]:hashes)output<<std::quoted(name)<<' '<<hash<<'\n';
    output.close();
    if(!output)throw std::runtime_error("Cannot write checkpoint payload index");
}
inline void validatePayloadIndex(const std::filesystem::path& root) {
    std::ifstream input(root/"payload.index");
    std::string magic;std::size_t count=0;
    input>>magic>>count;
    if(!input||magic!="NEXUS_PAYLOAD_V1"||count>1000000)
        throw std::runtime_error("Missing or invalid checkpoint payload index");
    auto actual=payloadHashes(root);
    for(std::size_t i=0;i<count;++i) {
        std::string name;std::uint64_t hash=0;
        input>>std::quoted(name)>>hash;
        const auto found=actual.find(name);
        if(!input||found==actual.end()||found->second!=hash)
            throw std::runtime_error("Checkpoint payload mismatch: "+name);
        actual.erase(found);
    }
    input>>std::ws;
    if(!actual.empty()||!input.eof())throw std::runtime_error("Checkpoint payload set mismatch");
}
}
