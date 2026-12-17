#pragma once
#include "nexus/material/material_definition.hpp"
#include "nexus/material/material_descriptor.hpp"
#include <cstddef>
#include <map>
#include <string>
namespace Nexus {
class MaterialCatalog {
public:
    explicit MaterialCatalog(const MaterialDescriptors* descriptors = nullptr) : descriptors_(descriptors) {}
    const MaterialDescriptors& descriptors() const;
    void freeze() { frozen_ = true; }
    bool frozen() const { return frozen_; }
    void add(MaterialDefinition definition);
    const MaterialDefinition& get(const std::string& name) const;
    bool contains(const std::string& name) const;
    std::size_t size() const { return definitions_.size(); }
    std::string fingerprint() const;
private:
    const MaterialDescriptors* descriptors_;
    bool frozen_ = false;
    std::map<std::string, MaterialDefinition> definitions_;
};
} // namespace Nexus
