#pragma once

#include "nexus/coupling/transfer_operator.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/equation/dependency.hpp"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace Nexus {

struct CouplingEdge {
    std::string source_system;
    std::string target_system;
    std::string source_field;
    std::string target_field;
    std::string purpose;
    std::string frequency = "per_step";
    std::unique_ptr<TransferOperator> transfer;
    std::unique_ptr<mfem::GridFunction> target_buffer;
    double apply_seconds = 0.0;
    double conservation_error = 0.0;
    std::string input;
    std::string identity() const;
    std::unique_ptr<mfem::GridFunction> accepted_buffer;
};

class CouplingGraph {
public:
    void add(CouplingEdge edge);
    std::unique_ptr<StateSnapshot> checkpointState();
    void bindFields(const FieldRegistry& fields) { fields_=&fields; }
    mfem::GridFunction& stateBuffer(const CouplingEdge&, StateLevel);
    void applyIncoming(const std::string& target_system, const FieldRegistry& fields,
                       const std::string& frequency);
    mfem::GridFunction& buffer(const std::string& source_system,
                               const std::string& target_system,
                               const std::string& purpose = "");
    mfem::GridFunction& buffer(const std::string& source_system,
                               const std::string& target_system,
                               const std::string& source_field,
                               const std::string& purpose);
    bool has(const std::string& source_system, const std::string& target_system,
             const std::string& purpose = "") const;
    const CouplingEdge& incoming(const std::string& target_system, const std::string& input) const;
    mfem::GridFunction& bufferByInput(const std::string& target_system, const std::string& input);
    bool hasCycle() const;
    const std::vector<CouplingEdge>& edges() const { return edges_; }

private:
    void refreshAccepted(CouplingEdge&, const FieldRegistry&);
    const FieldRegistry* fields_ = nullptr;
    std::vector<CouplingEdge> edges_;
};

} // namespace Nexus
