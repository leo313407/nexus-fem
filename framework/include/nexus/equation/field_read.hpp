#pragma once
#include "nexus/equation/dependency.hpp"
#include <string>
#include <vector>
#include <ostream>
namespace Nexus {
struct FieldRead {
    std::string field;
    EvaluationChannel channel = EvaluationChannel::Value;
    int component = 0;
    StateLevel level = StateLevel::Current;
    std::string quantity, unit, input, refresh;
    std::string provider_identity;
    DerivativeCapability derivative = DerivativeCapability::Unspecified;
};

struct QuantityContract {
    std::string name, quantity, unit, description;
    std::vector<std::string> families{"H1", "L2"};
    int components = 1;
};
struct FieldQuantityContract {
    QuantityContract quantity;
    std::string field;
    std::string role = "output";
    StateLevel level = StateLevel::Current;
    std::string system;
    DerivativeCapability derivative = DerivativeCapability::Unspecified;
    bool requires_derivative = false;
    std::string refresh;
};
void writeQuantityContracts(std::ostream&, const std::vector<FieldQuantityContract>&);
}
