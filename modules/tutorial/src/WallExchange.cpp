#include "WallExchange.hpp"
Nexus::Parameters WallExchange::validParams() {
    Nexus::Parameters p;
    return p.real("transfer", 3.0, "W/(m2 K)", "Prescribed boundary coefficient");
}
WallExchange::WallExchange(const Nexus::Parameters &p) : value_(p.real("transfer")) {}
MFEM_HOST_DEVICE double WallExchange::value(Nexus::FunctionPoint) const {
    return value_;
}
