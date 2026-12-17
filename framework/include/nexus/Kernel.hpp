#pragma once
#include "nexus/Parameters.hpp"

namespace Nexus {
// A value kernel pairs its scalar response with the test value.
// Implement validParams(), a constructor, value(Point), direction(Point, Point).
// Analytic directions are physical derivatives, not FE matrix entries.
struct ValueKernel {};
// A vector flux pairs with the gradient of a scalar test function.
// value/direction return PointVector. This does not introduce vector H1 fields.
struct FluxKernel {};
} // namespace Nexus
