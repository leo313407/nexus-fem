#pragma once
#include "nexus/Parameters.hpp"
#include "nexus/coefficient/scalar_coefficient.hpp"
namespace Nexus {
using FunctionPoint = ScalarFunctionPoint;
// A prescribed scalar function of coordinates, time and constant parameters.
// Implement validParams(), constructor, and value(FunctionPoint).
struct ScalarFunction {};
}
