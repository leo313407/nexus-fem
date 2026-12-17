#pragma once
#include "nexus/Parameters.hpp"

namespace Nexus {
// A stateless scalar material declares its property and named scalar inputs.
// Implement value(Point) and, for Current inputs, direction(Point, Point).
// The same formula is compiled for CPU and CUDA. No PropertyProvider is authored.
struct ScalarMaterial {};
} // namespace Nexus
