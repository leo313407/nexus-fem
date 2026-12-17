#pragma once
#include "nexus/material/frozen_response_coefficient.hpp"
namespace Nexus {
// Physical formulas consumed by the platform's explicit frozen-coefficient adapter.
std::shared_ptr<const LocalResponse> linearFeedbackResponse(double base, double slope,
                                                            double reference);
std::shared_ptr<const LocalResponse> fissionHeatResponse(double ef, double sigma, double alpha,
                                                         double reference);
} // namespace Nexus
