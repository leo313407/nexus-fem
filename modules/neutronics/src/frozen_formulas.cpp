#include "nexus/neutronics/frozen_formulas.hpp"
#include "nexus/neutronics/FissionHeat.hpp"
#include <nexus/Components.hpp>
namespace Nexus {
namespace {
struct LinearFeedback {
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters p, PointOutput y) const {
        y[0] = p[0] + p[1] * (x[0] - p[2]);
    }
    MFEM_HOST_DEVICE void direction(PointInput, PointInput dx, PointParameters p,
                                    PointOutput y) const {
        y[0] = p[1] * dx[0];
    }
};
} // namespace
std::shared_ptr<const LocalResponse> linearFeedbackResponse(double base, double slope,
                                                            double reference) {
    return localResponse(LinearFeedback{}, {base, slope, reference});
}
std::shared_ptr<const LocalResponse> fissionHeatResponse(double ef, double sigma, double alpha,
                                                         double reference) {
    return Components::materialResponse<Neutronics::FissionHeat>(
               "neutronics.fission_heat",
               {{"ef", ef}, {"sigma0", sigma}, {"alpha", alpha}, {"reference", reference}})
        ->data()
        .response;
}
} // namespace Nexus
