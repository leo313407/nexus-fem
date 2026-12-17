#pragma once
#include "nexus/equation/local_response.hpp"

namespace Nexus {
namespace detail {
struct ScalarProductFunction {
    int factors[3] = {}, outputs = 0, coefficient = 0;
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters, PointOutput y) const {
        for (int d = 0; d < outputs; ++d) y[d] = x[coefficient] * x[factors[d]];
    }
    MFEM_HOST_DEVICE void direction(PointInput x, PointInput dx, PointParameters, PointOutput y) const {
        for (int d = 0; d < outputs; ++d)
            y[d] = x[coefficient] * dx[factors[d]] + dx[coefficient] * x[factors[d]];
    }
};
// One object supplies both the actual weak response and its exact numeric form.
class ScalarProductWeakResponse final : public LocalResponse {
public:
    ScalarProductWeakResponse(std::vector<int> factors, int coefficient)
        : form_{std::move(factors), coefficient, 1.0} {
        if (form_.factors.empty() || form_.factors.size() > 3 || coefficient < 0)
            throw std::runtime_error("Scalar weak product needs 1..3 factors and a coefficient channel");
        ScalarProductFunction function;
        function.outputs = form_.factors.size(); function.coefficient = coefficient;
        for (int d = 0; d < function.outputs; ++d) {
            if (form_.factors[d] < 0) throw std::runtime_error("Negative scalar product channel");
            function.factors[d] = form_.factors[d];
        }
        response_ = localResponse(function);
    }
    ScalarProductForm scalarProductForm() const override { return form_; }
    void evaluatePoint(const double* x, int e, int a, double* y) const override {
        response_->evaluatePoint(x, e, a, y);
    }
    void evaluate(const mfem::Vector& x, const mfem::Vector* dx, int np, int nq,
        const mfem::Array<int>& attrs, int outputs, mfem::Vector& y) const override {
        if (outputs != static_cast<int>(form_.factors.size()))
            throw std::runtime_error("Scalar weak product output mismatch");
        response_->evaluate(x, dx, np, nq, attrs, outputs, y);
    }
private:
    ScalarProductForm form_;
    std::shared_ptr<const LocalResponse> response_;
};
}
inline std::shared_ptr<const LocalResponse> scalarProductResponse(
    std::vector<int> factors, int coefficient_channel) {
    return std::make_shared<detail::ScalarProductWeakResponse>(std::move(factors), coefficient_channel);
}
inline std::shared_ptr<const LocalResponse> scalarGradientProductResponse(int dimension) {
    std::vector<int> factors;
    for (int d = 0; d < dimension; ++d) factors.push_back(d);
    return scalarProductResponse(std::move(factors), dimension);
}
}
