#include "nexus/coefficient/bound_vector_coefficient.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include <stdexcept>
namespace Nexus {
BoundVectorCoefficient::BoundVectorCoefficient(const std::vector<double> &constant,
                                               CouplingGraph &coupling, std::string source,
                                               std::string target, std::string quantity)
    : coupling_(coupling), source_(std::move(source)), target_(std::move(target)),
      quantity_(std::move(quantity)) {
    if (!constant.empty() && !source_.empty())
        throw std::runtime_error("Vector coefficient requires either a constant or a transfer");
    if (!constant.empty()) {
        value_.SetSize(constant.size());
        for (int i = 0; i < value_.Size(); ++i)
            value_[i] = constant[i];
        coefficient_ = std::make_unique<mfem::VectorConstantCoefficient>(value_);
    }
}
mfem::VectorCoefficient *BoundVectorCoefficient::coefficient() {
    if (!coefficient_ && !source_.empty())
        coefficient_ = std::make_unique<mfem::VectorGridFunctionCoefficient>(
            &coupling_.buffer(source_, target_, quantity_));
    return coefficient_.get();
}
double BoundVectorCoefficient::norm() const {
    if (value_.Size())
        return value_.Norml2();
    return coefficient_ ? coupling_.buffer(source_, target_, quantity_).Norml2() : 0.;
}
} // namespace Nexus
