#pragma once

#include "mfem.hpp"

#include <vector>

namespace Nexus {

// Physics-independent boundary data for an essential normal trace.
class NormalValueBoundaryCondition {
public:
    virtual ~NormalValueBoundaryCondition() = default;

    const std::vector<int>& normalAttributes() const noexcept { return attributes_; }
    double normalValue() const noexcept { return value_; }

protected:
    NormalValueBoundaryCondition(std::vector<int> attributes, double value);

private:
    std::vector<int> attributes_;
    double value_ = 0.0;
};

// Physics-independent boundary data for a natural tangential flux trace.
class TangentialFluxBoundaryCondition {
public:
    virtual ~TangentialFluxBoundaryCondition() = default;

    const std::vector<int>& tangentialAttributes() const noexcept { return attributes_; }
    double tangentialFlux() const noexcept { return flux_; }

protected:
    TangentialFluxBoundaryCondition(std::vector<int> attributes, double flux);

private:
    std::vector<int> attributes_;
    double flux_ = 0.0;
};

struct AxisAlignedBoundaryNormal {
    int attribute = 0;
    int component = -1;
};

// Resolve each selected straight boundary attribute to x/y/z component 0/1/2.
// This deliberately rejects oblique and curved boundaries in the initial API.
std::vector<AxisAlignedBoundaryNormal> axisAlignedBoundaryNormals(
    mfem::Mesh& mesh, const std::vector<int>& attributes,
    double tolerance = 1.0e-10);

} // namespace Nexus
