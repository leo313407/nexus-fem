#pragma once
#include "mfem.hpp"

namespace Nexus {
struct ScalarInput { int channel = 0; };
struct GradientInput { int channel = 0; int dimension = 0; };
// A small value, not a finite-element vector or a memory owner.
struct PointVector {
    double values[3] = {};
    int dimension = 0;
    MFEM_HOST_DEVICE double operator[](int d) const { return values[d]; }
    MFEM_HOST_DEVICE double& operator[](int d) { return values[d]; }
};
MFEM_HOST_DEVICE inline PointVector operator*(double a, PointVector x) {
    for (int d = 0; d < x.dimension; ++d) x[d] *= a;
    return x;
}
MFEM_HOST_DEVICE inline PointVector operator*(PointVector x, double a) { return a*x; }
MFEM_HOST_DEVICE inline PointVector operator+(PointVector x, PointVector y) {
    for (int d = 0; d < x.dimension; ++d) x[d] += y[d];
    return x;
}
struct Point {
    const double* data;
    int points;
    int point;
    MFEM_HOST_DEVICE double operator[](ScalarInput input) const {
        return data[input.channel * points + point];
    }
    MFEM_HOST_DEVICE PointVector operator[](GradientInput input) const {
        PointVector result; result.dimension = input.dimension;
        for (int d = 0; d < input.dimension; ++d)
            result[d] = data[(input.channel+d)*points+point];
        return result;
    }
};
} // namespace Nexus
