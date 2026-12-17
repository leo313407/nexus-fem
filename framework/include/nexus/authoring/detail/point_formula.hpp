#pragma once
#include "nexus/Kernel.hpp"
#include "nexus/equation/local_response.hpp"
#include <type_traits>
namespace Nexus::Authoring {
template<class T, class = void> struct HasDirection : std::false_type {};
template<class T> struct HasDirection<T, std::void_t<decltype(
    std::declval<const T&>().direction(std::declval<Point>(), std::declval<Point>()))>>
    : std::true_type {};

template<class T> struct Formula {
    T law;
    int dimension = 1;
    MFEM_HOST_DEVICE void value(PointInput x, PointParameters, PointOutput y) const {
        const auto result = law.value(Point{x.data, x.points, x.point});
        if constexpr (std::is_base_of<FluxKernel, T>::value)
            for (int d = 0; d < dimension; ++d) y[d] = result.dimension==dimension?result[d]:NAN;
        else y[0] = result;
    }
    MFEM_HOST_DEVICE void direction(PointInput x, PointInput dx,
                                    PointParameters, PointOutput y) const {
        const auto result = law.direction(Point{x.data, x.points, x.point}, Point{dx.data, dx.points, dx.point});
        if constexpr (std::is_base_of<FluxKernel, T>::value)
            for (int d = 0; d < dimension; ++d) y[d] = result.dimension==dimension?result[d]:NAN;
        else y[0] = result;
    }
};

}
