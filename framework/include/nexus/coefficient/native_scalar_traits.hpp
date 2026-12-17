#pragma once
#include "mfem.hpp"
#include <typeinfo>
namespace Nexus {
// These exact types promise that stored constants represent their evaluation.
// A subclass can override Eval/Project or time dependence and must not inherit
// constant-value, invariant-cache, or restricted-template capabilities by RTTI.
inline const mfem::ConstantCoefficient *nativeConstant(const mfem::Coefficient *value) {
    return value && typeid(*value) == typeid(mfem::ConstantCoefficient)
               ? static_cast<const mfem::ConstantCoefficient *>(value)
               : nullptr;
}
inline const mfem::PWConstCoefficient *nativeRegionalConstant(const mfem::Coefficient *value) {
    return value && typeid(*value) == typeid(mfem::PWConstCoefficient)
               ? static_cast<const mfem::PWConstCoefficient *>(value)
               : nullptr;
}
// MFEM's regional constant accessor is non-const even for value reads.
inline mfem::PWConstCoefficient *nativeRegionalConstant(mfem::Coefficient *value) {
    return const_cast<mfem::PWConstCoefficient *>(
        nativeRegionalConstant(static_cast<const mfem::Coefficient *>(value)));
}
inline bool nativeStaticScalar(const mfem::Coefficient *value) {
    return nativeConstant(value) || nativeRegionalConstant(value);
}
} // namespace Nexus
