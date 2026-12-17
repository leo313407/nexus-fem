#pragma once

#include "nexus/coefficient/coefficient.hpp"
#include "nexus/state/state_transaction.hpp"
#include "mfem.hpp"

#include <type_traits>
#include <map>
#include <string>
#include <utility>

namespace Nexus {

struct ScalarFunctionPoint {
    double coordinates[3] = {0.0, 0.0, 0.0};
    double time = 0.0;
    int dimension = 0;

    MFEM_HOST_DEVICE double operator[](int component) const {
        return coordinates[component];
    }
};

class ScalarCoefficient : public CoefficientBase {
public:
    virtual ~ScalarCoefficient() = default;
    CoefficientValueKind valueKind() const noexcept final {
        return CoefficientValueKind::Scalar;
    }
    void setTime(double time) override { coefficient().SetTime(time); }
    virtual mfem::Coefficient& coefficient() = 0;
    virtual std::map<std::string,std::string> formulaRevisions() const { return {}; }
    virtual bool prescribedFunction() const { return false; }
    virtual bool usesQuadratureData() const { return false; }
    virtual std::unique_ptr<StateSnapshot> checkpointState() {
        const double time=coefficient().GetTime();return stateSnapshot([this,time]{setTime(time);});
    }
};

class ConstantScalarCoefficient final : public ScalarCoefficient {
public:
    explicit ConstantScalarCoefficient(double value) : coefficient_(value) {}
    CoefficientExecutionKind executionKind() const noexcept override {
        return CoefficientExecutionKind::Native;
    }
    mfem::Coefficient& coefficient() override { return coefficient_; }

private:
    mfem::ConstantCoefficient coefficient_;
};

namespace detail {

template <typename Function>
class DeviceScalarFunctionAdapter final : public mfem::Coefficient {
public:
    explicit DeviceScalarFunctionAdapter(Function function)
        : function_(std::move(function))
    {
        static_assert(std::is_trivially_copyable<Function>::value,
                      "Device coefficient functors must be trivially copyable");
    }

    double Eval(mfem::ElementTransformation& transformation,
                const mfem::IntegrationPoint& point) override
    {
        mfem::Vector coordinates;
        transformation.Transform(point, coordinates);
        ScalarFunctionPoint input;
        input.dimension = coordinates.Size();
        input.time = GetTime();
        for (int d = 0; d < input.dimension && d < 3; ++d) {
            input.coordinates[d] = coordinates[d];
        }
        return function_(input);
    }

    void Project(mfem::QuadratureFunction& values) override
    {
        auto& space = *values.GetSpace();
        if (auto* elements = dynamic_cast<mfem::QuadratureSpace*>(&space)) {
            projectElements(*elements, values);
            return;
        }
        if (auto* faces = dynamic_cast<mfem::FaceQuadratureSpace*>(&space)) {
            projectFaces(*faces, values);
            return;
        }
        mfem::Coefficient::Project(values);
    }

private:
    static void requireUniformRule(mfem::QuadratureSpaceBase& space)
    {
        const auto* rule = &space.GetIntRule(0);
        for (int entity = 1; entity < space.GetNE(); ++entity) {
            MFEM_VERIFY(&space.GetIntRule(entity) == rule,
                        "Device coefficient projection requires one integration rule");
        }
    }

    void projectElements(mfem::QuadratureSpace& space,
                         mfem::QuadratureFunction& values)
    {
        if (space.GetNE() == 0) { values = 0.0; return; }
        requireUniformRule(space);
        const auto& rule = space.GetIntRule(0);
        const int entities = space.GetNE();
        const int points = rule.GetNPoints();
        const int dimension = space.GetMesh()->SpaceDimension();
        auto* geometry = space.GetMesh()->GetGeometricFactors(
            rule, mfem::GeometricFactors::COORDINATES);
        project(geometry->X, entities, points, dimension, values);
    }

    void projectFaces(mfem::FaceQuadratureSpace& space,
                      mfem::QuadratureFunction& values)
    {
        if (space.GetNE() == 0) { values = 0.0; return; }
        requireUniformRule(space);
        const auto& rule = space.GetIntRule(0);
        const int entities = space.GetNE();
        const int points = rule.GetNPoints();
        const int dimension = space.GetMesh()->SpaceDimension();
        auto* geometry = space.GetMesh()->GetFaceGeometricFactors(
            rule, mfem::FaceGeometricFactors::COORDINATES, space.GetFaceType());
        project(geometry->X, entities, points, dimension, values);
    }

public:
    void project(const mfem::Vector& coordinates, int entities, int points,
                 int dimension, mfem::QuadratureFunction& values)
    {
        values.SetVDim(1);
        MFEM_VERIFY(dimension <= 3, "Scalar function supports at most 3D coordinates");
        MFEM_VERIFY(values.Size() == entities * points,
                    "Unexpected scalar quadrature storage size");
        const auto x = mfem::Reshape(coordinates.Read(), points, dimension, entities);
        auto output = mfem::Reshape(values.Write(), points, entities);
        const Function function = function_;
        const double evaluation_time = GetTime();
        mfem::forall(entities * points, [=] MFEM_HOST_DEVICE(int index) {
            const int point = index % points;
            const int entity = index / points;
            ScalarFunctionPoint input;
            input.dimension = dimension;
            input.time = evaluation_time;
            for (int d = 0; d < dimension; ++d) {
                input.coordinates[d] = x(point, d, entity);
            }
            output(point, entity) = function(input);
        });
    }

private:
    Function function_;
};

} // namespace detail

template <typename Function>
class DeviceFunctionScalarCoefficient final : public ScalarCoefficient {
public:
    // Function must be trivially copyable and callable on host and device,
    // normally by marking its call operator with MFEM_HOST_DEVICE.
    explicit DeviceFunctionScalarCoefficient(Function function, std::map<std::string,std::string> revisions = {})
        : coefficient_(std::move(function)), revisions_(std::move(revisions))
    {
    }

    CoefficientExecutionKind executionKind() const noexcept override {
        return CoefficientExecutionKind::DeviceEvaluated;
    }
    mfem::Coefficient& coefficient() override { return coefficient_; }

private:
    std::map<std::string,std::string> formulaRevisions() const override { return revisions_; }
    bool prescribedFunction() const override { return true; }
    detail::DeviceScalarFunctionAdapter<Function> coefficient_;
    std::map<std::string,std::string> revisions_;
};

template <typename Function>
DeviceFunctionScalarCoefficient(Function)
    -> DeviceFunctionScalarCoefficient<typename std::decay<Function>::type>;

} // namespace Nexus
