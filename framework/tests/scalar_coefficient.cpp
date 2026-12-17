#include "nexus/coefficient/scalar_coefficient.hpp"
#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "nexus/coefficient/table_scalar_coefficient.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/registry/component_parameter_schema.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <map>
#include <fstream>
#include <stdexcept>

namespace {

struct SpatialFunction {
    MFEM_HOST_DEVICE double operator()(const Nexus::ScalarFunctionPoint& point) const {
        return point[0] + 2.0 * point[1];
    }
};

struct TemporalFunction {
    MFEM_HOST_DEVICE double operator()(const Nexus::ScalarFunctionPoint& point) const {
        return 1.0 + 2.0 * point.time;
    }
};

struct SpaceTimeFunction {
    MFEM_HOST_DEVICE double operator()(const Nexus::ScalarFunctionPoint& point) const {
        return point[0] + point[1] + point.time;
    }
};

void requireClose(double actual, double expected, const char* label)
{
    if (std::abs(actual - expected) > 1.0e-12) {
        throw std::runtime_error(std::string(label) + " returned " +
                                 std::to_string(actual) + ", expected " +
                                 std::to_string(expected));
    }
}

double evaluate(Nexus::ScalarCoefficient& coefficient,
                mfem::ElementTransformation& transformation,
                const mfem::IntegrationPoint& point)
{
    return coefficient.coefficient().Eval(transformation, point);
}

} // namespace

int main(int argc, char** argv)
{
    try {
        const char* device_configuration = argc > 1 ? argv[1] : "cpu";
        mfem::Device device(device_configuration);
        mfem::Mesh mesh =
            mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL);
        auto& transformation = *mesh.GetElementTransformation(0);
        const auto& center = mfem::Geometries.GetCenter(mfem::Geometry::SQUARE);

        Nexus::ConstantScalarCoefficient constant(3.25);
        if (constant.valueKind() != Nexus::CoefficientValueKind::Scalar) {
            throw std::runtime_error("Scalar coefficient reported the wrong value kind");
        }
        if (constant.executionKind() != Nexus::CoefficientExecutionKind::Native) {
            throw std::runtime_error("Constant coefficient is not marked device-native");
        }
        requireClose(evaluate(constant, transformation, center), 3.25, "constant");

        Nexus::DeviceFunctionScalarCoefficient spatial(SpatialFunction{});
        requireClose(evaluate(spatial, transformation, center), 1.5, "spatial function");

        Nexus::DeviceFunctionScalarCoefficient temporal(TemporalFunction{});
        temporal.setTime(1.25);
        requireClose(evaluate(temporal, transformation, center), 3.5, "temporal function");

        Nexus::DeviceFunctionScalarCoefficient space_time(SpaceTimeFunction{});
        Nexus::CoefficientBase& base = space_time;
        base.setTime(2.0);
        requireClose(evaluate(space_time, transformation, center), 3.0,
                     "space-time function");

        if (space_time.executionKind() !=
            Nexus::CoefficientExecutionKind::DeviceEvaluated) {
            throw std::runtime_error("Function coefficient is not marked device-evaluated");
        }
        bool host_provider_rejected = false;
        try {
            Nexus::requireCoefficientExecution(
                Nexus::CoefficientExecutionKind::HostEvaluated, true, true,
                "test provider");
        } catch (const std::runtime_error&) { host_provider_rejected = true; }
        if (!host_provider_rejected) {
            throw std::runtime_error("CUDA/PA accepted a host-only coefficient provider");
        }
        Nexus::requireCoefficientExecution(
            Nexus::CoefficientExecutionKind::HostEvaluated, false, true,
            "CPU provider");

        const mfem::IntegrationRule& rule = mfem::IntRules.Get(
            mfem::Geometry::SQUARE, 3);
        mfem::QuadratureSpace quadrature_space(mesh, rule);
        mfem::QuadratureFunction projected(&quadrature_space);
        space_time.coefficient().Project(projected);
        const double* projected_values = projected.HostRead();
        for (int i = 0; i < projected.Size(); ++i) {
            const auto& point = rule.IntPoint(i);
            requireClose(projected_values[i], point.x + point.y + 2.0,
                         "device quadrature projection");
        }

        Nexus::ExpressionScalarCoefficient expression(
            "amplitude*exp(-decay*t)*(sin(pi*x)^2+cos(pi*y)^2)"
            "+clamp(x+y,0,1)",
            {{"amplitude", 2.0}, {"decay", 0.5}}, 2);
        expression.setTime(0.25);
        requireClose(evaluate(expression, transformation, center),
                     2.0 * std::exp(-0.125) + 1.0,
                     "parsed expression host evaluation");

        mfem::QuadratureFunction expression_values(&quadrature_space);
        expression.coefficient().Project(expression_values);
        mfem::QuadratureFunction expression_values_reused(&quadrature_space);
        expression.coefficient().Project(expression_values_reused);
        mfem::QuadratureSpace equivalent_space(mesh, rule);
        mfem::QuadratureFunction equivalent_values(&equivalent_space);
        expression.coefficient().Project(equivalent_values);
        if (expression.projectionCount() != 1) {
            throw std::runtime_error(
                "expression cache did not reuse an equivalent quadrature context");
        }
        const double* expression_output = expression_values.HostRead();
        for (int i = 0; i < expression_values.Size(); ++i) {
            const auto& point = rule.IntPoint(i);
            const double shape = std::pow(std::sin(M_PI * point.x), 2.0) +
                                 std::pow(std::cos(M_PI * point.y), 2.0);
            const double sum = std::min(1.0, std::max(0.0, point.x + point.y));
            requireClose(expression_output[i],
                         2.0 * std::exp(-0.125) * shape + sum,
                         "parsed expression device projection");
        }
        expression.update({0.25, 1});
        expression.coefficient().Project(expression_values_reused);
        if (expression.projectionCount() != 2) {
            throw std::runtime_error("expression cache ignored a dependency revision");
        }

        // Dense regular tables use the same lookup for host Eval and PA projection.
        const std::string table_path = "/tmp/nexus-table-coefficient.yaml";
        {
            std::ofstream table(table_path);
            table << "axis_order: [x, y]\n"
                     "axes:\n  x: [0.0, 1.0]\n  y: [0.0, 2.0]\n"
                     "values: [[0.0, 2.0], [1.0, 3.0]]\n";
        }
        Nexus::TableScalarCoefficient table_coefficient(
            table_path, {"x", "y"}, "linear", "error", {}, {}, 2);
        requireClose(evaluate(table_coefficient, transformation, center), 1.0,
                     "table bilinear interpolation");
        mfem::QuadratureFunction table_values(&quadrature_space);
        table_coefficient.coefficient().Project(table_values);
        for (int i = 0; i < table_values.Size(); ++i) {
            const auto& point = rule.IntPoint(i);
            requireClose(table_values.HostRead()[i], point.x + point.y,
                         "table quadrature interpolation");
        }
        if (table_coefficient.executionKind() !=
            Nexus::CoefficientExecutionKind::DeviceEvaluated) {
            throw std::runtime_error("table coefficient is not device-evaluated");
        }
        bool table_range_rejected = false;
        try {
            mfem::IntegrationPoint outside = center;
            outside.x = 2.0;
            (void)evaluate(table_coefficient, transformation, outside);
        } catch (const std::runtime_error&) { table_range_rejected = true; }
        if (!table_range_rejected) {
            throw std::runtime_error("table error extrapolation accepted an outside point");
        }
        {
            std::ofstream mismatch(table_path);
            mismatch << "axis_order: [y, x]\n"
                        "axes:\n  x: [0.0, 1.0]\n  y: [0.0, 2.0]\n"
                        "values: [[0.0, 2.0], [1.0, 3.0]]\n";
        }
        bool axis_order_rejected = false;
        try {
            Nexus::TableScalarCoefficient invalid_order(
                table_path, {"x", "y"}, "linear", "error", {}, {}, 2);
        } catch (const std::runtime_error&) { axis_order_rejected = true; }
        if (!axis_order_rejected) {
            throw std::runtime_error("table accepted a mismatched axis order");
        }
        {
            std::ofstream table(table_path);
            table << "axis_order: [x, y]\n"
                     "axes:\n  x: [0.0, 1.0]\n  y: [0.0, 2.0]\n"
                     "values: [[0.0, 2.0], [1.0, 3.0]]\n";
        }
        mfem::H1_FECollection table_collection(1, 2);
        mfem::FiniteElementSpace table_space(&mesh, &table_collection);
        mfem::GridFunction temperature(&table_space), pressure(&table_space);
        temperature = 0.25;
        pressure = 1.5;
        Nexus::TableScalarCoefficient field_table(
            table_path, {"x", "y"}, "linear", "clamp",
            {&temperature, &pressure}, {0, 1}, 2);
        requireClose(evaluate(field_table, transformation, center), 1.75,
                     "table two-field interpolation");
        if (!field_table.usesQuadratureData()) {
            throw std::runtime_error("field table did not advertise quadrature data");
        }
        const std::string csv_path = "/tmp/nexus-table-coefficient.csv";
        {
            std::ofstream csv(csv_path);
            csv << "x,y,value\n0,0,0\n0,2,2\n1,0,1\n1,2,3\n";
        }
        Nexus::TableScalarCoefficient csv_table(
            csv_path, {"x", "y"}, "linear", "error", {}, {}, 2);
        requireClose(evaluate(csv_table, transformation, center), 1.0,
                     "CSV table interpolation");

        {
            mfem::H1_FECollection coupled_collection(1, 2);
            mfem::FiniteElementSpace coupled_space(&mesh, &coupled_collection);
            mfem::GridFunction field_a(&coupled_space), field_b(&coupled_space);
            field_a = 2.0;
            field_b = 3.0;
            Nexus::CoupledExpressionScalarCoefficient coupled(
                "a*b + temperature + x", {}, 2,
                {"a", "b", "temperature"}, {&field_a, &field_b, &field_a});
            requireClose(evaluate(coupled, transformation, center), 8.5,
                         "coupled expression host fallback");
            if (coupled.executionKind() !=
                    Nexus::CoefficientExecutionKind::DeviceEvaluated ||
                !coupled.usesQuadratureData()) {
                throw std::runtime_error(
                    "coupled expression is not marked as device qdata");
            }
            mfem::QuadratureFunction coupled_values(&quadrature_space);
            coupled.coefficient().Project(coupled_values);
            const double* coupled_output = coupled_values.HostRead();
            for (int i = 0; i < coupled_values.Size(); ++i) {
                requireClose(coupled_output[i], 8.0 + rule.IntPoint(i).x,
                             "coupled expression device projection");
            }
            mfem::QuadratureFunction coupled_values_reused(&equivalent_space);
            coupled.coefficient().Project(coupled_values_reused);
            if (coupled.projectionCount() != 1) {
                throw std::runtime_error(
                    "coupled expression cache did not reuse qdata");
            }
            field_a = 4.0;
            coupled.update({0.0, 1});
            coupled.coefficient().Project(coupled_values_reused);
            const double* refreshed_output = coupled_values_reused.HostRead();
            for (int i = 0; i < coupled_values_reused.Size(); ++i) {
                requireClose(refreshed_output[i], 16.0 + rule.IntPoint(i).x,
                             "coupled expression revision refresh");
            }
            if (coupled.projectionCount() != 2) {
                throw std::runtime_error(
                    "coupled expression cache ignored a dependency revision");
            }
        }

        Nexus::ComponentParameterSchema schema;
        schema.required("coefficient", Nexus::ComponentParameterKind::CoefficientInput)
              .optional("scale", Nexus::ComponentParameterKind::Scalar, 2.0)
              .optional("direction", Nexus::ComponentParameterKind::Vector,
                        std::vector<double>{1.0, 0.0})
              .optional("label", Nexus::ComponentParameterKind::String,
                        std::string("load"))
              .required("field", Nexus::ComponentParameterKind::FieldReference)
              .enumeration("mode", false, {"weak", "strong"}, "weak");
        const auto resolved = schema.resolve(
            {{"coefficient", std::string("forcing")},
             {"field", std::string("temperature")}}, {"temperature"});
        if (std::get<double>(resolved.at("scale")) != 2.0 ||
            std::get<std::string>(resolved.at("mode")) != "weak") {
            throw std::runtime_error("component parameter schema defaults failed");
        }
        bool missing_required_rejected = false;
        try { (void)schema.resolve({{"field", std::string("temperature")}}); }
        catch (const std::runtime_error&) { missing_required_rejected = true; }
        if (!missing_required_rejected) {
            throw std::runtime_error("component schema accepted a missing coefficient");
        }

        bool unknown_dependency_rejected = false;
        try {
            Nexus::CoefficientConfig dependent;
            dependent.name = "dependent";
            dependent.type = "value";
            dependent.depends_on = {"missing"};
            Nexus::CoefficientRegistry invalid({dependent});
        } catch (const std::runtime_error&) { unknown_dependency_rejected = true; }
        if (!unknown_dependency_rejected) {
            throw std::runtime_error("coefficient DAG accepted an unknown dependency");
        }
        bool dependency_cycle_rejected = false;
        try {
            Nexus::CoefficientConfig first;
            first.name = "first";
            first.type = "value";
            first.depends_on = {"second"};
            Nexus::CoefficientConfig second;
            second.name = "second";
            second.type = "value";
            second.depends_on = {"first"};
            Nexus::CoefficientRegistry invalid({first, second});
        } catch (const std::runtime_error&) { dependency_cycle_rejected = true; }
        if (!dependency_cycle_rejected) {
            throw std::runtime_error("coefficient DAG accepted a dependency cycle");
        }

        bool rejected_dimension = false;
        try {
            Nexus::ExpressionScalarCoefficient invalid("1+z", {}, 2);
        } catch (const std::runtime_error&) {
            rejected_dimension = true;
        }
        if (!rejected_dimension) {
            throw std::runtime_error("2D expression accepted reserved 3D symbol z");
        }

        Nexus::ExpressionScalarCoefficient arithmetic(
            "-2^2 + 2^3^2/128 + 5%2", {}, 1);
        requireClose(evaluate(arithmetic, transformation, center), 1.0,
                     "expression precedence and arithmetic");

        Nexus::ExpressionScalarCoefficient functions(
            "min(max(-2,-1),3)+sqrt(9)+log(e)+log10(100)+abs(-4)"
            "+floor(1.8)+ceil(1.2)+atan2(0,-1)/pi",
            {}, 1);
        requireClose(evaluate(functions, transformation, center), 13.0,
                     "expression mathematical functions");

        Nexus::ExpressionScalarCoefficient transcendental(
            "sin(pi/2)+cos(0)+tan(0)+asin(1)+acos(1)+atan(1)"
            "+sinh(0)+cosh(0)+tanh(0)+erf(0)+erfc(0)",
            {}, 1);
        requireClose(evaluate(transcendental, transformation, center),
                     4.0 + 0.75 * M_PI,
                     "expression transcendental functions");

        Nexus::ExpressionScalarCoefficient conditional(
            "if(x==0.5 && t>0, pow(2,3), 0) + (x<0 ? 10 : 1)", {}, 1);
        conditional.setTime(1.0);
        requireClose(evaluate(conditional, transformation, center), 9.0,
                     "expression conditions and logic");

        std::cout << "scalar coefficient constant, functor, and parsed expression "
                     "evaluation passed on " << device_configuration << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "scalar coefficient test failed: " << error.what() << '\n';
        return 1;
    }
}
