#pragma once

#include "nexus/coefficient/scalar_coefficient.hpp"

#include <map>
#include <memory>
#include <string>
#include <cstdint>
#include <vector>

namespace Nexus {
namespace detail { class ExpressionCoefficientAdapter; class CoupledExpressionCoefficientAdapter; }

class RevisedCoefficient {
public:
    virtual ~RevisedCoefficient()=default;
    virtual std::uint64_t revision()const=0;
};
// Time-only functions per material attribute. No spatial sampling, physical
// model or case identity is embedded in this native coefficient adapter.
class RegionalTimeCoefficient final:public ScalarCoefficient {
public:
    explicit RegionalTimeCoefficient(const std::string& expressions);
    ~RegionalTimeCoefficient()override;
    CoefficientExecutionKind executionKind()const noexcept override{return CoefficientExecutionKind::Native;}
    mfem::Coefficient& coefficient()override;
    void setTime(double)override;
private:struct Impl;std::unique_ptr<Impl> impl_;
};

class ExpressionScalarCoefficient final : public ScalarCoefficient {
public:
    ExpressionScalarCoefficient(std::string expression,
                                std::map<std::string, double> parameters,
                                int dimension);
    ~ExpressionScalarCoefficient() override;

    CoefficientExecutionKind executionKind() const noexcept override {
        return CoefficientExecutionKind::DeviceEvaluated;
    }
    mfem::Coefficient& coefficient() override;
    void setTime(double time) override;
    void update(const CoefficientUpdateContext& context) override;
    bool prescribedFunction() const override { return true; }
    const std::string& expression() const noexcept { return expression_; }
    std::uint64_t projectionCount() const noexcept;
    double evaluate(const mfem::Vector& coordinates,double time)const;

private:
    std::string expression_;
    std::unique_ptr<detail::ExpressionCoefficientAdapter> coefficient_;
};

class CoupledExpressionScalarCoefficient final : public ScalarCoefficient {
public:
    CoupledExpressionScalarCoefficient(std::string expression,
                                       std::map<std::string, double> parameters,
                                       int dimension,
                                       std::vector<std::string> variables,
                                       std::vector<const mfem::GridFunction*> fields);
    ~CoupledExpressionScalarCoefficient() override;
    CoefficientExecutionKind executionKind() const noexcept override {
        return CoefficientExecutionKind::DeviceEvaluated;
    }
    mfem::Coefficient& coefficient() override;
    bool usesQuadratureData() const override { return true; }
    void setTime(double time) override;
    void update(const CoefficientUpdateContext& context) override;
    std::uint64_t projectionCount() const noexcept;
    std::unique_ptr<StateSnapshot> checkpointState()override;

private:
    std::unique_ptr<detail::CoupledExpressionCoefficientAdapter> coefficient_;
};

} // namespace Nexus
