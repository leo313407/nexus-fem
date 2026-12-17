#include "nexus/diagnostics/l2_error.hpp"
#include "nexus/diagnostics/scalar_l2_observation.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
void close(double actual, double expected, const char *label) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > 3e-12 * std::max(1., expected))
        throw std::runtime_error(std::string(label) + ": " + std::to_string(actual) +
                                 " != " + std::to_string(expected));
}
template <class Action> void rejects(Action action, const std::string &message) {
    try { action(); }
    catch (const std::runtime_error &e) {
        if (std::string(e.what()).find(message) != std::string::npos) return;
        throw;
    }
    throw std::runtime_error("Missing rejection: " + message);
}

void check(mfem::Mesh &mesh, bool parallel) {
    mfem::H1_FECollection h1(2, 2);
    mfem::RT_FECollection rt(1, 2);
    auto space = [&](mfem::FiniteElementCollection &collection) -> std::unique_ptr<mfem::FiniteElementSpace> {
        if (parallel) return std::make_unique<mfem::ParFiniteElementSpace>(
            dynamic_cast<mfem::ParMesh *>(&mesh), &collection);
        return std::make_unique<mfem::FiniteElementSpace>(&mesh, &collection);
    };
    auto s = space(h1), v = space(rt);
    auto field = [&](mfem::FiniteElementSpace &f) -> std::unique_ptr<mfem::GridFunction> {
        if (parallel) return std::make_unique<mfem::ParGridFunction>(
            dynamic_cast<mfem::ParFiniteElementSpace *>(&f));
        return std::make_unique<mfem::GridFunction>(&f);
    };
    auto scalar = field(*s), vector = field(*v);
    mfem::FunctionCoefficient value([](const mfem::Vector &x) { return 1. + x[0]; });
    mfem::FunctionCoefficient exact([](const mfem::Vector &x, double t) {
        return (1. + t) * (1. + 2. * x[0]);
    });
    mfem::VectorFunctionCoefficient velocity(2, [](const mfem::Vector &x, mfem::Vector &y) {
        y.SetSize(2); y[0] = 1. + x[0]; y[1] = 2. - x[1];
    });
    mfem::VectorFunctionCoefficient exact_velocity(2, [](const mfem::Vector &x, double t, mfem::Vector &y) {
        y.SetSize(2); y[0] = 2. + x[0] + t; y[1] = 1. + x[1];
    });
    scalar->ProjectCoefficient(value); vector->ProjectCoefficient(velocity);
    Nexus::ScalarL2Observation observer;
    for (int order : {-1, 3, 8}) for (double time : {0., .25, 1.}) {
        exact.SetTime(time); exact_velocity.SetTime(time);
        const double error = std::sqrt(time*time + time*(1.+2.*time) + std::pow(1.+2.*time,2)/3.);
        const double norm = (1.+time)*std::sqrt(13./3.);
        const double vector_error = std::sqrt(std::pow(1.+time,2)+1./3.);
        const double vector_norm = std::sqrt(std::pow(2.+time,2)+(2.+time)+8./3.);
        close(observer.evaluate(*scalar,exact,order),error,"scalar absolute");
        close(observer.evaluate(*scalar,exact,order,true),error/norm,"scalar relative");
        close(Nexus::vectorL2Error(*vector,exact_velocity,order),vector_error,"vector absolute");
        close(Nexus::vectorL2Error(*vector,exact_velocity,order,true),vector_error/vector_norm,"vector relative");
        // The diagnostic fallback must have the same norm and state semantics.
        setenv("NEXUS_DISABLE_BATCHED_OBSERVATIONS","1",1);
        close(observer.evaluate(*scalar,exact,order,true),error/norm,"scalar fallback relative");
        unsetenv("NEXUS_DISABLE_BATCHED_OBSERVATIONS");
    }
    // Nonpolynomial references distinguish automatic, low and high orders.
    // A separate zero FE field supplies an independent MFEM reference norm.
    auto zero_scalar=field(*s), zero_velocity=field(*v);
    *zero_scalar=0.;*zero_velocity=0.;
    mfem::FunctionCoefficient curved([](const mfem::Vector &x){return std::exp(4.*x[0]);});
    mfem::VectorFunctionCoefficient curved_vector(2,[](const mfem::Vector &x,mfem::Vector &y){
        y.SetSize(2);y[0]=std::exp(4.*x[0]);y[1]=std::exp(2.*x[1]);
    });
    double low_scalar=0.,low_vector=0.;
    for(int order:{-1,0,8}) {
        const mfem::IntegrationRule *rules[mfem::Geometry::NumGeom];
        for(int g=0;g<mfem::Geometry::NumGeom;++g)rules[g]=&mfem::IntRules.Get(g,std::max(0,order));
        auto selected=order<0?nullptr:rules;
        const double expected=scalar->ComputeL2Error(curved,selected)/zero_scalar->ComputeL2Error(curved,selected);
        const double expected_vector=vector->ComputeL2Error(curved_vector,selected)/zero_velocity->ComputeL2Error(curved_vector,selected);
        close(observer.evaluate(*scalar,curved,order,true),expected,"scalar quadrature selection");
        close(Nexus::vectorL2Error(*vector,curved_vector,order,true),expected_vector,"vector quadrature selection");
        if(order==0){low_scalar=expected;low_vector=expected_vector;}
        if(order==8&&(std::abs(expected-low_scalar)<1e-6||std::abs(expected_vector-low_vector)<1e-6))
            throw std::runtime_error("Quadrature fixture does not distinguish integration orders");
    }
    mfem::ConstantCoefficient zero(0.);
    mfem::Vector zeros(2); zeros=0.; mfem::VectorConstantCoefficient zero_vector(zeros);
    rejects([&]{observer.evaluate(*scalar,zero,-1,true);},"reference norm is zero");
    rejects([&]{Nexus::vectorL2Error(*vector,zero_vector,-1,true);},"reference norm is zero");
    rejects([&]{observer.evaluate(*vector,zero);},"requires a scalar field");
    mfem::Vector wrong(3);wrong=1.;mfem::VectorConstantCoefficient wrong_dimension(wrong);
    rejects([&]{Nexus::vectorL2Error(*vector,wrong_dimension);},"dimension must match");
    // A reference that vanishes on part of the MPI partition is globally nonzero.
    *scalar=0.;*vector=0.;
    mfem::FunctionCoefficient partial([](const mfem::Vector &x){return x[0]<.5?0.:1.;});
    mfem::VectorFunctionCoefficient partial_vector(2,[](const mfem::Vector &x,mfem::Vector &y){
        y.SetSize(2);y=0.;y[0]=x[0]<.5?0.:1.;
    });
    close(observer.evaluate(*scalar,partial,-1,true),1.,"global scalar normalization");
    close(Nexus::vectorL2Error(*vector,partial_vector,-1,true),1.,"global vector normalization");
    // Triangle degree-three rules include negative weights. Both sides must
    // follow the error integrator's elementwise absolute-integral convention.
    mfem::FunctionCoefficient peak([](const mfem::Vector &x){
        const double a=4*x[0]-std::floor(4*x[0]),b=4*x[1]-std::floor(4*x[1]);
        return std::exp(-200.*((a-1./3.)*(a-1./3.)+(b-1./3.)*(b-1./3.)));
    });
    close(observer.evaluate(*scalar,peak,3,true),1.,"signed quadrature normalization");
}
} // namespace

int main(int argc,char **argv) {
    Nexus::RuntimeContext runtime(argc,argv,argc>1?argv[1]:"cpu","round_robin_shared");
    for (auto geometry : {mfem::Element::QUADRILATERAL,mfem::Element::TRIANGLE}) {
        auto mesh=mfem::Mesh::MakeCartesian2D(4,4,geometry,true,1.,1.);
        check(mesh,false);
        mfem::ParMesh parallel(runtime.communicator(),mesh);check(parallel,true);
    }
    for (double bad : {-3.,1.5,std::numeric_limits<double>::infinity()})
        rejects([&]{Nexus::l2IntegrationOrder(bad,2);},"integration_order");
    close(Nexus::l2IntegrationOrder(-2,2),5.,"declared-field integration rule");
    if(runtime.isRoot())std::cout<<"Scalar/vector relative L2, default/explicit rules, global normalization and invalid inputs passed\n";
}
