#include "nexus/equation/equation_definition.hpp"
#include "nexus/equation/scalar_product.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/mesh/mesh_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
struct Law {
    double scale;
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters, Nexus::PointOutput y) const {
        y[0] = scale * (1 + .2 * x[0]) * (1 + .1 * x[1]);
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        y[0] = scale * (.2 * (1 + .1 * x[1]) * dx[0] + .1 * (1 + .2 * x[0]) * dx[1]);
    }
};
// The value is legal at zero, but its temperature partial is not. Explicitly
// frozen input must not request that partial just to multiply a current gradient.
struct FrozenSqrt {
    MFEM_HOST_DEVICE void value(Nexus::PointInput x, Nexus::PointParameters, Nexus::PointOutput y) const {
        y[0] = 1 + sqrt(x[0]);
    }
    MFEM_HOST_DEVICE void direction(Nexus::PointInput x, Nexus::PointInput dx,
                                    Nexus::PointParameters, Nexus::PointOutput y) const {
        y[0] = .5 / sqrt(x[0]) * dx[0];
    }
};
// A decorator without a declared numeric form must stay on the general path.
class OpaqueScale final : public Nexus::LocalResponse {
public:
    explicit OpaqueScale(std::shared_ptr<const Nexus::LocalResponse> response) : response_(std::move(response)) {}
    void evaluatePoint(const double* x, int e, int a, double* y) const override {
        response_->evaluatePoint(x,e,a,y); y[0]*=2; y[1]*=2;
    }
    void evaluate(const mfem::Vector& x,const mfem::Vector* dx,int np,int nq,
        const mfem::Array<int>& attrs,int outputs,mfem::Vector& y) const override {
        response_->evaluate(x,dx,np,nq,attrs,outputs,y); y*=2;
    }
private: std::shared_ptr<const Nexus::LocalResponse> response_;
};
void close(double got, double expected) {
    if (!std::isfinite(got) || std::abs(got - expected) > 2e-12 * std::max(1., std::abs(expected)))
        throw std::runtime_error("Compiled material differs from independent scalar formula");
}
}
int main(int argc, char** argv) {
    try {
        Nexus::RuntimeContext runtime(argc, argv, argc > 1 ? argv[1] : "cpu");
        Nexus::MeshRegistry meshes;
        Nexus::MeshConfig mesh; mesh.name = "mesh"; mesh.nx = mesh.ny = 1;
        meshes.create(mesh, runtime.communicator());
        Nexus::FieldRegistry fields;
        for (const auto& name : {"T", "p"}) {
            Nexus::FieldConfig f; f.name=name; f.mesh="mesh"; f.family="H1"; f.order=1;
            f.quantity=name==std::string("T")?"temperature":"pressure";
            f.unit=name==std::string("T")?"K":"Pa";
            fields.create(f,meshes);
        }
        {
            auto response=std::make_shared<Nexus::ScalarMaterialResponse>(
                std::vector<Nexus::QuantityContract>{{"temperature","temperature","K"},{"pressure","pressure","Pa"}},
                Nexus::QuantityContract{"k","thermal_conductivity","W/(m K)"},
                Nexus::ScalarMaterialResponse::Data{Nexus::localResponse(Law{1.}),"original",{{"qualified_formula","7"}}});
            auto saved=response->checkpoint();auto frozen=response->frozen();
            if(saved.formula_revisions.at("qualified_formula")!="7" || frozen->data().formula_revisions!=saved.formula_revisions)
                throw std::runtime_error("Material snapshot lost formula identity");
            response->replace({Nexus::localResponse(Law{2.}),"edited",{{"qualified_formula","8"}}});
            response->replace(saved);
            if(response->data().formula_revisions!=saved.formula_revisions)
                throw std::runtime_error("Material rollback lost formula identity");
        }
        auto law=std::make_shared<Nexus::ScalarMaterialResponse>(
            std::vector<Nexus::QuantityContract>{{"temperature","temperature","K"},{"pressure","pressure","Pa"}},
            Nexus::QuantityContract{"k","thermal_conductivity","W/(m K)"},
            Nexus::ScalarMaterialResponse::Data{Nexus::localResponse(Law{2.}),"law@2"});
        std::map<std::string,Nexus::MaterialStateConfig> states;
        states["temperature"].field="T"; states["temperature"].unit="K"; states["temperature"].time_level="snapshot";
        states["pressure"].field="p"; states["pressure"].unit="Pa"; states["pressure"].time_level="current";
        Nexus::LocalContribution term; term.name="flux";term.test_field="T";term.affine=true;
        term.reads={{"T",Nexus::EvaluationChannel::Gradient,0},{"T",Nexus::EvaluationChannel::Gradient,1}};
        term.tests={{Nexus::EvaluationChannel::Gradient,0},{Nexus::EvaluationChannel::Gradient,1}};
        term.response=Nexus::scalarGradientProductResponse(2);
        term.materials={Nexus::bindScalarMaterial("k",law,states,fields)};
        auto compiled=Nexus::lowerMaterialContribution(term,fields).response;
        if(!compiled->compiledScalarProduct())throw std::runtime_error("Compiler was not selected");
        auto snapshot=compiled->snapshot();
        mfem::Array<int> attrs(1);attrs[0]=1;attrs.UseDevice();
        mfem::Vector x(8),dx(8),value,direction;
        // Two points, channel-major: gradients, frozen T, current p.
        const double data[]={3,4,5,6,7,8,9,10};
        const double delta[]={.2,.3,.4,.5,99,99,.6,.7};
        std::copy(data,data+8,x.HostWrite());std::copy(delta,delta+8,dx.HostWrite());
        x.UseDevice(true);dx.UseDevice(true);
        std::unique_ptr<Nexus::LocalLinearization> original_base;
        for(int revision=0;revision<2;++revision) {
            if(revision)law->replace({Nexus::localResponse(Law{4.}),"law@4"});
            compiled->evaluate(x,nullptr,2,2,attrs,2,value);
            compiled->evaluate(x,&dx,2,2,attrs,2,direction);
            auto tangent = compiled->linearize(x,2,2,attrs,2);
            if (!tangent) throw std::runtime_error("Compiled residual discarded base linearization");
            mfem::Vector cached_direction;
            tangent->apply(dx,cached_direction);
            const auto* y=value.HostRead();const auto* dy=direction.HostRead();
            for(int q=0;q<2;++q)for(int d=0;d<2;++d) {
                const double scale=revision?4.:2.;
                const double k=scale*(1+.2*data[4+q])*(1+.1*data[6+q]);
                const double dk=scale*.1*(1+.2*data[4+q])*delta[6+q];
                close(y[d*2+q],k*data[d*2+q]);
                close(dy[d*2+q],k*delta[d*2+q]+dk*data[d*2+q]);
                close(cached_direction.HostRead()[d*2+q],k*delta[d*2+q]+dk*data[d*2+q]);
            }
            if (!revision) original_base = std::move(tangent);
        }
        original_base->apply(dx,direction);
        close(direction.HostRead()[0],2.*(1+.2*7)*(1+.1*9)*.2 + 2.*.1*(1+.2*7)*.6*3.);
        auto scaled_term = term;
        scaled_term.response = std::make_shared<Nexus::ScaledLocalResponse>(term.response,-2.,2);
        scaled_term.response = std::make_shared<Nexus::ScaledLocalResponse>(scaled_term.response,3.,2);
        const auto scaled = Nexus::lowerMaterialContribution(scaled_term,fields).response;
        if (!scaled->compiledScalarProduct()) throw std::runtime_error("Known scaling lost compilation capability");
        for (bool tangent : {false,true}) {
            compiled->evaluate(x,tangent?&dx:nullptr,2,2,attrs,2,value);
            scaled->evaluate(x,tangent?&dx:nullptr,2,2,attrs,2,direction);
            for (int i=0;i<4;++i) close(direction.HostRead()[i],-6.*value.HostRead()[i]);
            if (tangent) {
                auto cached = scaled->linearize(x,2,2,attrs,2);
                if (!cached) throw std::runtime_error("Scaled product discarded base linearization");
                cached->apply(dx,direction);
                for (int i=0;i<4;++i) close(direction.HostRead()[i],-6.*value.HostRead()[i]);
            }
        }
        auto opaque_term = term;
        opaque_term.response = std::make_shared<OpaqueScale>(term.response);
        const auto opaque = Nexus::lowerMaterialContribution(opaque_term,fields).response;
        if (opaque->compiledScalarProduct()) throw std::runtime_error("Unknown decorator inherited an invalid numeric form");
        compiled->evaluate(x,nullptr,2,2,attrs,2,value);
        opaque->evaluate(x,nullptr,2,2,attrs,2,direction);
        for(int i=0;i<4;++i) close(direction.HostRead()[i],2.*value.HostRead()[i]);
        snapshot->evaluate(x,nullptr,2,2,attrs,2,value);
        close(value.HostRead()[0],2.*(1+.2*7)*(1+.1*9)*3);
        law->replace({Nexus::valueOnlyResponse(Law{3.}),"value-only"});
        // Replacement may remove compilation capability; ordinary evaluation
        // remains supported and must use the new numerical data.
        compiled->evaluate(x,nullptr,2,2,attrs,2,value);
        close(value.HostRead()[0],3.*(1+.2*7)*(1+.1*9)*3);
        law->replace({Nexus::localResponse(FrozenSqrt{}), "frozen-singular-partial"});
        states["pressure"].time_level = "snapshot";
        term.materials = {Nexus::bindScalarMaterial("k", law, states, fields)};
        const auto frozen = Nexus::lowerMaterialContribution(term, fields).response;
        x.HostWrite()[4] = x.HostWrite()[5] = 0.0;
        frozen->evaluate(x, &dx, 2, 2, attrs, 2, direction);
        if (!std::isfinite(direction.HostRead()[0]))
            throw std::runtime_error("Frozen material unnecessarily requested an undefined derivative");
        close(direction.HostRead()[0], .2);
        close(direction.HostRead()[3], .5);
        auto frozen_base = frozen->linearize(x,2,2,attrs,2);
        if (!frozen_base) throw std::runtime_error("Frozen material lost base linearization");
        frozen_base->apply(dx,direction);
        close(direction.HostRead()[0], .2);
        close(direction.HostRead()[3], .5);
        std::cout<<"compiled material: frozen direction, live revision, immutable base, fallback passed\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
