#pragma once
#include "mfem.hpp"
#include <memory>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <type_traits>
#include <stdexcept>
namespace Nexus {
// Views passed to a statically compiled quadrature-point function. Data are
// channel-major; no host callback or virtual dispatch occurs inside the loop.
struct PointInput {
    const double* data;
    int points, point;
    MFEM_HOST_DEVICE double operator[](int channel) const { return data[channel * points + point]; }
};
struct PointOutput {
    double* data;
    int points, point;
    MFEM_HOST_DEVICE double& operator[](int channel) const { return data[channel * points + point]; }
};
struct PointParameters {
    const double* data;
    int element, attribute;
    MFEM_HOST_DEVICE double operator[](int index) const { return data[index]; }
};

// Optional platform-produced tangent bound to an immutable, validated base.
// Point-function authors retain the same value/direction protocol.
class LocalLinearization {
public:
    virtual ~LocalLinearization()=default;
    virtual void apply(const mfem::Vector& direction,mfem::Vector& result)const=0;
};

// Compiled routing for a bounded scalar material/product program. Larger or
// unsupported programs retain the ordinary material composition path.
struct ScalarProductBinding {
    static constexpr int max_inputs = 16;
    int inputs = 0, outputs = 0;
    int slots[max_inputs] = {};
    double constants[max_inputs] = {};
    bool active[max_inputs] = {};
    int factors[3] = {};
    bool positive = false;
    double scale = 1.0;
    double minimum = -1e300, maximum = 1e300;
};

// Exact numeric form supplied by the response that implements it. Unknown
// response decorators retain the generic path instead of inheriting a stale tag.
struct ScalarProductForm {
    std::vector<int> factors;
    int coefficient_channel = -1;
    double scale = 1.0;
};
class LocalResponse {
public:
    virtual ~LocalResponse() = default;
    virtual ScalarProductForm scalarProductForm() const { return {}; }
    virtual std::shared_ptr<const LocalResponse> compileScalarProduct(
        const ScalarProductBinding&) const { return {}; }
    virtual bool compiledScalarProduct() const { return false; }
    virtual std::unique_ptr<LocalLinearization> linearize(const mfem::Vector&,int,int,
        const mfem::Array<int>&,int)const{return {}; }
    virtual std::uint64_t dataRevision() const { return 0; }
    virtual std::shared_ptr<const LocalResponse> snapshot() const { return {}; }
    virtual void evaluatePoint(const double* input, int element, int attribute, double* output) const = 0;
    virtual void evaluate(const mfem::Vector& input, const mfem::Vector* direction,
                          int points, int points_per_element, const mfem::Array<int>& attributes,
                          int outputs, mfem::Vector& result) const = 0;
};

class ScaledLocalResponse final:public LocalResponse {
public:
    ScaledLocalResponse(std::shared_ptr<const LocalResponse> response,double scale,int outputs):response_(std::move(response)),scale_(scale),outputs_(outputs){}
    ScalarProductForm scalarProductForm() const override {
        auto form = response_->scalarProductForm(); form.scale *= scale_; return form;
    }
    std::uint64_t dataRevision()const override{return response_->dataRevision();}
    std::shared_ptr<const LocalResponse> snapshot()const override{auto p=response_->snapshot();return std::make_shared<ScaledLocalResponse>(p?p:response_,scale_,outputs_);}
    void evaluatePoint(const double* x,int e,int a,double* y)const override{response_->evaluatePoint(x,e,a,y);for(int i=0;i<outputs_;++i)y[i]*=scale_;}
    void evaluate(const mfem::Vector& x,const mfem::Vector* dx,int np,int nq,const mfem::Array<int>& attributes,int outputs,mfem::Vector& y)const override{response_->evaluate(x,dx,np,nq,attributes,outputs,y);y*=scale_;}
private:std::shared_ptr<const LocalResponse> response_;double scale_;int outputs_;
};

// Value-only authoring is explicit; no fake zero direction is supplied.
template<class Functor>
class ValueOnlyResponseModel final:public LocalResponse {
public:
    ValueOnlyResponseModel(Functor f,const std::vector<double>& p):functor_(f),parameters_(p.size()) {
        static_assert(std::is_trivially_copyable<Functor>::value,"Device responses require value parameters");
        std::copy(p.begin(),p.end(),parameters_.HostWrite());parameters_.UseDevice(true);
    }
    void evaluatePoint(const double* x,int e,int a,double* y)const override{functor_.value(PointInput{x,1,0},PointParameters{parameters_.HostRead(),e,a},PointOutput{y,1,0});}
    void evaluate(const mfem::Vector& x,const mfem::Vector* dx,int np,int nq,const mfem::Array<int>& attrs,int outputs,mfem::Vector& y)const override {
        if(dx)throw std::runtime_error("Value-only response does not provide an analytic material derivative");
        y.SetSize(np*outputs);y.UseDevice(true);y=0.0;const auto* input=x.Read();const auto* p=parameters_.Read();const auto* a=attrs.Read();auto* out=y.ReadWrite();const auto f=functor_;
        mfem::forall(np,[=] MFEM_HOST_DEVICE(int q){const int e=q/nq;f.value(PointInput{input,np,q},PointParameters{p,e,a[e]},PointOutput{out,np,q});});
    }
private:Functor functor_;mfem::Vector parameters_;
};
template<class Functor>
std::shared_ptr<const LocalResponse> valueOnlyResponse(Functor f,const std::vector<double>& p={}) {
    return std::make_shared<ValueOnlyResponseModel<Functor>>(f,p);
}

// One point loop evaluates the material and its analytic chain rule directly
// into the weak flux. No material-input, property-output or delta scratch vectors.
template<class Functor>
class ScalarProductResponseModel final : public LocalResponse {
public:
    ScalarProductResponseModel(Functor functor, const std::vector<double>& parameters,
                               ScalarProductBinding binding)
        : functor_(functor), parameters_(parameters.size()), binding_(binding) {
        std::copy(parameters.begin(), parameters.end(), parameters_.HostWrite());
        parameters_.UseDevice(true);
    }
    bool compiledScalarProduct() const override { return true; }
    MFEM_HOST_DEVICE static void point(Functor f, ScalarProductBinding b,
        PointInput x, const PointInput* dx, PointParameters p, PointOutput y) {
        double input[ScalarProductBinding::max_inputs];
        double delta[ScalarProductBinding::max_inputs];
        bool differentiate = false;
        for (int i = 0; i < b.inputs; ++i) {
            differentiate = differentiate || b.active[i];
            input[i] = b.slots[i] < 0 ? b.constants[i] : x[b.slots[i]];
            delta[i] = dx && b.active[i] ? (*dx)[b.slots[i]] : 0.0;
        }
        double k = 0.0, dk = 0.0;
        f.value(PointInput{input, 1, 0}, p, PointOutput{&k, 1, 0});
        if (!(k == k) || fabs(k) > 1e300 || (b.positive && k <= 0) ||
            k < b.minimum || k > b.maximum) k = NAN;
        if (dx && differentiate) f.direction(PointInput{input, 1, 0}, PointInput{delta, 1, 0},
                            p, PointOutput{&dk, 1, 0});
        for (int d = 0; d < b.outputs; ++d) {
            const int c = b.factors[d];
            y[d] = b.scale * (dx ? k * (*dx)[c] + dk * x[c] : k * x[c]);
        }
    }
    void evaluatePoint(const double* x, int e, int a, double* y) const override {
        point(functor_, binding_, PointInput{x, 1, 0}, nullptr,
              PointParameters{parameters_.HostRead(), e, a}, PointOutput{y, 1, 0});
    }
    void evaluate(const mfem::Vector& x, const mfem::Vector* dx, int np, int nq,
        const mfem::Array<int>& attributes, int outputs, mfem::Vector& y) const override {
        if (outputs != binding_.outputs) throw std::runtime_error("Scalar product output mismatch");
        y.SetSize(np * outputs);
        y.UseDevice(true);
        const auto* values = x.Read();
        const auto* directions = dx ? dx->Read() : nullptr;
        const auto* parameters = parameters_.Read();
        const auto* attrs = attributes.Read();
        auto* result = y.Write();
        const auto f = functor_;
        const auto b = binding_;
        mfem::forall(np, [=] MFEM_HOST_DEVICE(int q) {
            const PointInput direction{directions, np, q};
            point(f, b, PointInput{values, np, q}, directions ? &direction : nullptr,
                  PointParameters{parameters, q / nq, attrs[q / nq]}, PointOutput{result, np, q});
        });
    }
private:
    Functor functor_;
    mfem::Vector parameters_;
    ScalarProductBinding binding_;
};

// Functor supplies value(input, parameters, output) and
// direction(input, increment, parameters, output), both MFEM_HOST_DEVICE.
// Registration is host-side; the whole point loop is instantiated by the
// module's compiler, allowing external physics without editing a platform enum.
template<class Functor>
class LocalResponseModel final : public LocalResponse {
public:
    explicit LocalResponseModel(Functor functor, const std::vector<double>& parameters)
        : functor_(functor), parameters_(static_cast<int>(parameters.size())) {
        static_assert(std::is_trivially_copyable<Functor>::value, "Device local responses must contain only value parameters");
        std::copy(parameters.begin(), parameters.end(), parameters_.HostWrite());
        parameters_.UseDevice(true);
    }
    std::shared_ptr<const LocalResponse> compileScalarProduct(
        const ScalarProductBinding& binding) const override {
        std::vector<double> parameters(parameters_.Size());
        if (!parameters.empty())
            std::copy_n(parameters_.HostRead(), parameters_.Size(), parameters.begin());
        return std::make_shared<ScalarProductResponseModel<Functor>>(functor_, parameters, binding);
    }
    void evaluatePoint(const double* input, int element, int attribute, double* output) const override {
        functor_.value(PointInput{input,1,0},PointParameters{parameters_.HostRead(),element,attribute},PointOutput{output,1,0});
    }
    void evaluate(const mfem::Vector& input, const mfem::Vector* direction,
                  int points, int points_per_element, const mfem::Array<int>& attributes,
                  int outputs, mfem::Vector& result) const override {
        result.SetSize(points * outputs); result.UseDevice(true); result = 0.0;
        const double* x = input.Read();
        const double* dx = direction ? direction->Read() : nullptr;
        const double* parameters = parameters_.Read();
        const int* attr = attributes.Read();
        double* y = result.ReadWrite();
        const auto functor = functor_;
        mfem::forall(points, [=] MFEM_HOST_DEVICE(int q) {
            const int element = q / points_per_element;
            PointParameters p{parameters, element, attr[element]};
            PointInput values{x, points, q}; PointOutput output{y, points, q};
            if (dx) functor.direction(values, PointInput{dx, points, q}, p, output);
            else functor.value(values, p, output);
        });
    }
private:
    Functor functor_;
    mfem::Vector parameters_;
};
template<class Functor>
std::shared_ptr<const LocalResponse> localResponse(Functor functor,
                                                  const std::vector<double>& parameters = {}) {
    return std::make_shared<LocalResponseModel<Functor>>(functor, parameters);
}

}
