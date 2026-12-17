#include "nexus/coefficient/native_scalar_traits.hpp"
#include "nexus/equation/equation_composition.hpp"
#include "nexus/coefficient/coefficient_registry.hpp"
#include "nexus/coefficient/expression_scalar_coefficient.hpp"
#include "nexus/coefficient/host_projection.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/diagnostics/domain_integral.hpp"
#include "nexus/diagnostics/observation_components.hpp"
#include "nexus/diagnostics/observation_set.hpp"
#include "nexus/diagnostics/scalar_l2_observation.hpp"
#include "nexus/diagnostics/l2_error.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/registry/component_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include <cmath>
#include <iomanip>
#include <limits>
#include <set>
#include <sstream>

namespace Nexus {
std::string parameterIdentity(const ComponentParameters &parameters) {
    std::ostringstream out;
    out << std::hexfloat << parameters.size() << '{';
    auto string = [&](const std::string &value) { out << value.size() << ':' << value; };
    for (const auto &entry : parameters) {
        string(entry.first);
        out << '/' << entry.second.index() << ':';
        std::visit(
            [&](const auto &value) {
                using T = std::decay_t<decltype(value)>;
                if constexpr (std::is_same_v<T, std::string>)
                    string(value);
                else if constexpr (std::is_same_v<T, std::vector<double>>) {
                    out << value.size() << '[';
                    for (double v : value)
                        out << v << ';';
                    out << ']';
                } else
                    out << value;
            },
            entry.second);
        out << '|';
    }
    out << '}';
    return out.str();
}
std::string bindingIdentity(const std::map<std::string, MaterialStateConfig> &bindings) {
    ComponentParameters data;
    for (const auto &x : bindings) {
        const auto &b = x.second;
        const auto prefix = std::to_string(x.first.size()) + ":" + x.first + "/";
        data[prefix + "field"] = b.field;
        data[prefix + "source"] = b.source;
        data[prefix + "coupling"] = b.coupling;
        data[prefix + "unit"] = b.unit;
        data[prefix + "level"] = b.time_level;
        data[prefix + "refresh"] = b.refresh;
        data[prefix + "component"] = double(b.component);
        data[prefix + "uniform"] = bool(b.value);
        if (b.value)
            data[prefix + "value"] = *b.value;
    }
    return parameterIdentity(data);
}
double contributionReal(const KernelConfig &k, const std::string &name) {
    return std::get<double>(k.parameters.at(name));
}
std::string contributionString(const KernelConfig &k, const std::string &name) {
    return std::get<std::string>(k.parameters.at(name));
}
FieldRead contributionRead(const KernelConfig &k, const std::string &port,
                           EvaluationChannel channel, int component) {
    const auto &b = k.bindings.at(port);
    if (b.field.empty() || b.value || !b.coupling.empty())
        throw std::runtime_error("Contribution port requires an actual field: " + k.name + "." +
                                 port);
    validateDirectBinding(b);
    FieldRead r;
    r.field = b.field;
    r.channel = channel;
    r.component = component + b.component;
    r.level = dependencyStateLevel(b.time_level);
    r.input = k.name + "." + port;
    r.unit = b.unit;
    r.refresh = b.refresh;
    return r;
}
bool hasTimeStorage(const EquationDefinition &d) {
    for(const auto& c:d.local_contributions)if(c.time_derivative)return true;
    for (const auto &c : d.contributions)
        if (c.time_derivative)
            return true;
    return false;
}
namespace {
std::string target(const KernelConfig &k, const ContributionContext &c) {
    if (!k.test_field.empty())
        return k.test_field;
    if (c.system.equation.fields.size() == 1)
        return c.system.equation.fields.front();
    throw std::runtime_error("A multi-field contribution requires test_field: " + k.name);
}
std::shared_ptr<mfem::Coefficient> coefficient(const KernelConfig &k, const ContributionContext &c,
                                               const std::string &field) {
    const bool host =
        k.parameters.count("host_projection") && std::get<bool>(k.parameters.at("host_projection"));
    if (host && (!k.parameters.count("expression") ||
                 std::get<std::string>(k.parameters.at("expression")).empty() ||
                 !k.coefficient_name.empty() ||
                 (k.parameters.count("regional_time") &&
                  !std::get<std::string>(k.parameters.at("regional_time")).empty())))
        throw std::runtime_error("host_projection requires an inline expression: " + k.name);
    auto regional = k.parameters.find("regional_time");
    if (regional != k.parameters.end() && !std::get<std::string>(regional->second).empty()) {
        if (!k.coefficient_name.empty())
            throw std::runtime_error(
                "Regional time expression and named coefficient both supplied");
        auto object = c.sharedOwner<RegionalTimeCoefficient>(
            "regional_time|" + std::get<std::string>(regional->second), [&] {
                return std::make_shared<RegionalTimeCoefficient>(
                    std::get<std::string>(regional->second));
            });
        return std::shared_ptr<mfem::Coefficient>(&object->coefficient(), [object](auto *) {});
    }
    auto expression = k.parameters.find("expression");
    if (expression != k.parameters.end() && !std::get<std::string>(expression->second).empty()) {
        if (!k.coefficient_name.empty())
            throw std::runtime_error("Coefficient and inline expression were both supplied: " +
                                     k.name);
        auto object = std::make_shared<ExpressionScalarCoefficient>(
            std::get<std::string>(expression->second),
            std::map<std::string, double>{
                {"dimension", double(c.fields.get(field).space().GetMesh()->SpaceDimension())}},
            c.fields.get(field).space().GetMesh()->SpaceDimension());
        std::shared_ptr<mfem::Coefficient> value(&object->coefficient(), [object](auto *) {});
        if (host)
            return std::make_shared<HostProjectedScalarCoefficient>(std::move(value));
        return value;
    }
    if (!k.coefficient_name.empty()) {
        auto &f = c.fields.get(field);
        auto &a = c.coefficients.scalar(k.coefficient_name, f.space(), f, c.coupling, c.system.name,
                                        c.components);
        requireCoefficientExecution(a.executionKind(), c.runtime.usesDevice(),
                                    c.system.assembly != "full", "Contribution " + k.name);
        return std::shared_ptr<mfem::Coefficient>(&a.coefficient(), [](auto *) {});
    }
    return std::make_shared<mfem::ConstantCoefficient>(
        k.coefficient.type.empty() ? 1.0 : k.coefficient.value);
}
class VectorExpression final : public mfem::VectorCoefficient {
  public:
    using mfem::VectorCoefficient::Eval;
    VectorExpression(int dimension, const KernelConfig &k) : mfem::VectorCoefficient(dimension) {
        const auto values = std::get<std::vector<double>>(k.parameters.at("value"));
        if (!values.empty() && static_cast<int>(values.size()) != dimension)
            throw std::runtime_error(
                "Vector coefficient component count differs from space dimension");
        const std::string axes[] = {"expression_x", "expression_y", "expression_z"};
        for (int d = 0; d < dimension; ++d) {
            std::string expression = contributionString(k, axes[d]);
            if (!values.empty()) {
                std::ostringstream text;
                text << std::setprecision(17) << values[d];
                expression = text.str();
            }
            components_.push_back(std::make_shared<ExpressionScalarCoefficient>(
                expression, std::map<std::string, double>{{"dimension", double(dimension)}},
                dimension));
        }
    }
    void evaluateAt(const mfem::Vector &x, mfem::Vector &value) {
        value.SetSize(GetVDim());
        value.UseDevice(false);
        auto *output = value.HostWrite();
        for (int d = 0; d < GetVDim(); ++d)
            output[d] = components_[d]->evaluate(x, GetTime());
    }
    void Eval(mfem::Vector &value, mfem::ElementTransformation &trans,
              const mfem::IntegrationPoint &ip) override {
        mfem::Vector x;
        trans.Transform(ip, x);
        evaluateAt(x, value);
    }
    void Project(mfem::QuadratureFunction &values) override { projectHostVector(*this, values); }
    void SetTime(double time) override {
        mfem::VectorCoefficient::SetTime(time);
        for (auto &c : components_)
            c->setTime(time);
    }

  private:
    std::vector<std::shared_ptr<ExpressionScalarCoefficient>> components_;
};
ContributionDescriptor vectorDescriptor() {
    ContributionDescriptor d;
    d.parameters.optional("expression_x", ComponentParameterKind::String, std::string("0"))
        .optional("expression_y", ComponentParameterKind::String, std::string("0"))
        .optional("expression_z", ComponentParameterKind::String, std::string("0"))
        .optional("value", ComponentParameterKind::Vector, std::vector<double>{});
    return d;
}
struct OwnerHooks {
    std::string name;
    std::shared_ptr<void> owner;
    std::function<void(double)> prepare;
    std::function<std::unique_ptr<StateSnapshot>()> checkpoint;
    std::function<std::map<std::string, double>(const FieldRegistry &)> diagnostics;
    std::function<void(double, const std::map<std::string, double> &)> observe;
    std::function<void(const std::filesystem::path &)> write;
};
EquationDefinition form(const SystemConfig &system, const EquationConfig &config,
                        ContributionContext context) {
    context.equation = &config;
    EquationDefinition out;
    out.fields = config.fields.empty() ? system.equation.fields : config.fields;
    out.zero_mean_fields = config.zero_mean_fields;
    out.local_algebra =
        config.local_algebra && !context.fields.get(out.fields.front()).isParallel() &&
        context.fields.get(out.fields.front()).space().GetConformingProlongation() != nullptr;
    for (const auto &p : config.saddle_blocks)
        out.saddle_blocks.push_back({p.first, p.second});
    if (out.fields.size() > 1) {
        const auto &first = context.fields.get(out.fields.front());
        out.repeated_diagonal = true;
        for (const auto &name : out.fields) {
            const auto &f = context.fields.get(name);
            out.repeated_diagonal = out.repeated_diagonal &&
                                    f.descriptor().family == first.descriptor().family &&
                                    f.descriptor().order == first.descriptor().order &&
                                    f.space().GetMesh() == first.space().GetMesh();
        }
    }
    auto hooks = std::make_shared<std::vector<OwnerHooks>>();
    auto composite = std::make_shared<CompositeEquationLifecycle>(context.runtime);
    auto observations = std::make_shared<ObservationSet>(context.fields, context.runtime);
    std::set<std::string> names;
    std::set<const void *> owners, lifecycles;
    std::shared_ptr<EquationLifecycle> sole_equation_lifecycle;
    auto add = [&](KernelConfig k) {
        if (k.name.empty())
            throw std::runtime_error("Declarative contribution requires a name: " + k.type);
        if (!names.insert(k.name).second)
            throw std::runtime_error("Duplicate contribution instance: " + k.name);
        auto p = context.components.declareContribution(k, context);
        if((k.integration_order>=0||k.integration_rule!="gauss")&&p.local_contributions.empty()&&p.accepted_metrics.empty())
            throw std::runtime_error("Explicit quadrature requires a local response: "+k.name);
        if(k.time_derivative&&p.local_contributions.empty()&&p.contributions.empty())
            throw std::runtime_error("time_derivative requires an equation storage contribution: "+k.name);
        if ((k.integration_order >= 0 || k.integration_rule != "gauss") &&
            (!p.contributions.empty() || !p.structured_contributions.empty()))
            throw std::runtime_error(
                "Explicit integration_order is supported only for local responses: " + k.name);
        if (k.transpose && (!p.local_contributions.empty() || !p.structured_contributions.empty()))
            throw std::runtime_error("Transpose is supported only by native bilinear templates: " +
                                     k.name);
        if (k.representation == "structured" && p.structured_contributions.empty())
            throw std::runtime_error("This item has no structured representation: " + k.name);
        if (k.representation == "native" && !p.local_contributions.empty())
            throw std::runtime_error("This local response has no native representation: " + k.name);
        if (k.mixing_precision == "fp32" && p.structured_contributions.empty())
            throw std::runtime_error("Reduced mixing precision requires a structured mass item: " +
                                     k.name);
        if (!k.attributes.empty() && !p.structured_contributions.empty())
            throw std::runtime_error("Structured item regions must be declared "
                                     "through its material data: " +
                                     k.name);
        if (!p.local_contributions.empty() && (!k.preconditioning || !k.diagnostic_group.empty()))
            throw std::runtime_error("Local responses do not support native "
                                     "preconditioning/diagnostic-group overrides: " +
                                     k.name);
        if(!k.output_field.empty() && p.accepted_metrics.empty())
            throw std::runtime_error("output_field requires a response functional: "+k.name);
        if (k.time_derivative)
            for (const auto &term : p.contributions)
                if (term.trial_field.empty())
                    throw std::runtime_error(
                        "Time derivative requires a bilinear unknown-field template: " + k.name);
        auto qualify = [&](std::string &n) { n = k.name + (n.empty() ? "" : "." + n); };
        for (auto &c : p.contributions) {
            qualify(c.name);
            if (c.diagnostic_group.empty())
                c.diagnostic_group = k.diagnostic_group.empty() ? k.name : k.diagnostic_group;
            c.scale *= k.scale;
            if (c.attributes.empty())
                c.attributes = k.attributes;
            c.time_derivative = c.time_derivative || k.time_derivative;
            c.preconditioning = c.preconditioning && k.preconditioning;
            out.contributions.push_back(std::move(c));
        }
        for (auto &c : p.local_contributions) {
            qualify(c.name);
            c.time_derivative = c.time_derivative || k.time_derivative;
            if (k.scale != 1)
                c.response = std::make_shared<ScaledLocalResponse>(
                    c.response, k.scale, static_cast<int>(c.tests.size()));
            if (c.attributes.empty())
                c.attributes = k.attributes;
            if (k.integration_order >= 0)
                c.integration_order = k.integration_order;
            c.integration_rule = k.integration_rule;
            out.local_contributions.push_back(std::move(c));
        }
        for (auto &c : p.structured_contributions) {
            qualify(c.name);
            c.scale *= k.scale;
            c.fp32 = k.mixing_precision == "fp32";
            if (k.time_derivative)
                throw std::runtime_error("Structured storage is not supported: " + k.name);
            if (k.representation != "native") {
                out.structured_contributions.push_back(std::move(c));
                continue;
            }
            if (c.fp32)
                throw std::runtime_error(
                    "Pairwise native representation does not implement fp32 mixing");
            const int count = c.fields.size(),
                      attributes =
                          context.fields.get(c.fields.front()).space().GetMesh()->attributes.Max();
            if (count == 0 || c.regions <= 0 ||
                (!c.attribute_region.empty() &&
                 static_cast<int>(c.attribute_region.size()) != attributes))
                throw std::runtime_error("Invalid structured contribution layout: " + k.name);
            const bool rank_one = !c.left.empty() || !c.right.empty();
            if (rank_one ? (c.left.size() != static_cast<std::size_t>(c.regions * count) ||
                            c.right.size() != c.left.size())
                         : c.coupling.size() != static_cast<std::size_t>(c.regions * count * count))
                throw std::runtime_error("Invalid structured coefficient dimensions: " + k.name);
            for (int row = 0; row < count; ++row)
                for (int column = 0; column < count; ++column) {
                    Contribution n;
                    n.name = c.name + "_" + std::to_string(row) + "_" + std::to_string(column);
                    n.kind = NumericalTerm::Mass;
                    n.test_field = c.fields[row];
                    n.trial_field = c.fields[column];
                    n.scale = c.scale;
                    n.preconditioning = k.preconditioning;
                    n.attribute_values.resize(attributes);
                    bool nonzero = false;
                    for (int a = 0; a < attributes; ++a) {
                        const int region = c.attribute_region.empty() ? 0 : c.attribute_region[a];
                        if (region < 0 || region >= c.regions)
                            throw std::runtime_error("Invalid material region: " + k.name);
                        const double v =
                            rank_one
                                ? c.left[region * count + row] * c.right[region * count + column]
                                : c.coupling[(region * count + row) * count + column];
                        n.attribute_values[a] = v;
                        nonzero = nonzero || v != 0;
                    }
                    if (nonzero)
                        out.contributions.push_back(std::move(n));
                }
        }
        for (const auto &v : p.data_identities)
            out.data_identities.emplace(k.name + "." + v.first, v.second);
        for (const auto &v : p.formula_revisions) {
            const auto inserted = out.formula_revisions.emplace(v);
            if (!inserted.second && inserted.first->second != v.second)
                throw std::runtime_error("Conflicting component formula revisions: " + v.first);
        }
        out.essential.insert(out.essential.end(), p.essential.begin(), p.essential.end());
        for (auto &q : p.quantities) {
            qualify(q.quantity.name);
            out.quantities.push_back(std::move(q));
        }
        out.dependency_descriptors.insert(out.dependency_descriptors.end(), p.dependencies.begin(),
                                          p.dependencies.end());
        for (auto &x : p.integral_observables) {
            auto n = x.first;
            qualify(n);
            int i = 0;
            for (auto &t : x.second) {
                if (t.name.empty())
                    t.name = "integrand_" + std::to_string(i);
                qualify(t.name);
                t.scale *= k.scale;
                if (t.attributes.empty())
                    t.attributes = k.attributes;
                ++i;
            }
            out.integral_observables.emplace(n, std::move(x.second));
        }
        for (auto &x : p.accepted_metrics) {
            auto n = x.first;
            qualify(n);
            qualify(x.second.name);
            if (k.scale != 1)
                x.second.response = std::make_shared<ScaledLocalResponse>(
                    x.second.response, k.scale, static_cast<int>(x.second.tests.size()));
            if (x.second.attributes.empty())
                x.second.attributes = k.attributes;
            if (k.integration_order >= 0)
                x.second.integration_order = k.integration_order;
            x.second.integration_rule = k.integration_rule;
            out.accepted_metrics.emplace(n, std::move(x.second));
        }
        out.stabilizations.insert(out.stabilizations.end(),p.stabilizations.begin(),p.stabilizations.end());
        for(auto& x:p.residual_balances) {
            auto n=x.first;qualify(n);out.residual_balances.emplace(n,std::move(x.second));
        }
        for (auto &x : p.constant_metrics) {
            auto n = x.first;
            qualify(n);
            out.constant_metrics.emplace(n, x.second);
        }
        for (auto &o : p.observations) {
            qualify(o.name);
            if (o.result_prefix)
                qualify(*o.result_prefix);
            observations->add(std::move(o));
        }
        out.defer_compilation = out.defer_compilation || p.defer_compilation;
        if (p.lifecycle && lifecycles.insert(p.lifecycle.get()).second) {
            composite->add(k.name, p.lifecycle, out.fields, p.lifecycle_equation_view);
            if (p.lifecycle_equation_view)
                sole_equation_lifecycle = p.lifecycle;
        }
        if (!p.owner || owners.insert(p.owner.get()).second)
            hooks->push_back(
                {k.name, p.owner, std::move(p.prepare), std::move(p.checkpoint), {}, {}, {}});
        else
            for (auto &h : *hooks)
                if (h.owner.get() == p.owner.get()) {
                    if (!h.prepare)
                        h.prepare = std::move(p.prepare);
                    if (!h.checkpoint)
                        h.checkpoint = std::move(p.checkpoint);
                    break;
                }
        if (p.diagnostics || p.observe || p.write)
            hooks->push_back({k.name,
                              {},
                              {},
                              {},
                              std::move(p.diagnostics),
                              std::move(p.observe),
                              std::move(p.write)});
    };
    for (const auto &k : config.kernels)
        add(k);
    for (const auto &b : config.boundary_conditions) {
        KernelConfig k;
        k.type = "boundary." + b.type;
        k.name = b.name.empty() ? "boundary_" + std::to_string(names.size()) : b.name;
        k.test_field = b.field;
        k.attributes = b.attributes;
        k.fields = b.fields;
        k.coefficient_name = b.coefficient;
        k.coefficient.type = "constant";
        k.coefficient.value = b.type == "convective" || b.type == "robin" ? b.h : b.value;
        k.parameters = b.parameters;
        k.bindings = b.bindings;
        k.material_map = b.material_map;
        k.material_state = b.material_state;
        k.integration_order = b.integration_order;
        k.integration_rule = b.integration_rule;
        if (context.components.contributionDescriptor(k.type).parameters.definitions().count(
                "exterior_value"))
            k.parameters["exterior_value"] = b.exterior_value;
        add(std::move(k));
    }
    for (const auto &k : config.observables)
        add(k);
    for (const auto &essential : out.essential)
        if (essential.normal)
            for (const auto &term : out.contributions)
                if (term.kind == NumericalTerm::NormalBoundarySource &&
                    term.test_field == essential.field) {
                    const int maximum =
                        context.fields.get(essential.field).space().GetMesh()->bdr_attributes.Max();
                    for (int a = 1; a <= maximum; ++a)
                        if ((essential.attributes.empty() ||
                             std::find(essential.attributes.begin(), essential.attributes.end(),
                                       a) != essential.attributes.end()) &&
                            (term.attributes.empty() ||
                             std::find(term.attributes.begin(), term.attributes.end(), a) !=
                                 term.attributes.end()))
                            throw std::runtime_error("Essential normal flux and natural "
                                                     "pressure attributes overlap");
                }
    if (!observations->empty()) {
        // A direct contribution composer need not register an equation factory.
        // Time storage is sufficient evidence; app factories may also declare it.
        observations->validateEvents(hasTimeStorage(out) ||
                                     (context.components.hasEquation(system.type) &&
                                      context.components.equationTransient(system.type)));
        if (lifecycles.size() == 1 && sole_equation_lifecycle) {
            composite = std::make_shared<CompositeEquationLifecycle>(context.runtime);
            composite->add("", sole_equation_lifecycle, out.fields, true);
        }
        composite->add("observations", observations, out.fields, true);
        lifecycles.insert(observations.get());
        sole_equation_lifecycle.reset();
    }
    if (!lifecycles.empty())
        out.lifecycle =
            lifecycles.size() == 1 && sole_equation_lifecycle ? sole_equation_lifecycle : composite;
    auto *coefficients = &context.coefficients;
    const auto name = system.name;
    auto *runtime = &context.runtime;
    auto each = [hooks, runtime](const std::function<void(const OwnerHooks &)> &f) {
        for (const auto &h : *hooks) {
            bool ok = true;
            std::string message;
            try {
                f(h);
            } catch (const std::exception &e) {
                ok = false;
                message = e.what();
            }
            if (!runtime->allTrue(ok))
                throw std::runtime_error("Contribution owner callback failed: " + h.name + " " +
                                         message);
        }
    };
    out.prepare_coefficients = [each, coefficients, name, observations](double t) {
        observations->setTime(t);
        coefficients->setTime(name, t);
        each([&](const auto &h) {
            if (h.prepare)
                h.prepare(t);
        });
    };
    out.checkpoint_state = [hooks] {
        auto tx = std::make_unique<StateTransaction>();
        for (const auto &h : *hooks)
            if (h.checkpoint)
                tx->add(h.name, h.checkpoint());
        return tx;
    };
    out.diagnostics = [each, observations](const FieldRegistry &fields) {
        auto result = observations->results();
        each([&](const auto &h) {
            if (h.diagnostics)
                for (const auto &x : h.diagnostics(fields)) {
                    const auto key = h.name + (x.first.empty() ? "" : "." + x.first);
                    if (!result.emplace(key, x.second).second)
                        throw std::runtime_error("Duplicate contribution diagnostic: " + key);
                }
        });
        return result;
    };
    out.observe_accepted = [observations](double t, const FieldRegistry &) {
        observations->accepted(t);
    };
    out.observe_values = [each, observations](double t, const auto &values) {
        auto all = values;
        for (const auto &v : observations->results(false))
            if (!all.emplace(v).second)
                throw std::runtime_error("Duplicate accepted observation: " + v.first);
        each([&](const auto &h) {
            if (h.observe)
                h.observe(t, all);
        });
    };
    out.write_diagnostics = [hooks](const auto &path) {
        for (const auto &h : *hooks)
            if (h.write)
                h.write(path / memberIdentity(h.name));
    };
    context.components.recordLoweredComposition(system.name, context.role, out);
    return out;
}
} // namespace
std::shared_ptr<mfem::Coefficient> contributionCoefficient(const KernelConfig &k,
                                                           const ContributionContext &c,
                                                           const std::string &field) {
    return coefficient(k, c, field);
}
EquationDefinition composeEquation(const SystemConfig &system, FieldRegistry &fields,
                                   RuntimeContext &runtime, ComponentRegistry &components,
                                   CouplingGraph &coupling, CoefficientRegistry &coefficients) {
    ContributionContext context{system, fields, runtime, components, coupling, coefficients};
    auto d = form(system, system.equation, context);
    d.reuse_preconditioner = !systemBool(system, "rebuild_preconditioner_each_step", false);
    if (system.composition) {
        const auto &spec = *system.composition;
        if (spec.eigenproblem) {
            auto eigen = std::make_shared<EigenProblemDefinition>();
            context.role = "left";
            eigen->left = form(system, spec.left, context);
            context.role = "right";
            eigen->right = form(system, spec.right, context);
            context.role = "normalization";
            auto normalization = form(system, spec.normalization, context);
            eigen->normalization = normalization.contributions;
            if (!normalization.local_contributions.empty() ||
                !normalization.structured_contributions.empty() ||
                !normalization.essential.empty() ||
                std::any_of(normalization.contributions.begin(), normalization.contributions.end(),
                            [](const auto &term) {
                                return !term.trial_field.empty() || term.time_derivative;
                            }))
                throw std::runtime_error(
                    "Normalization requires supported linear integral contributions");
            auto norm = std::make_shared<EquationDefinition>(std::move(normalization));
            eigen->normalization_owner = norm;
            auto prepare = eigen->left.prepare_coefficients;
            eigen->left.prepare_coefficients = [prepare, norm](double t) {
                if (prepare)
                    prepare(t);
                if (norm->prepare_coefficients)
                    norm->prepare_coefficients(t);
            };
            auto checkpoint = eigen->left.checkpoint_state;
            eigen->left.checkpoint_state = [checkpoint, norm] {
                auto tx = std::make_unique<StateTransaction>();
                if (checkpoint)
                    tx->add("left", checkpoint());
                if (norm->checkpoint_state)
                    tx->add("normalization", norm->checkpoint_state());
                return tx;
            };
            eigen->normalization_value = spec.normalization_value;
            if (!spec.audit_combination.empty())
                eigen->audit_combination = {spec.audit_combination[0], spec.audit_combination[1]};
            for (const auto &x : spec.eigen_options)
                eigen->configured_options.push_back(x.first);
            ComponentParameterSchema eigen_schema;
            eigen_schema
                .optional("max_iterations", ComponentParameterKind::Scalar,
                          double(eigen->options.max_iterations))
                .optional("eigenvalue_tolerance", ComponentParameterKind::Scalar,
                          eigen->options.eigenvalue_tolerance)
                .optional("residual_tolerance", ComponentParameterKind::Scalar,
                          eigen->options.residual_tolerance)
                .optional("initial_eigenvalue", ComponentParameterKind::Scalar,
                          eigen->options.initial_eigenvalue)
                .optional("print_level", ComponentParameterKind::Scalar,
                          double(eigen->options.print_level));
            if (!std::isfinite(spec.normalization_value) || spec.normalization_value <= 0)
                throw std::runtime_error("Eigen normalization value must be finite and positive");
            for (const auto &item : eigen_schema.resolve(spec.eigen_options)) {
                const double v = std::get<double>(item.second);
                if ((item.first == "max_iterations" &&
                     (v < 1 || v != std::floor(v) || v > std::numeric_limits<int>::max())) ||
                    (item.first == "print_level" &&
                     (v < std::numeric_limits<int>::min() || v != std::floor(v) ||
                      v > std::numeric_limits<int>::max())) ||
                    (item.first != "max_iterations" && item.first != "print_level" && v <= 0))
                    throw std::runtime_error("Invalid eigenproblem option: " + item.first);
                if (item.first == "max_iterations")
                    eigen->options.max_iterations = static_cast<int>(v);
                else if (item.first == "eigenvalue_tolerance")
                    eigen->options.eigenvalue_tolerance = v;
                else if (item.first == "residual_tolerance")
                    eigen->options.residual_tolerance = v;
                else if (item.first == "initial_eigenvalue")
                    eigen->options.initial_eigenvalue = v;
                else if (item.first == "print_level")
                    eigen->options.print_level = static_cast<int>(v);
                else
                    throw std::runtime_error("Unknown eigenproblem option: " + item.first);
            }
            if (spec.initial_state) {
                auto init = std::make_shared<InitialStateDefinition>();
                init->eigenproblem = eigen;
                init->scale_by_eigenvalue = spec.scale_by_eigenvalue;
                if (!spec.equilibrium.fields.empty()) {
                    context.role = "initialization_equilibrium";
                    init->equilibrium = std::make_shared<EquationDefinition>(
                        form(system, spec.equilibrium, context));
                    init->equilibrium_scale_by_eigenvalue = spec.equilibrium_scale_by_eigenvalue;
                }
                d.initial_state = init;
            } else
                d.eigenproblem = eigen;
        } else if (spec.initial_state)
            throw std::runtime_error("Initial eigenstate requires an eigenproblem declaration");
    }
    if (system.composition && system.composition->eigenproblem &&
        !system.composition->initial_state)
        d.preferred_workflow = "eigenvalue";
    return d;
}
void registerPlatformContributions(ComponentRegistry &registry) {
    ContributionDescriptor streamline;
    streamline.description="Residual streamline stabilization of scalar local value/flux equations";
    streamline.parameters.required("direction",ComponentParameterKind::Vector).optional("strength",ComponentParameterKind::Scalar,0.5);
    registry.registerContribution("streamline_residual",[](const KernelConfig& k,const ContributionContext& c) {
        if(k.scale!=1.||k.time_derivative||!k.attributes.empty()||!k.bindings.empty()||k.integration_rule!="gauss"||k.integration_order!=-1)
            throw std::runtime_error("streamline_residual applies to the complete row and does not accept scaling, bindings, time_derivative, regions or quadrature overrides");
        EquationPiece p;
        p.stabilizations.push_back({target(k,c),std::get<std::vector<double>>(k.parameters.at("direction")),contributionReal(k,"strength")});
        return p;
    },streamline);
    registerPlatformObservations(registry);
    registerScheduledObservations(registry);
    registry.registerContribution(
        "field_layout", [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto field = target(k, c);
            p.diagnostics = [field](const FieldRegistry &fields) {
                auto &f = fields.get(field);
                return std::map<std::string, double>{{"dofs", double(f.space().GetVSize())},
                                                     {"parallel", f.isParallel() ? 1. : 0.}};
            };
            return p;
        });
    ContributionDescriptor mean;
    declareObservationParameters(mean);
    registry.registerContribution(
        "mean",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto field = target(k, c);
            p.diagnostics = [field](const FieldRegistry &fields) {
                auto &f = fields.get(field);
                const double volume = domainVolume(f.space());
                if (volume <= 0)
                    throw std::runtime_error("Field mean requires positive domain volume");
                return std::map<std::string, double>{{"", domainIntegral(f.solution()) / volume}};
            };
            return scheduleObservation(std::move(p), k);
        },
        mean);
    registry.registerEquation("composed", composeEquation);
    registry.registerEquation("transient_composed", composeEquation, true);
    const std::vector<std::pair<std::string, NumericalTerm>> native = {
        {"diffusion", NumericalTerm::Diffusion},
        {"mass", NumericalTerm::Mass},
        {"source", NumericalTerm::Source},
        {"vector_mass", NumericalTerm::VectorMass},
        {"divergence", NumericalTerm::Divergence},
        {"normal_boundary_source", NumericalTerm::NormalBoundarySource},
        {"boundary_mass", NumericalTerm::BoundaryMass},
        {"boundary_source", NumericalTerm::BoundarySource}};
    for (const auto &item : native) {
        ContributionDescriptor descriptor;
        descriptor.description = "Standard weak-form contribution";
        descriptor.parameters
            .optional("values", ComponentParameterKind::Vector, std::vector<double>{})
            .optional("expression", ComponentParameterKind::String, std::string{})
            .optional("regional_time", ComponentParameterKind::String, std::string{})
            .optional("host_projection", ComponentParameterKind::Boolean, false)
            .describe("host_projection", "Construct inline-expression quadrature values with host "
                                         "arithmetic; operator backend is unchanged");
        registry.registerContribution(
            item.first,
            [kind = item.second](const KernelConfig &k, const ContributionContext &c) {
                EquationPiece p;
                Contribution t;
                t.kind = kind;
                t.test_field = target(k, c);
                if (kind != NumericalTerm::Source && kind != NumericalTerm::BoundarySource &&
                    kind != NumericalTerm::NormalBoundarySource)
                    t.trial_field = k.trial_field.empty() ? t.test_field : k.trial_field;
                    t.trial_state = dependencyStateLevel(k.trial_state);
                t.transpose = k.transpose;
                t.attribute_values = std::get<std::vector<double>>(k.parameters.at("values"));
                if (!t.attribute_values.empty() &&
                    std::get<bool>(k.parameters.at("host_projection")))
                    throw std::runtime_error("host_projection requires an inline expression: " +
                                             k.name);
                if (t.attribute_values.empty())
                    t.coefficient = coefficient(k, c, t.test_field);
                t.time_dependent = !contributionString(k, "expression").empty() ||
                                   !contributionString(k, "regional_time").empty();
                if (t.coefficient && dynamic_cast<RevisedCoefficient *>(t.coefficient.get())) {
                    t.time_dependent = true;
                    t.revision = [value = t.coefficient] {
                        return dynamic_cast<RevisedCoefficient *>(value.get())->revision();
                    };
                }
                t.refresh_on_snapshot = !k.coefficient_name.empty();
                if (t.time_dependent || t.refresh_on_snapshot) {
                    p.owner = t.coefficient;
                    p.prepare = [value = t.coefficient](double time) { value->SetTime(time); };
                    p.checkpoint = [value = t.coefficient] {
                        const double time = value->GetTime();
                        return stateSnapshot([value, time] { value->SetTime(time); });
                    };
                }
                p.contributions.push_back(std::move(t));
                return p;
            },
            descriptor);
    }
    registry.registerContribution(
        "vector_source",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            Contribution term;
            term.kind = NumericalTerm::VectorSource;
            term.test_field = target(k, c);
            auto value = std::make_shared<VectorExpression>(
                c.fields.get(term.test_field).space().GetMesh()->SpaceDimension(), k);
            term.vector_coefficient = value;
            p.owner = value;
            p.prepare = [value](double t) { value->SetTime(t); };
            p.checkpoint = [value] {
                const double t = value->GetTime();
                return stateSnapshot([value, t] { value->SetTime(t); });
            };
            p.contributions.push_back(term);
            return p;
        },
        vectorDescriptor());
    registry.registerContribution(
        "boundary.normal_flux",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            EssentialCondition b;
            b.field = target(k, c);
            b.normal = true;
            b.attributes = k.attributes;
            auto value = std::make_shared<VectorExpression>(
                c.fields.get(b.field).space().GetMesh()->SpaceDimension(), k);
            p.owner = value;
            p.prepare = [value](double t) { value->SetTime(t); };
            p.checkpoint = [value] {
                const double t = value->GetTime();
                return stateSnapshot([value, t] { value->SetTime(t); });
            };
            b.vector_value = [value](const mfem::Vector &x, mfem::Vector &y) {
                value->evaluateAt(x, y);
            };
            p.essential.push_back(std::move(b));
            return p;
        },
        vectorDescriptor());
    auto vector_error = vectorDescriptor();
    declareObservationParameters(vector_error);
    vector_error.parameters.optional("relative", ComponentParameterKind::Boolean, false)
        .optional("integration_order", ComponentParameterKind::Scalar, -1.0);
    registry.registerContribution(
        "vector_l2_error",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto field = target(k, c);
            auto exact = std::make_shared<VectorExpression>(
                c.fields.get(field).space().GetMesh()->SpaceDimension(), k);
            p.owner = exact;
            p.prepare = [exact](double t) { exact->SetTime(t); };
            p.checkpoint = [exact] {
                const double t = exact->GetTime();
                return stateSnapshot([exact, t] { exact->SetTime(t); });
            };
            const bool relative = std::get<bool>(k.parameters.at("relative"));
            const int order = l2IntegrationOrder(contributionReal(k, "integration_order"),
                                                  c.fields.get(field).descriptor().order);
            p.diagnostics = [field, exact, relative, order](const FieldRegistry &fields) {
                const auto &f = fields.get(field);
                const double value = vectorL2Error(f.solution(), *exact, order, relative);
                return std::map<std::string, double>{{"", value}};
            };
            return scheduleObservation(std::move(p), k);
        },
        vector_error);
    ContributionDescriptor divergence_error;
    declareObservationParameters(divergence_error);
    divergence_error.parameters.optional("expression", ComponentParameterKind::String,
                                         std::string("0"));
    registry.registerContribution(
        "div_l2_error",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto field = target(k, c);
            auto exact = std::make_shared<ExpressionScalarCoefficient>(
                contributionString(k, "expression"),
                std::map<std::string, double>{
                    {"dimension", double(c.fields.get(field).space().GetMesh()->SpaceDimension())}},
                c.fields.get(field).space().GetMesh()->SpaceDimension());
            p.owner = exact;
            p.prepare = [exact](double t) { exact->setTime(t); };
            p.checkpoint = [exact] {
                const double t = exact->coefficient().GetTime();
                return stateSnapshot([exact, t] { exact->setTime(t); });
            };
            p.diagnostics = [field, exact](const FieldRegistry &fields) {
                return std::map<std::string, double>{
                    {"", fields.get(field).solution().ComputeDivError(&exact->coefficient())}};
            };
            return scheduleObservation(std::move(p), k);
        },
        divergence_error);
    for (const auto &type : {"dirichlet", "neumann", "convective", "robin", "normal_source"}) {
        ContributionDescriptor descriptor;
        descriptor.parameters.optional("exterior_value", ComponentParameterKind::Scalar, 0.0)
            .optional("expression", ComponentParameterKind::String, std::string{})
            .optional("regional_time", ComponentParameterKind::String, std::string{})
            .optional("host_projection", ComponentParameterKind::Boolean, false)
            .describe("host_projection", "Construct inline-expression quadrature values with host "
                                         "arithmetic; operator backend is unchanged");
        descriptor.description = "Standard scalar boundary response";
        registry.registerContribution(
            std::string("boundary.") + type,
            [type = std::string(type)](const KernelConfig &k, const ContributionContext &c) {
                EquationPiece p;
                const auto field = target(k, c);
                auto value = coefficient(k, c, field);
                const bool time_dependent = !contributionString(k, "expression").empty() ||
                                            !contributionString(k, "regional_time").empty();
                if (time_dependent || !k.coefficient_name.empty()) {
                    p.owner = value;
                    p.prepare = [value](double t) { value->SetTime(t); };
                    p.checkpoint = [value] {
                        const double t = value->GetTime();
                        return stateSnapshot([value, t] { value->SetTime(t); });
                    };
                }
                if (type == "dirichlet") {
                    EssentialCondition b;
                    b.field = field;
                    b.attributes = k.attributes;
                    b.coefficient = value;
                    p.essential.push_back(std::move(b));
                } else {
                    Contribution t;
                    t.test_field = field;
                    t.coefficient = value;
                    t.kind = type == "normal_source" ? NumericalTerm::NormalBoundarySource
                             : type == "neumann"     ? NumericalTerm::BoundarySource
                                                     : NumericalTerm::BoundaryMass;
                    if (type != "neumann" && type != "normal_source")
                        t.trial_field = field;
                    t.diagnostic_group = type == "neumann" || type == "normal_source"
                                             ? "boundary_flux"
                                             : "boundary_loss";
                    p.contributions.push_back(t);
                    p.contributions.back().time_dependent = time_dependent;
                    p.contributions.back().refresh_on_snapshot = !k.coefficient_name.empty();
                    const double exterior = contributionReal(k, "exterior_value");
                    if (type != "neumann" && type != "normal_source" && exterior != 0) {
                        t.name = "exterior";
                        t.trial_field.clear();
                        t.kind = NumericalTerm::BoundarySource;
                        t.diagnostic_group = "boundary_flux";
                        t.scale = exterior;
                        t.time_dependent = time_dependent;
                        t.refresh_on_snapshot = !k.coefficient_name.empty();
                        p.contributions.push_back(t);
                    }
                }
                return p;
            },
            descriptor);
    }
    ContributionDescriptor integral;
    integral.parameters.optional("values", ComponentParameterKind::Vector, std::vector<double>{})
        .optional("expression", ComponentParameterKind::String, std::string{})
        .optional("regional_time", ComponentParameterKind::String, std::string{});
    registry.registerContribution(
        "integral",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            Contribution t;
            t.kind = NumericalTerm::Source;
            t.test_field = target(k, c);
            t.attribute_values = std::get<std::vector<double>>(k.parameters.at("values"));
            if (t.attribute_values.empty())
                t.coefficient = coefficient(k, c, t.test_field);
            if (t.coefficient &&
                (dynamic_cast<RevisedCoefficient *>(t.coefficient.get()) ||
                 !nativeStaticScalar(t.coefficient.get())))
                throw std::runtime_error(
                    "Integral observation currently requires constant or static "
                    "regional weights; "
                    "time/spatial coefficient refresh is unsupported");
            p.integral_observables[""] = {t};
            return p;
        },
        integral);
    ContributionDescriptor family_integral;
    family_integral.parameters.required("weights", ComponentParameterKind::Vector)
        .required("regions", ComponentParameterKind::Scalar);
    registry.registerContribution(
        "integral_family",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto &fields = k.fields.empty() ? c.system.equation.fields : k.fields;
            const auto weights = std::get<std::vector<double>>(k.parameters.at("weights"));
            const int regions = static_cast<int>(contributionReal(k, "regions"));
            if (regions <= 0 || weights.size() != fields.size() * regions)
                throw std::runtime_error("integral_family weight dimensions differ");
            for (std::size_t f = 0; f < fields.size(); ++f) {
                Contribution t;
                t.name = std::to_string(f);
                t.test_field = fields[f];
                t.kind = NumericalTerm::Source;
                t.attribute_values.assign(weights.begin() + f * regions,
                                          weights.begin() + (f + 1) * regions);
                p.integral_observables[""].push_back(t);
            }
            return p;
        },
        family_integral);
    ContributionDescriptor error;
    declareObservationParameters(error);
    error.parameters.optional("expression", ComponentParameterKind::String, std::string{})
        .optional("relative", ComponentParameterKind::Boolean, false)
        .optional("integration_order", ComponentParameterKind::Scalar, -1.0);
    error.description = "Scalar L2 error against an explicitly supplied reference";
    registry.registerContribution(
        "l2_error",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto field = target(k, c);
            auto &f = c.fields.get(field);
            if (contributionString(k, "expression").empty() && k.coefficient_name.empty())
                throw std::runtime_error("l2_error requires expression or a named coefficient");
            auto exact = coefficient(k, c, field);
            p.owner = exact;
            p.prepare = [exact](double t) { exact->SetTime(t); };
            p.checkpoint = [exact] {
                const double t = exact->GetTime();
                return stateSnapshot([exact, t] { exact->SetTime(t); });
            };
            const bool relative = std::get<bool>(k.parameters.at("relative"));
            const int order = l2IntegrationOrder(contributionReal(k, "integration_order"),
                                                  c.fields.get(field).descriptor().order);
            auto observation = std::make_shared<ScalarL2Observation>();
            p.diagnostics = [field, exact, relative, order,
                             observation](const FieldRegistry &fields) {
                const auto &f = fields.get(field);
                const double value = observation->evaluate(f.solution(), *exact, order, relative);
                return std::map<std::string, double>{{"", value}};
            };
            return scheduleObservation(std::move(p), k);
        },
        error);
    ContributionDescriptor each_integral;
    each_integral.parameters.optional("name_pattern", ComponentParameterKind::String,
                                      std::string("field_{index}_integral"));
    registry.registerContribution(
        "integral_each",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto &fields = k.fields.empty() ? c.system.equation.fields : k.fields;
            const auto pattern = contributionString(k, "name_pattern");
            for (std::size_t index = 0; index < fields.size(); ++index) {
                auto name = pattern;
                for (const auto &token : std::vector<std::pair<std::string, std::string>>{
                         {"{index}", std::to_string(index)}, {"{field}", fields[index]}}) {
                    std::size_t at = 0;
                    while ((at = name.find(token.first, at)) != std::string::npos) {
                        name.replace(at, token.first.size(), token.second);
                        at += token.second.size();
                    }
                }
                Contribution t;
                t.test_field = fields[index];
                t.kind = NumericalTerm::Source;
                t.coefficient = std::make_shared<mfem::ConstantCoefficient>(1.);
                if (!p.integral_observables.emplace(name, std::vector<Contribution>{t}).second)
                    throw std::runtime_error("Integral family names collide");
            }
            return p;
        },
        each_integral);
    ContributionDescriptor source_family;
    source_family.parameters
        .optional("values", ComponentParameterKind::Vector, std::vector<double>{})
        .optional("first_value", ComponentParameterKind::Scalar, 0.)
        .optional("other_value", ComponentParameterKind::Scalar, 0.);
    registry.registerContribution(
        "source_family",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto &fields = k.fields.empty() ? c.system.equation.fields : k.fields;
            auto values = std::get<std::vector<double>>(k.parameters.at("values"));
            if (values.empty()) {
                values.assign(fields.size(), contributionReal(k, "other_value"));
                if (!values.empty())
                    values.front() = contributionReal(k, "first_value");
            }
            if (values.size() != fields.size())
                throw std::runtime_error("source_family requires one value per field");
            for (std::size_t i = 0; i < fields.size(); ++i) {
                Contribution t;
                t.name = std::to_string(i);
                t.kind = NumericalTerm::Source;
                t.test_field = fields[i];
                t.coefficient = std::make_shared<mfem::ConstantCoefficient>(values[i]);
                p.contributions.push_back(std::move(t));
            }
            return p;
        },
        source_family);
    ContributionDescriptor extrema;
    declareObservationParameters(extrema);
    for (bool minimum : {true, false})
        registry.registerContribution(
            minimum ? "minimum" : "maximum",
            [minimum](const KernelConfig &k, const ContributionContext &c) {
                EquationPiece p;
                const auto field = target(k, c);
                auto *runtime = &c.runtime;
                p.diagnostics = [field, runtime, minimum](const FieldRegistry &fields) {
                    const auto &values = fields.get(field).solution();
                    return std::map<std::string, double>{
                        {"", minimum ? runtime->min(values.Min()) : runtime->max(values.Max())}};
                };
                return scheduleObservation(std::move(p), k);
            },
            extrema);
    registry.registerContribution(
        "bounds",
        [](const KernelConfig &k, const ContributionContext &c) {
            EquationPiece p;
            const auto field = target(k, c);
            auto *runtime = &c.runtime;
            p.diagnostics = [field, runtime](const FieldRegistry &fields) {
                const auto &f = fields.get(field).solution();
                return std::map<std::string, double>{{"min", runtime->min(f.Min())},
                                                     {"max", runtime->max(f.Max())}};
            };
            return scheduleObservation(std::move(p), k);
        },
        extrema);
}
} // namespace Nexus
