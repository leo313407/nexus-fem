#include "nexus/registry/component_registry.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/coupling/coupling_graph.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/solver/solve_group.hpp"
#include <stdexcept>
#include <iostream>
#include <limits>
namespace {
class TrackingPreconditioner final:public mfem::Solver {
public:TrackingPreconditioner():mfem::Solver(1){}int bindings=0;
    void SetOperator(const mfem::Operator&)override{++bindings;}
    void Mult(const mfem::Vector& x,mfem::Vector& y)const override{y=x;}
};
template<class F> void rejected(F fn,const std::string& text){bool okay=false;try{fn();}catch(const std::exception& e){okay=std::string(e.what()).find(text)!=std::string::npos;}if(!okay)throw std::runtime_error("Missing expected rejection: "+text);}
}
int main(){try{
    Nexus::ComponentRegistry registry;
    registry.registerEquation("parameterless", {}, false);
    if (!registry.equationSchema("parameterless") || !registry.equationSchema("parameterless")->empty())
        throw std::runtime_error("Every equation must have an explicit (possibly empty) schema");
    Nexus::ComponentParameterSchema schema;
    schema.required("field",Nexus::ComponentParameterKind::FieldReference).describe("field","physical scalar input","K");
    schema.optional("value",Nexus::ComponentParameterKind::Scalar,2.0);
    registry.registerEquation("contract",{},false,schema);
    mfem::Mesh mesh=mfem::Mesh::MakeCartesian2D(1,1,mfem::Element::QUADRILATERAL);
    Nexus::FieldConfig cfg;cfg.name="u";cfg.mesh="mesh";Nexus::Field field(cfg,mesh);
    Nexus::ComponentParameters supplied{{"field",std::string("u")}};
    auto resolved=schema.resolve(supplied,{"u"});if(std::get<double>(resolved.at("value"))!=2)throw std::runtime_error("default");
    rejected([&]{schema.resolve({}, {"u"});},"Required");
    rejected([&]{schema.resolve({{"field",2.0}}, {"u"});},"wrong type");
    rejected([&]{schema.resolve({{"field",std::string("bad")}}, {"u"});},"unknown field");
    rejected([&]{schema.resolve({{"typo",1.0}}, {"u"});},"Unknown");
    if(registry.equationSchema("contract")->definitions().at("field").unit!="K")throw std::runtime_error("query metadata");
    Nexus::ComponentParameterSchema default_field;default_field.optional("field",Nexus::ComponentParameterKind::FieldReference,std::string("absent"));
    rejected([&]{default_field.resolve({}, {"u"});},"unknown field");
    Nexus::ComponentParameterSchema nonfinite;nonfinite.optional("value",Nexus::ComponentParameterKind::Scalar,std::numeric_limits<double>::quiet_NaN());
    rejected([&]{nonfinite.resolve({});},"Non-finite");
    Nexus::EquationDefinition equation;equation.fields={"u"};Nexus::LocalContribution c;c.name="response";c.test_field="u";
    c.reads={{"u"},{"external"},{"accepted",Nexus::EvaluationChannel::Value,0,Nexus::StateLevel::Accepted}};
    c.nonlinear_pairs={{0,1}};equation.local_contributions={c};auto reads=Nexus::describeDependencies(equation,"consumer");
    if(reads.size()!=3||reads[1].source_field!="external"||reads[2].level!=Nexus::StateLevel::Accepted)throw std::runtime_error("dependency enumeration lost reads/levels");
    Nexus::EquationDefinition structured;structured.fields={"a","b"};Nexus::StructuredMassContribution pattern;
    pattern.name="pattern";pattern.fields=structured.fields;pattern.coupling={0,0,0,0};structured.structured_contributions={pattern};
    if(!Nexus::describeDependencies(structured,"consumer").empty())throw std::runtime_error("Zero operator created false dependencies");
    structured.structured_contributions[0].coupling={1,0,0,2};
    if(Nexus::describeDependencies(structured,"consumer").size()!=2)throw std::runtime_error("Sparse dependency pattern lost");
    structured.structured_contributions[0].left={1,0};structured.structured_contributions[0].right={0,2};
    auto factored=Nexus::describeDependencies(structured,"consumer");
    if(factored.size()!=1||factored[0].source_field!="b"||factored[0].target_field!="a")throw std::runtime_error("Rank-one dependency pattern lost");
    Nexus::CouplingGraph graph;
    auto edge=[&](const std::string& source,const std::string& target,const std::string& input){Nexus::CouplingEdge e;e.source_system="a";e.target_system="b";e.source_field=source;e.target_field=target;e.purpose="physics";e.input=input;e.target_buffer=std::make_unique<mfem::GridFunction>(&field.space());return e;};
    graph.add(edge("u","x","first"));graph.add(edge("v","y","second"));
    if(graph.edges().size()!=2)throw std::runtime_error("multi-quantity transfer lost");
    graph.bufferByInput("b","first");rejected([&]{graph.buffer("a","b","physics");},"Ambiguous");
    rejected([&]{graph.add(edge("u","x","first"));},"Duplicate");
    rejected([&]{graph.add(edge("v","y","first"));},"Multiple producers");
    rejected([&]{graph.bufferByInput("b","absent");},"No producer");
    Nexus::CoefficientConfig direct;direct.type="coupled_expression";direct.expression="0.1*external_value";
    Nexus::CoefficientConfig::FieldDependency binding;binding.system="a";binding.input="first";binding.time_level="snapshot";
    direct.field_dependencies["external_value"]=binding;
    auto direct_value=registry.buildCoefficient(direct,field.space(),field,graph,"b");
    const auto& coefficient_reads=registry.dependencyDescriptors();
    if(coefficient_reads.size()!=1||coefficient_reads.front().input!="first"||coefficient_reads.front().term!="inline:coupled_expression")throw std::runtime_error("Direct coefficient dependency not collected");
    auto conventional=edge("u","z","third");conventional.purpose="coefficient:chosen:external_value";graph.add(std::move(conventional));
    direct.name="chosen";direct.field_dependencies["external_value"].input.clear();direct.field_dependencies["external_value"].field="u";
    auto conventional_value=registry.buildCoefficient(direct,field.space(),field,graph,"b");
    if(registry.dependencyDescriptors().back().target_field!="z")throw std::runtime_error("Conventional coefficient purpose binding lost");
    TrackingPreconditioner tracked;Nexus::PerformanceOperator measured(tracked,"test.preconditioner");mfem::IdentityOperator identity(1);
    Nexus::PerformanceOperator legacy_operator(identity,"test.operator");legacy_operator.SetOperator(identity);
    measured.SetOperator(identity);if(tracked.bindings!=1)throw std::runtime_error("measurement suppressed operator binding");
    if(Nexus::Performance::enabled()) {
        {Nexus::PerformanceScope outer("test.outer",false);{Nexus::PerformanceScope inner("test.inner",false);volatile double value=0;for(int i=0;i<1000;++i)value+=i;}}
        const auto& a=Nexus::Performance::samples().at("test.outer");const auto& b=Nexus::Performance::samples().at("test.inner");
        if(a.calls!=1||b.calls!=1||std::abs(a.seconds-a.exclusive_seconds-b.seconds)>1e-8)throw std::runtime_error("nested timing accounting");
    }
    std::cout<<"platform contract passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
