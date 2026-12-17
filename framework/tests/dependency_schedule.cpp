// Independent source module fixture: simple declared weak form, no built-in physics.
#include "nexus/app/application.hpp"
#include "nexus/app/command_line.hpp"
#include "nexus/config/case_loader.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/equation/equation_definition.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include <iostream>
using namespace Nexus;
namespace {
struct Response {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters p,PointOutput y) const {y[0]=x[0]-p[0]*x[1]-p[1];}
    MFEM_HOST_DEVICE void direction(PointInput,PointInput dx,PointParameters p,PointOutput y) const {y[0]=dx[0]-p[0]*dx[1];}
};
struct IdentityMaterial {
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters,PointOutput y)const{y[0]=x[0];}
    MFEM_HOST_DEVICE void direction(PointInput,PointInput x,PointParameters,PointOutput y)const{y[0]=x[0];}
};
void registerFixture(ComponentRegistry& registry) {
    registry.registerModule("schedule_fixture");
    auto declare=[](const SystemConfig& config,FieldRegistry&,RuntimeContext&,ComponentRegistry&,CouplingGraph& coupling,CoefficientRegistry&) {
        EquationDefinition d;d.fields=config.equation.fields;const auto u=d.fields.at(0);
        const auto input=systemString(config,"input",u),layer=systemString(config,"layer","snapshot");
        LocalContribution c;c.name="response";c.test_field=u;c.tests={{EvaluationChannel::Value}};c.affine=true;
        c.reads={{u,EvaluationChannel::Value},{input,EvaluationChannel::Value,0,dependencyStateLevel(layer)}};
        c.reads[1].refresh=systemString(config,"read_refresh");
        c.response=localResponse(Response{},{systemReal(config,"feedback",0),systemReal(config,"forcing",1)});
        if(systemBool(config,"material",false)) {
            c.reads.resize(1);
            MaterialUse use;use.name="property";
            use.material=std::make_shared<ScalarMaterialResponse>(std::vector<QuantityContract>{{"input","scalar","1","Dependency"}},QuantityContract{"output","scalar","1","Property"},ScalarMaterialResponse::Data{localResponse(IdentityMaterial{}),"identity@1"});
            MaterialInputBinding binding;binding.read={input,EvaluationChannel::Value,0,dependencyStateLevel(layer)};binding.read.refresh=layer=="accepted"?"accepted":layer=="current"?"evaluation":"subsolve";
            use.inputs.emplace("input",std::move(binding));c.materials={std::move(use)};
        }
        d.local_contributions.push_back(std::move(c));
        const auto transfer_input=systemString(config,"transfer_input");
        if(!transfer_input.empty()) {
            const auto& edge=coupling.incoming(config.name,transfer_input);
            Contribution source;source.name="transferred_source";source.kind=NumericalTerm::Source;source.test_field=u;
            source.coefficient=std::make_shared<mfem::GridFunctionCoefficient>(&coupling.bufferByInput(config.name,transfer_input));
            source.scale=systemReal(config,"transfer_feedback",1);source.refresh_on_snapshot=true;d.contributions.push_back(std::move(source));
        }
        if(config.type=="schedule_transient") {Contribution mass;mass.name="storage";mass.kind=NumericalTerm::Mass;mass.test_field=mass.trial_field=u;mass.time_derivative=true;d.contributions.push_back(mass);}
        auto solves=std::make_shared<int>(0);
        d.observe_accepted=[solves](double,const FieldRegistry&){++*solves;};
        if(systemBool(config,"lifecycle",false))d.lifecycle=std::make_shared<EquationLifecycle>();
        d.diagnostics=[u,solves](const FieldRegistry& fields){return std::map<std::string,double>{{"sample_"+u,fields.get(u).solution().Max()},{"solves_"+u,static_cast<double>(*solves)}};};
        return d;
    };
    ComponentParameterSchema schema;
    for (const auto& key : {"input", "read_refresh", "transfer_input"})
        schema.optional(key, ComponentParameterKind::String, std::string{});
    schema.enumeration("layer", false, {"current", "snapshot", "accepted", "history"}, "snapshot");
    for (const auto& key : {"feedback", "transfer_feedback"})
        schema.optional(key, ComponentParameterKind::Scalar, 0.);
    schema.optional("forcing", ComponentParameterKind::Scalar, 1.);
    for (const auto& key : {"material", "lifecycle"})
        schema.optional(key, ComponentParameterKind::Boolean, false);
    registry.registerEquation("schedule_scalar", declare, false, schema);
    registry.registerEquation("schedule_transient", declare, true, schema);

}
}
int main(int argc,char** argv){try{
    auto command=CommandLine::parse(argc,argv);auto config=CaseLoader().load(command.casePath());command.apply(config);
    RuntimeContext runtime(argc,argv,config.device,config.device_policy,config.device_ids);
    Application app(std::move(config),runtime,command.casePath(),registerFixture);
    if(command.inspect()){app.inspect();return 0;}return app.run();
}catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}}
