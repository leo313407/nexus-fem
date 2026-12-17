// Qualification only: independent directional audit of the public compiled
// equation. The application itself contains no FE or solver loops.
#include <nexus/Components.hpp>
#include <nexus/config/case_loader.hpp>
#include <nexus/discretization/discrete_plan.hpp>
#include <nexus/coefficient/coefficient_registry.hpp>
#include <nexus/coupling/coupling_graph.hpp>
#include <nexus/mesh/mesh_registry.hpp>
#include <nexus/runtime/runtime_context.hpp>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <cmath>
void registerSimplifiedPWR(Nexus::Components&);
using namespace Nexus;
void require(bool v,const std::string& s){if(!v)throw std::runtime_error(s);}
int main(int argc,char** argv){try{
 auto c=CaseLoader().load(argv[1]);RuntimeContext runtime(argc,argv,argc>3?argv[3]:"cpu","round_robin_shared");
 const bool assembled=!runtime.usesDevice()&&runtime.size()==1;
 for(auto& m:c.meshes)m.parallel=!assembled;
 ComponentRegistry registry;MaterialRuntime materials;registry.setMaterialRuntime(&materials);Components components(registry);registerSimplifiedPWR(components);
 MeshRegistry meshes;for(const auto& m:c.meshes)meshes.create(m,runtime.communicator());
 materials.initialize(c,meshes.entries(),runtime.communicator());FieldRegistry fields;for(const auto& f:c.fields)fields.create(f,meshes);
 if(std::string(argv[2])!="uniform")for(const auto& f:c.fields)if(f.name!="u") {
  const auto path=std::filesystem::path(argv[2])/(f.name+".rank000000.gf");std::ifstream in(path);require(bool(in),"Missing reference "+path.string());
  mfem::GridFunction loaded(fields.get(f.name).space().GetMesh(),in);require(loaded.Size()==fields.get(f.name).solution().Size(),"Reference space mismatch");fields.get(f.name).solution()=static_cast<const mfem::Vector&>(loaded);fields.get(f.name).acceptCurrent();
 }
 if(std::string(argv[2])=="uniform") {
  fields.get("Ts").solution()=600.;fields.get("Tf").solution()=600.;
  mfem::FunctionCoefficient pressure([](const mfem::Vector& x){return 5.4e6-8e5*x[1];});
  fields.get("p").solution().ProjectCoefficient(pressure);
 }
 CouplingGraph coupling;coupling.bindFields(fields);CoefficientRegistry coefficients(c.coefficients);
 SystemConfig combined;combined.name="audit";combined.type="composed";
 for(const auto& s:c.systems){combined.equation.fields.insert(combined.equation.fields.end(),s.equation.fields.begin(),s.equation.fields.end());combined.equation.kernels.insert(combined.equation.kernels.end(),s.equation.kernels.begin(),s.equation.kernels.end());combined.equation.boundary_conditions.insert(combined.equation.boundary_conditions.end(),s.equation.boundary_conditions.begin(),s.equation.boundary_conditions.end());}
 // Qualify repeated item names when composing one audit equation.
 for(std::size_t i=0;i<combined.equation.kernels.size();++i)combined.equation.kernels[i].name=std::to_string(i)+"_"+combined.equation.kernels[i].name;
 auto definition=composeEquation(combined,fields,runtime,registry,coupling,coefficients);
 DiscretePlan plan(definition,fields,runtime,assembled?"full":"partial");mfem::Vector base,full;plan.gather(base);plan.snapshotExternal();
 if(argc>4&&std::string(argv[4])=="bdf1") {
  require(plan.hasLocalStorage(),"BDF1 audit input has no local storage");
  fields.get("Ts").solution()=550.;fields.get("Tf").solution()=550.;
  fields.get("phi").solution()*=.8;fields.get("C").solution()*=.9;
  plan.snapshotExternal();plan.commitLocalStorage();plan.beginLocalStorageStep();
  mfem::Vector old;plan.gather(old);old*=4.;plan.publish(base);plan.snapshotExternal();plan.setTimeDerivative(4.,old);
 }
 require(plan.residual(base,EvaluationPoint::NewtonBase,full),"Invalid physical audit base");
 const std::vector<double> scales={1e17,1.3127383439490443e17,1e6,50,50};
 auto norm=[&](const mfem::Vector& x){return std::sqrt(runtime.sum(x*x));};
 const auto& offsets=plan.layout().algebraOffsets();
 for(int mode=0;mode<=plan.layout().blocks();++mode){
  mfem::Vector direction(base.Size());direction=0.;direction.UseDevice(true);auto* dx=direction.HostWrite();
  for(int k=0;k<plan.layout().blocks();++k)if(mode==k||mode==plan.layout().blocks())for(int i=offsets[k];i<offsets[k+1];++i)dx[i]=scales[k]*std::sin(.19*(i+1+runtime.rank()));
  direction.SetSubVector(plan.essential(),0.);plan.residual(base,EvaluationPoint::NewtonBase,full);mfem::Vector action;plan.analyticAction(direction,action);
  const bool expected[5][5]={{true,true,false,true,true},{true,true,false,true,true},{false,false,true,false,true},{true,false,false,true,true},{false,false,true,true,true}};
  if(mode<5)for(int row=0;row<5;++row){mfem::Vector value(action,offsets[row],offsets[row+1]-offsets[row]);if(expected[row][mode])require(norm(value)>1e-8,"Missing required physical cross derivative");}
  if(assembled){mfem::Vector matrix;plan.assembledTangent().Mult(direction,matrix);matrix-=action;require(norm(matrix)/norm(action)<2e-12,"Physical tangent matrix differs from JVP");}
  std::vector<double> best(plan.layout().blocks(),1e300);double global_best=1e300;
  for(double h:{1e-2,1e-3,1e-4,1e-5,1e-6,1e-7}){
   mfem::Vector plus(base),minus(base),rp,rm;plus.Add(h,direction);minus.Add(-h,direction);
   if(!plan.residual(plus,EvaluationPoint::Trial,rp)||!plan.residual(minus,EvaluationPoint::Trial,rm))continue;
   rp-=rm;rp/=2*h;rp-=action;rp.SetSubVector(plan.essential(),0.);
   mfem::Vector unrestricted(action);unrestricted.SetSubVector(plan.essential(),0.);
   global_best=std::min(global_best,norm(rp)/std::max(1e-30,norm(unrestricted)));
   for(int row=0;row<plan.layout().blocks();++row){mfem::Vector error(rp,offsets[row],offsets[row+1]-offsets[row]),j(unrestricted,offsets[row],offsets[row+1]-offsets[row]);double magnitude=norm(j);if(magnitude>1e-8)best[row]=std::min(best[row],norm(error)/magnitude);}
  }
  require(global_best<1e-6,"Physical combined JVP failed");
  for(int row=0;row<plan.layout().blocks();++row)if(best[row]<1e299){std::cout<<"direction="<<mode<<" row="<<row<<" best="<<std::setprecision(12)<<best[row]<<'\n';require(best[row]<1e-6,"Physical individual cross direction failed");}
 }
 if(runtime.isRoot())std::cout<<"Physical full-field direction scan passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
