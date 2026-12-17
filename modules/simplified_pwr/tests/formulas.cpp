#include "AbsorptionSection.hpp"
#include "ProductionSection.hpp"
#include "NeutronDiffusivity.hpp"
#include "Density.hpp"
#include "HeatCapacity.hpp"
#include "SensibleEnthalpy.hpp"
#include "EnthalpyFlux.hpp"
#include "EnthalpyOutflow.hpp"
#include "SolidSensibleStorage.hpp"
#include "FluidEnthalpyStorage.hpp"
#include "Conductivity.hpp"
#include "Absorption.hpp"
#include "Production.hpp"
#include "Decay.hpp"
#include "FissionHeat.hpp"
#include "Exchange.hpp"
#include "MassFlux.hpp"
#include "AxialVelocity.hpp"
#include "EnergyFlux.hpp"
#include "EnergyOutflow.hpp"
#include "MassOutflow.hpp"
#include "MassInlet.hpp"
#include "ConductiveOutflow.hpp"
#include "SolidStorage.hpp"
#include "FluidStorage.hpp"
#include "FluidMass.hpp"
#include <nexus/config/case_loader.hpp>
#include <nexus/runtime/runtime_context.hpp>
#include <cmath>
#include <iostream>
#include <type_traits>
using namespace SimplifiedPWR;
using namespace Nexus;
void require(bool yes,const std::string& what){if(!yes)throw std::runtime_error(what);}
MFEM_HOST_DEVICE double component(double y,int){return y;}
MFEM_HOST_DEVICE double component(PointVector y,int c){return y[c];}
template<class T> void check(const std::string& name,const ComponentParameters& params,const std::vector<double>& input,const std::vector<double>& wanted) {
 const auto schema=T::validParams().resolved(params,2);const T formula(schema);
 mfem::Vector data(input.size()),delta(input.size()),out(wanted.size()*2);out.UseDevice(true);data.UseDevice(true);delta.UseDevice(true);
 for(int i=0;i<data.Size();++i)data[i]=input[i];
 for(int mode=0;mode<=data.Size();++mode) {
  for(int c=0;c<data.Size();++c)delta[c]=(mode==data.Size()||mode==c)?std::max(std::abs(data[c]),1.)*.07:0.;
  const auto* x=data.Read();const auto* dx=delta.Read();auto* y=out.Write();const int nc=wanted.size();
  mfem::forall(1,[=] MFEM_HOST_DEVICE(int){const auto v=formula.value({x,1,0}),d=formula.direction({x,1,0},{dx,1,0});for(int c=0;c<nc;++c){y[c]=component(v,c);y[nc+c]=component(d,c);}});
  const auto* result=out.HostRead();double best=1.;
  for(int c=0;c<nc;++c)require(std::abs(result[c]-wanted[c])<2e-12*std::max(std::abs(wanted[c]),1.),name+" value");
  for(double step:{1e2,1e1,1.,1e-1,1e-2,1e-3,1e-4,1e-5,1e-6,1e-7}) {
   mfem::Vector plus(data),minus(data);plus.Add(step,delta);minus.Add(-step,delta);
   const auto* xp=plus.Read();const auto* xm=minus.Read();mfem::Vector fd(nc);fd.UseDevice(true);auto* fy=fd.Write();
   mfem::forall(1,[=] MFEM_HOST_DEVICE(int){auto a=formula.value({xp,1,0}),b=formula.value({xm,1,0});for(int c=0;c<nc;++c)fy[c]=(component(a,c)-component(b,c))/(2*step);});
   const auto* values=fd.HostRead();double error=0,scale=0;for(int c=0;c<nc;++c){error+=std::pow(values[c]-result[nc+c],2);scale+=std::pow(result[nc+c],2);}best=std::min(best,std::sqrt(error)/std::max(1.,std::sqrt(scale)));
  }
  require(best<1e-7,name+" direction "+std::to_string(mode)+" error="+std::to_string(best));
 }
 std::cout<<name<<" value and individual/joint directions passed\n";
}
int main(int argc,char** argv){try{
 RuntimeContext runtime(argc,argv,argc>2?argv[2]:"cpu","round_robin_shared");auto config=CaseLoader().load(argv[1]);
 auto property=[&](const std::string& phase,const std::string& key){for(const auto& m:config.materials)if(m.name==phase){ComponentParameters p;for(const auto& v:m.properties.at(key).parameters)p[v.first]=v.second;return p;}throw std::runtime_error("property absent");};
 const double ts=460.,tf=320.,T=tf+273.15,S=ts+273.15,phi=1.7e17,C=1.3e17;
 const double rho=598.24+2.93*tf-.00836*tf*tf,cp=20600-126*tf+.2539*tf*tf,k=.335+.0034*tf-8.82e-6*tf*tf;
 const double cps=244.91+.0475*ts+2.58e-5*ts*ts,ks=7.81-.0083*ts+3.036e-6*ts*ts;
 const double D=.092-2.75e-7*(ts+tf),a=15.22+3.46e-5*ts+1.04e-5*tf,F=18.9-1.04e-4*ts-.0104*tf;
 check<Density>("density",property("fluid","pwr_density"),{T},{rho});
 check<HeatCapacity>("fluid cp",property("fluid","pwr_heat_capacity"),{T},{cp});
 check<Conductivity>("fluid k",property("fluid","pwr_conductivity"),{T},{k});
 check<HeatCapacity>("solid cp",property("solid","pwr_heat_capacity"),{S},{cps});
 check<Conductivity>("solid k",property("solid","pwr_conductivity"),{S},{ks});
 check<NeutronDiffusivity>("D",property("nuclear","pwr_diffusivity"),{S,T},{D});
 check<AbsorptionSection>("a",property("nuclear","pwr_absorption"),{S,T},{a});
 check<ProductionSection>("F=nu Sigmaf",property("nuclear","pwr_production"),{S,T},{F});
 check<Absorption>("absorption",{},{phi,a},{a*phi});check<Production>("production",{},{phi,F},{F*phi});
 check<Decay>("decay",{{"lambda",.0785}},{C},{.0785*C});
 check<FissionHeat>("fission heat",{{"porosity",.39},{"energy_per_fission",3.204353268e-11},{"neutron_yield",2.43}},{phi,F},{.61*3.204353268e-11/2.43*F*phi});
 check<Exchange>("exchange",{{"alpha",4105.},{"area_density",61.}},{S,T},{250405*(S-T)});
 ComponentParameters flow{{"porosity",.39},{"resistance",90.},{"gravity",-9.81}};const double pz=-5e5,G=.39*.39/90*(rho*(-9.81)-pz);
 check<MassFlux>("mass volume flux",flow,{0.,pz,rho},{0.,-G});check<MassOutflow>("mass boundary flux",flow,{0.,pz,rho},{0.,G});
 check<MassInlet>("inlet phase velocity to mass flux",{{"porosity",.39},{"speed",5.}},{rho},{0.,.39*5*rho});
 check<ConductiveOutflow>("conductive boundary flux",{{"fraction",.39}},{3.,20.,k},{-.39*k*3.,-.39*k*20.});
 check<AxialVelocity>("phase velocity",flow,{0.,pz,rho},{G/(.39*rho)});
 flow["offset"]=273.15;
 // Explicit inputs precede appended material channels in the SDK point layout.
 check<EnergyFlux>("energy volume flux",flow,{0.,pz,T,3.,20.,rho,cp,k},{.39*k*3.,.39*k*20.-G*cp*tf});
 check<EnergyOutflow>("energy outlet",flow,{0.,pz,T,rho,cp},{0.,G*cp*tf});
 check<SolidStorage>("Us",{{"porosity",.39},{"solid_density",10960.},{"offset",273.15}},{S,cps},{.61*10960*cps*ts});
 check<FluidStorage>("Uf",{{"porosity",.39},{"offset",273.15}},{T,cp,rho},{.39*rho*cp*tf});
 check<FluidMass>("Mf",{{"porosity",.39}},{rho},{.39*rho});
 // Independent two-point Gauss integration of cp is exact for the quadratic
 // capacity. It does not reuse the material's factored primitive expression.
 auto integral=[](double a,double b,double c,double lo,double hi) {
  const double mid=.5*(lo+hi),r=(hi-lo)/std::sqrt(12.);
  auto capacity=[&](double t){return a+b*t+c*t*t;};
  return .5*(hi-lo)*(capacity(mid-r)+capacity(mid+r));
 };
 auto hp=property("fluid","pwr_heat_capacity");hp["reference_temperature"]=563.15;
 auto sp=property("solid","pwr_heat_capacity");sp["reference_temperature"]=563.15;
 const double hf=integral(20600.,-126.,.2539,290.,tf),hs=integral(244.91,.0475,2.58e-5,290.,ts);
 check<SensibleEnthalpy>("fluid integral cp",hp,{T},{hf});
 check<SensibleEnthalpy>("solid integral cp",sp,{S},{hs});
 check<SensibleEnthalpy>("enthalpy zero at reference",hp,{563.15},{0.});
 check<SensibleEnthalpy>("signed enthalpy below reference",hp,{553.15},{integral(20600.,-126.,.2539,290.,280.)});
 const SensibleEnthalpy hf_formula(SensibleEnthalpy::validParams().resolved(hp,2));
 double temperature[]={T},unit_direction[]={1.};
 require(std::abs(hf_formula.direction({temperature,1,0},{unit_direction,1,0})-cp)<1e-10,"dh/dT must equal original cp");
 ComponentParameters enthalpy_flow=flow;enthalpy_flow.erase("offset");
 check<EnthalpyFlux>("enthalpy volume flux",enthalpy_flow,{0.,pz,3.,20.,rho,hf,k},{.39*k*3.,.39*k*20.-G*hf});
 check<EnthalpyOutflow>("enthalpy outlet",enthalpy_flow,{0.,pz,rho,hf},{0.,G*hf});
 check<SolidSensibleStorage>("solid integral storage",{{"porosity",.39},{"solid_density",10960.}},{hs},{.61*10960*hs});
 check<FluidEnthalpyStorage>("fluid enthalpy storage",{{"porosity",.39}},{rho,hf},{.39*rho*hf});
 // Polynomial extrema and dense interior sampling use independent identities.
 double ufmin=1e300,usmin=1e300;
 for(int i=0;i<=4500;++i){double t=250.+.5*i;double c=244.91+.0475*t+2.58e-5*t*t;double d=.0475+5.16e-5*t;usmin=std::min(usmin,.61*10960*(c+t*d));require(7.81-.0083*t+3.036e-6*t*t>0,"solid positivity");}
 for(int i=0;i<=600;++i){double t=250.+.25*i;double r=598.24+2.93*t-.00836*t*t,dr=2.93-.01672*t,c=20600-126*t+.2539*t*t,dc=-126+.5078*t;ufmin=std::min(ufmin,.39*((dr*c+r*dc)*t+r*c));require(r>0&&c>0&&.335+.0034*t-8.82e-6*t*t>0,"fluid positivity");}
 require(usmin>0&&ufmin>0,"product storage derivative positivity");
 if(runtime.isRoot())std::cout<<"storage derivative minima Us="<<usmin<<" Uf="<<ufmin<<"; independent formula qualification passed\n";
 return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
