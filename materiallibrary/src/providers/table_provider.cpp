#include "nexus/materiallibrary/providers/table_provider.hpp"
#include "nexus/materiallibrary/providers/table_reader/long_table_reader.hpp"
#include "nexus/materiallibrary/providers/table_reader/grid_table_reader.hpp"
#include "nexus/materiallibrary/providers/table_reader/yaml_table_reader.hpp"
#include "nexus/material/scalar_material_response.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <memory>
#include <stdexcept>

namespace Nexus::MaterialLibrary {
namespace {
std::filesystem::path resolvePath(const std::string& value)
{
    std::filesystem::path path(value);
    if (std::filesystem::exists(path)) return path;
#ifdef NEXUS_SOURCE_DIR
    const auto from_source = std::filesystem::path(NEXUS_SOURCE_DIR) / path;
    if (std::filesystem::exists(from_source)) return from_source;
#endif
    throw std::runtime_error("Cannot locate material table: " + value);
}
std::string parameter(const PropertyBinding& binding, const char* name, const std::string& fallback = {})
{
    const auto found = binding.string_parameters.find(name);
    return found == binding.string_parameters.end() ? fallback : found->second;
}
std::size_t integerParameter(const PropertyBinding& binding, const char* name, std::size_t fallback)
{
    const auto text = parameter(binding, name);
    if (text.empty()) return fallback;
    try { return static_cast<std::size_t>(std::stoul(text)); }
    catch (...) { throw std::runtime_error(std::string("Table parameter must be a non-negative integer: ") + name); }
}
std::shared_ptr<TableGrid2D> load(const PropertyBinding& binding)
{
    const auto file = parameter(binding, "file");
    if (file.empty()) throw std::runtime_error("material_library.table_2d requires file");
    const auto type = parameter(binding, "table_type", "long");
    const auto path = resolvePath(file);
    TableGrid2D grid;
    if (type == "long") {
        const auto p = parameter(binding, "pressure_column", parameter(binding, "pressure_axis", "p"));
        const auto t = parameter(binding, "temperature_column", parameter(binding, "temperature_axis", "T"));
        const auto v = parameter(binding, "value_column", "k");
        grid = loadLongTable(path.string(), p, t, v);
    } else if (type == "grid" || type == "csv_grid" || type == "txt_grid") {
        grid = loadGridTable(path.string(), integerParameter(binding, "pressure_axis_row", 0), integerParameter(binding, "temperature_axis_column", 0), integerParameter(binding, "data_row_start", 1), integerParameter(binding, "data_column_start", 1));
    } else if (type == "yaml" || type == "yaml_grid") {
        grid = loadYamlTable(path.string(), parameter(binding, "pressure_key", "pressure"), parameter(binding, "temperature_key", "temperature"), parameter(binding, "values_key", "values"));
    } else {
        throw std::runtime_error("Unknown material table_type: " + type + " (expected long, grid, or yaml_grid)");
    }
    auto result = std::make_shared<TableGrid2D>();
    result->pressure = std::move(grid.pressure); result->temperature = std::move(grid.temperature); result->values = std::move(grid.values);
    return result;
}
// Axis order, interpolation, clamping and derivatives have one formula.
struct TableLaw {
    int np, nt; bool clamp;
    MFEM_HOST_DEVICE int bracket(const double* axis,int n,double x)const {
        int lo=0,hi=n-1;while(hi-lo>1){int mid=(hi+lo)/2;if(axis[mid]<=x)lo=mid;else hi=mid;}return lo;
    }
    MFEM_HOST_DEVICE void calculate(double pressure,double temperature,const double* p,
        const double* t,const double* values,double& v,double& dp,double& dt)const {
        const bool op=pressure<p[0]||pressure>p[np-1],ot=temperature<t[0]||temperature>t[nt-1];
        if((op||ot)&&!clamp){v=dp=dt=NAN;return;}
        pressure=fmax(p[0],fmin(pressure,p[np-1]));temperature=fmax(t[0],fmin(temperature,t[nt-1]));
        const int i=bracket(p,np,pressure),j=bracket(t,nt,temperature),o=i*nt+j;
        const double hx=p[i+1]-p[i],hy=t[j+1]-t[j],a=(pressure-p[i])/hx,b=(temperature-t[j])/hy;
        v=(1-a)*(1-b)*values[o]+a*(1-b)*values[o+nt]+(1-a)*b*values[o+1]+a*b*values[o+nt+1];
        dp=op?0:((1-b)*(values[o+nt]-values[o])+b*(values[o+nt+1]-values[o+1]))/hx;
        dt=ot?0:((1-a)*(values[o+1]-values[o])+a*(values[o+nt+1]-values[o+nt]))/hy;
    }
    MFEM_HOST_DEVICE void value(PointInput x,PointParameters p,PointOutput y)const {
        double dp,dt;calculate(x[0],x[1],p.data,p.data+np,p.data+np+nt,y[0],dp,dt);
    }
    MFEM_HOST_DEVICE void direction(PointInput x,PointInput dx,PointParameters p,PointOutput y)const {
        double v,dp,dt;calculate(x[0],x[1],p.data,p.data+np,p.data+np+nt,v,dp,dt);y[0]=dp*dx[0]+dt*dx[1];
    }
};
class Table2DProvider final : public PropertyProvider {
public:
    using PropertyProvider::evaluate;
    std::shared_ptr<PropertyProvider> clone() const override { return std::make_shared<Table2DProvider>(*this); }
    std::string name() const override { return "material_library.table_2d"; }
    std::vector<StateDependency> dependencies() const override { return {{{"pressure", 1}, {"Pa"}}, {{"temperature", 1}, {"K"}}}; }
    bool supports(PropertyExecution execution) const override { return execution == PropertyExecution::DeviceNative || execution == PropertyExecution::HostStaged; }
    bool supportsStaging(HostStagingPoint point) const override { return point == HostStagingPoint::AcceptedStep; }
    void validateBinding(const PropertyBinding& binding) const override { (void)table(binding); }
    std::shared_ptr<ScalarMaterialResponse> scalarResponse(const PropertyBinding& binding) const override {
        const auto grid=table(binding);const auto mode=parameter(binding,"extrapolation","error");
        if(mode!="clamp"&&mode!="error")throw std::runtime_error("Table extrapolation must be error or clamp");
        std::vector<double> data;data.insert(data.end(),grid->pressure.begin(),grid->pressure.end());
        data.insert(data.end(),grid->temperature.begin(),grid->temperature.end());
        data.insert(data.end(),grid->values.begin(),grid->values.end());
        return std::make_shared<ScalarMaterialResponse>(
            std::vector<QuantityContract>{{"pressure","pressure","Pa","Table pressure"},{"temperature","temperature","K","Table temperature"}},
            QuantityContract{binding.key.name,binding.key.name,binding.unit.text,"Bilinear material table"},
            ScalarMaterialResponse::Data{localResponse(TableLaw{int(grid->pressure.size()),int(grid->temperature.size()),mode=="clamp"},data),dataHash()});
    }
    double evaluate(const std::map<StateKey, double>& states, const PropertyBinding& binding) const override {
        const auto grid=table(binding);
        const auto mode=parameter(binding,"extrapolation","error");
        if(mode!="clamp"&&mode!="error")throw std::runtime_error("Table extrapolation must be error or clamp");
        TableLaw law{int(grid->pressure.size()),int(grid->temperature.size()),mode=="clamp"};
        double value,dp,dt;
        law.calculate(states.at({"pressure",1}),states.at({"temperature",1}),grid->pressure.data(),
            grid->temperature.data(),grid->values.data(),value,dp,dt);
        if(!std::isfinite(value))throw std::runtime_error("Material table state is outside its tabulated range");
        return value;
    }
    double evaluate(double, const PropertyBinding& binding) const override { throw std::runtime_error("2D table provider requires pressure and temperature states"); }
    std::string dataHash() const override { return "material_library.table_2d@2"; }
private:
    std::shared_ptr<TableGrid2D> table(const PropertyBinding& binding) const {
        const auto key = parameter(binding, "file") + "|" + parameter(binding, "table_type", "long") + "|" + parameter(binding, "pressure_column", parameter(binding, "pressure_axis")) + "|" + parameter(binding, "temperature_column", parameter(binding, "temperature_axis")) + "|" + parameter(binding, "value_column") + "|" + parameter(binding, "pressure_axis_row") + "|" + parameter(binding, "temperature_axis_column") + "|" + parameter(binding, "data_row_start") + "|" + parameter(binding, "data_column_start");
        const auto found = cache_.find(key); if (found != cache_.end()) return found->second;
        auto loaded = load(binding); cache_.emplace(key, loaded); return loaded;
    }
    mutable std::map<std::string, std::shared_ptr<TableGrid2D>> cache_;
};
}
std::shared_ptr<PropertyProvider> table2DProvider() { return std::make_shared<Table2DProvider>(); }
}
