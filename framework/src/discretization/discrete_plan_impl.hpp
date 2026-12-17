#pragma once
// Private compilation bindings and runtime owners; not part of the author SDK.
#include "nexus/discretization/discrete_plan.hpp"
#include "nexus/discretization/assembly_result.hpp"
#include "nexus/discretization/volume_quadrature.hpp"
#include "nexus/discretization/rt_l2_divergence.hpp"
#include "nexus/boundary/boundary_marker.hpp"
#include "nexus/field/field_registry.hpp"
#include "nexus/runtime/runtime_context.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/config/system_settings.hpp"
#include "nexus/solver/pressure_solver_service.hpp"
#include "nexus/solver/eigen_system.hpp"
#include "nexus/compat/hypre_compat.hpp"
#include "nexus/time/bdf.hpp"
#include "nexus/solver/linearization_audit.hpp"
#include "nexus/equation/equation_lifecycle.hpp"
#include "nexus/time/transient_system.hpp"
#include "nexus/time/vector_history.hpp"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <tuple>
#include <set>
#include <stdexcept>


namespace Nexus {
class DiscretePlanCache {
public:
    struct Entry {
        std::weak_ptr<AssemblyResult> storage;
        mfem::Operator* op=nullptr;mfem::BilinearForm* form=nullptr;
        mfem::MixedBilinearForm* mixed=nullptr;mfem::Vector* load=nullptr;
        std::shared_ptr<mfem::Coefficient> coefficient;
    };
    std::map<std::string,Entry> entries;
    struct CombinedEntry {
        std::weak_ptr<AssemblyResult> storage;
        mfem::Operator* op=nullptr;
        mfem::BilinearForm* form=nullptr;
        std::vector<std::shared_ptr<mfem::Coefficient>> coefficients;
    };
    std::map<std::string,CombinedEntry> combined_entries;
    struct MassEntry {std::weak_ptr<AssemblyResult> storage;std::vector<mfem::Operator*> operators;};
    std::map<std::string,MassEntry> mass_entries;
};
namespace PlanDetail {
inline std::vector<Field*> bindFields(const EquationDefinition& definition,FieldRegistry& registry) {
    std::vector<Field*> fields;std::set<std::string> names;
    for(const auto& name:definition.fields) {
        if(!names.insert(name).second) throw std::runtime_error("Duplicate equation unknown "+name);
        auto& field=registry.get(name);
        if(field.descriptor().components!=1 || field.space().GetVDim()!=1)
            throw std::runtime_error("Equation plan requires components=1 for scalar H1/L2 and RT fields: "+name);
        fields.push_back(&field);
    }
    for(auto* field:fields)field->space().GetMesh()->EnsureNodes();
    if(fields.empty()) throw std::runtime_error("An equation plan needs at least one unknown field");
    for(auto* field:fields) if(field->space().GetMesh()!=fields.front()->space().GetMesh() ||
                                field->isParallel()!=fields.front()->isParallel())
        throw std::runtime_error("A solve group currently requires one mesh and parallel layout");
    return fields;
}
class AccumulatedTimer {
public:
    explicit AccumulatedTimer(double& seconds):seconds_(seconds),start_(std::chrono::steady_clock::now()){}
    ~AccumulatedTimer(){seconds_+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start_).count();}
private:double& seconds_;std::chrono::steady_clock::time_point start_;
};
class ActionOperator final:public mfem::Operator {
public:
    ActionOperator(int size,std::function<void(const mfem::Vector&,mfem::Vector&)> action)
        :mfem::Operator(size),action_(std::move(action)){}
    void Mult(const mfem::Vector& x,mfem::Vector& y)const override{action_(x,y);}
private:std::function<void(const mfem::Vector&,mfem::Vector&)> action_;
};
inline mfem::Vector block(const mfem::Vector& v,const mfem::Array<int>& offsets,int i) {
    mfem::Vector result;
    result.MakeRef(const_cast<mfem::Vector&>(v),offsets[i],offsets[i+1]-offsets[i]);
    result.UseDevice(true);return result;
}
inline mfem::Vector block(const mfem::Vector& v,const BlockLayout& layout,int i) {return block(v,layout.algebraOffsets(),i);}
} // namespace
using namespace PlanDetail;
class DiscretePlan::Impl {
public:
    struct Native {
        Contribution spec;
        int row=-1,column=-1;
        std::shared_ptr<AssemblyResult> storage;
        mfem::Operator* op=nullptr;
        mfem::BilinearForm* form=nullptr;
        mfem::MixedBilinearForm* mixed=nullptr;
        mfem::Vector* load=nullptr;
        std::uint64_t revision=0;
        bool execute=true; // logical declarations survive compatible form fusion
        bool fused=false;
        std::shared_ptr<Native> diagnostic; // original term, compiled only if stepData needs it
    };
    // One owner releases the solver and borrowed audit handles before its
    // forms, coefficients and quadrature storage. Used for refresh and rollback.
    struct PreconditionerState {
        std::unique_ptr<AssemblyResult> storage;
        std::vector<std::unique_ptr<mfem::MatrixCoefficient>> matrix_coefficients;
        std::vector<std::unique_ptr<mfem::QuadratureSpace>> spaces;
        std::vector<std::unique_ptr<mfem::QuadratureFunction>> data;
        std::unique_ptr<mfem::BlockDiagonalPreconditioner> op;
        mfem::Operator* audit_approximate=nullptr;
        mfem::BilinearForm* audit_form=nullptr;
        std::string name;
        std::map<std::string,double> probe_metrics;
        bool dirty=true;
        int unique_diagonals=0,builds=0,hits=0,reuse_solves_remaining=0;
        double seconds=0.0;
        void clear() {
            audit_approximate=nullptr;audit_form=nullptr;name.clear();
            op.reset();storage.reset();data.clear();spaces.clear();matrix_coefficients.clear();
            dirty=true;
            reuse_solves_remaining=0;
        }
        ~PreconditionerState(){clear();}
    };
    struct EvaluationState {
        EvaluationVersions versions;
        std::map<std::pair<const VolumeQuadrature*,StateLevel>,mfem::Vector> evaluation_cache;
        std::set<std::pair<const VolumeQuadrature*,StateLevel>> valid_evaluations;
        std::map<std::string,mfem::Vector> external,accepted_sources;
        mfem::Vector prescribed,base,accepted,history,snapshot,scratch,invalid;
    };
    struct ReadGroup {
        int first = 0;
        mfem::Array<int> destinations, channels;
    };
    struct LocalBinding {
        LocalContribution spec;
        int row=-1;
        const VolumeQuadrature* test=nullptr;
        std::vector<const VolumeQuadrature*> inputs;
        std::vector<int> input_channels, source_indices;
        std::vector<ReadGroup> read_groups;
        mfem::Array<int> region_mask;
        bool region_restricted=false, direct_direction_view=false;
        int group=-1;
        const mfem::IntegrationRule* rule=nullptr;
    };
    struct LocalState {
        std::shared_ptr<const LocalResponse> base_response;
        std::unique_ptr<LocalLinearization> linearization;
        bool linearization_ready=false, direction_borrowed=false;
        std::uint64_t base_revision=0;
        mfem::Vector base_input,trial_input,accepted_input,direction,output,scratch,storage_history,step_storage_history;
    };
    struct Local {
        std::unique_ptr<const LocalBinding> binding;
        LocalState state;
    };
    struct StabilizedRow {
        int row=-1,dim=0;
        const mfem::IntegrationRule* rule=nullptr;
        const VolumeQuadrature* test=nullptr;
        std::vector<int> members;
        mfem::Vector derivative,streamline,source,value,flux,output,result;
    };
    struct LocalGroup {
        int row=-1;
        const VolumeQuadrature* test=nullptr;
        std::vector<int> members;
        mfem::Vector sum,result;
    };
    struct Structured {
        StructuredMassContribution spec;
        std::shared_ptr<AssemblyResult> storage;
        mfem::Operator* op=nullptr;
        std::vector<mfem::Operator*> region_mass;
        std::vector<int> indices;
        mfem::Array<int> offsets;
        mfem::Vector input,output;
    };
    struct CpuTiledPlan;
    Impl(EquationDefinition definition,FieldRegistry& registry,RuntimeContext& runtime,std::string assembly,
         std::shared_ptr<DiscretePlanCache> cache, std::string identity = "standalone");
    ~Impl();
    static std::unique_ptr<mfem::GridFunction> gridFunction(Field& field);
    std::string structureSignature()const;
    int size()const;
    int optionalIndex(const std::string& name)const;
    int index(const std::string& name)const;
    void declareChannels(const LocalContribution& spec);
    const VolumeQuadrature* basis(Field& field,const mfem::IntegrationRule& rule,
                                  const std::vector<TestChannel>& channels, bool boundary = false);
    Local compileLocal(LocalContribution spec,bool execution);
    void projectConstraints();
    void compileNative(Native& n);
    std::string nativeKey(const Native& n)const;
    void gather(mfem::Vector& result)const;
    void publish(const mfem::Vector& value);
    void compileStaticGroups();
    void refreshNative(bool time_only);
    void snapshotExternal();
    const mfem::Vector& readValues(const LocalBinding& binding,int c,const mfem::Vector& state);
    void ownDirection(Local& local);
    void packChannels(Local& local,const mfem::Vector& state,mfem::Vector& input,bool direction);
    void pack(Local& local,const mfem::Vector& state,mfem::Vector& input,bool direction=false);
    void evaluate(Local& l,const mfem::Vector& state,EvaluationPoint point,mfem::Vector& result,bool integrate=true,bool apply_storage=true);
    void localDirection(Local& l);
    void compileStabilizations();
    void stabilizationOutput(StabilizedRow&,bool);
    void applyStabilizations(mfem::Vector&,bool);
    std::vector<mfem::DenseMatrix> stabilizationElementMatrices(StabilizedRow&,int);
    std::vector<mfem::DenseMatrix> localElementMatrices(Local&,int);
    void restrictRegion(Local& l)const;
    void accumulateLocal(Local& l,int member);
    void integrateLocalGroups(mfem::Vector& value);
    std::string nonfiniteLocation(const Local&, EvaluationPoint) const;
    void observeResponses(const mfem::Vector&, bool functionals_only = false);
    void observeBalances(const mfem::Vector&);
    void gauges(const mfem::Vector& state,mfem::Vector& result)const;
    void compileCpuTiledPlan();
    void invalidateCpuTiledTangents();
    void applyCpuTiledAction(const mfem::Vector& direction,mfem::Vector& value);
    bool residual(const mfem::Vector& state,EvaluationPoint point,mfem::Vector& value);
    void action(const mfem::Vector& direction,mfem::Vector& value);
    void applyStructured(const mfem::Vector& state,mfem::Vector& value);
    std::string identity_;
    std::map<std::string,long long> calls_;
    double construction_seconds_=0;
    std::string structure_signature_;
    std::string invalid_reason_;
    EquationDefinition definition_;FieldRegistry& registry_;RuntimeContext& runtime_;
    std::vector<Field*> fields_;BlockLayout layout_;std::string assembly_;SolverConfig solver_;
    int nonlinear_pc_reuse_solves_=1;
    std::vector<Native> native_;
    std::vector<Structured> structured_;
    std::map<std::pair<mfem::FiniteElementSpace*,const mfem::IntegrationRule*>,
             std::shared_ptr<const H1QuadratureData>> h1_data_;
    const bool grouped_pack_=!std::getenv("NEXUS_DISABLE_GROUPED_PACK");
    using BasisKey=std::tuple<Field*,const mfem::IntegrationRule*,std::vector<std::pair<int,int>>,bool>;
    std::map<BasisKey,std::unique_ptr<VolumeQuadrature>> bases_;
    std::map<std::tuple<Field*,const mfem::IntegrationRule*,StateLevel,bool>,std::vector<TestChannel>> input_demands_;
    std::map<std::pair<mfem::FiniteElementSpace*,const mfem::IntegrationRule*>,bool> gradient_demands_;
    const bool demand_channels_=!std::getenv("NEXUS_DISABLE_DEMAND_CHANNELS");
    const bool direction_views_=!std::getenv("NEXUS_DISABLE_DIRECTION_VIEWS");
    EvaluationState state_;
    std::vector<Local> local_;std::map<std::string,Local> metrics_;
    std::vector<LocalGroup> local_groups_;
    std::vector<StabilizedRow> stabilized_;
    mfem::Array<int> essential_;double time_scale_=0.0;
    double time_=0.0;
    struct Gauge {int field;mfem::Vector constant,weights;};std::vector<Gauge> gauges_;
    std::unique_ptr<ActionOperator> affine_operator_;
    std::unique_ptr<mfem::SparseMatrix> assembled_tangent_;
    std::unique_ptr<ActionOperator> assembled_action_;
    PreconditionerState pc_;
    std::map<std::string,double> accepted_metrics_;
    std::map<std::string,std::vector<Native>> observable_weights_;
    bool rollback_requires_base_=false;
    bool accepted_reads_=false,snapshot_reads_=false,diagnostic_probes_=false;
    double assembly_seconds_=0.0;
    std::shared_ptr<DiscretePlanCache> cache_;
    std::unique_ptr<CpuTiledPlan> cpu_tiled_;
};
} // namespace Nexus
