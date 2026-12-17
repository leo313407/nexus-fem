#include "nexus/equation/equation_lifecycle.hpp"
#include "discrete_plan_impl.hpp"

namespace Nexus {
std::unique_ptr<mfem::GridFunction> DiscretePlan::Impl::gridFunction(Field &field) {
    if (field.isParallel())
        return std::make_unique<mfem::ParGridFunction>(&field.parSpace());
    return std::make_unique<mfem::GridFunction>(&field.space());
}

void DiscretePlan::Impl::projectConstraints() {
    if (definition_.essential.empty())
        return;
    std::vector<int> essential;
    state_.prescribed.SetSize(size());
    state_.prescribed.UseDevice(true);
    state_.prescribed = 0.0;
    std::map<std::string, mfem::Array<int>> occupied;
    for (const auto &condition : definition_.essential) {
        const int i = index(condition.field);
        auto &field = *fields_[i];
        auto marker = boundaryMarker(*field.space().GetMesh(), condition.attributes);
        auto &used = occupied[condition.field];
        if (!used.Size()) {
            used.SetSize(marker.Size());
            used = 0;
        }
        for (int a = 0; a < marker.Size(); ++a) {
            if (used[a] && marker[a])
                throw std::runtime_error("Overlapping essential boundary for " + condition.field);
            used[a] |= marker[a];
        }
        auto gf = gridFunction(field);
        *gf = 0.0;
        if (condition.normal) {
            if (!condition.vector_value)
                throw std::runtime_error("Normal boundary requires a vector value");
            mfem::VectorFunctionCoefficient value(field.space().GetMesh()->SpaceDimension(),
                                                  condition.vector_value);
            gf->ProjectBdrCoefficientNormal(value, marker);
        } else if (condition.coefficient) {
            gf->ProjectBdrCoefficient(*condition.coefficient, marker);
        } else if (condition.scalar_value) {
            mfem::FunctionCoefficient value(condition.scalar_value);
            gf->ProjectBdrCoefficient(value, marker);
        } else {
            mfem::ConstantCoefficient value(condition.value);
            gf->ProjectBdrCoefficient(value, marker);
        }
        mfem::Array<int> dofs;
        field.space().GetEssentialTrueDofs(marker, dofs);
        mfem::Vector boundary;
        gf->GetTrueDofs(boundary);
        auto p = block(state_.prescribed, layout_, i);
        mfem::Vector selected;
        boundary.GetSubVector(dofs, selected);
        p.SetSubVector(dofs, selected);
        p.SyncAliasMemory(state_.prescribed);
        for (int d : dofs)
            essential.push_back(layout_.algebraOffsets()[i] + d);
    }
    // Distinct boundary attributes can meet at one vertex/edge.
    std::sort(essential.begin(),essential.end());
    essential.erase(std::unique(essential.begin(),essential.end()),essential.end());
    essential_.SetSize(essential.size());
    std::copy(essential.begin(), essential.end(), essential_.HostWrite());
    essential_.GetMemory().UseDevice(true);
    state_.prescribed.UseDevice(true);
}

void DiscretePlan::Impl::gather(mfem::Vector &result) const {
    result.SetSize(size());
    result.UseDevice(true);
    for (int i = 0; i < layout_.blocks(); ++i) {
        auto b = block(result, layout_, i);
        if (layout_.localAlgebra())
            b = fields_[i]->solution();
        else
            fields_[i]->solution().GetTrueDofs(b);
        b.SyncAliasMemory(result);
    }
}

void DiscretePlan::Impl::publish(const mfem::Vector &value) {
    if(definition_.lifecycle)definition_.lifecycle->invalidateObservations();
    for (int i = 0; i < layout_.blocks(); ++i) {
        auto b = block(value, layout_, i);
        if (layout_.localAlgebra())
            fields_[i]->solution() = b;
        else
            fields_[i]->solution().SetFromTrueDofs(b);
    }
}

void DiscretePlan::Impl::refreshNative(bool time_only) {
    // A region-local coefficient can change on only one rank. Native FE
    // form construction may communicate, so all ranks must make the same
    // refresh decision. Batch the flags into one collective per boundary.
    std::vector<int> changed(native_.size(), 0);
    for (std::size_t i = 0; i < native_.size(); ++i) {
        const auto &n = native_[i];
        const bool revision_changed = !n.spec.revision || n.revision != n.spec.revision();
        changed[i] = time_only ? n.spec.time_dependent && revision_changed
                               : !n.storage || (n.spec.refresh_on_snapshot && revision_changed);
    }
    if (runtime_.size() > 1 && !changed.empty())
        MPI_Allreduce(MPI_IN_PLACE, changed.data(), static_cast<int>(changed.size()), MPI_INT,
                      MPI_MAX, runtime_.communicator());
    for (std::size_t i = 0; i < native_.size(); ++i)
        if (changed[i])
            compileNative(native_[i]);
}

void DiscretePlan::Impl::snapshotExternal() {
    ++calls_["snapshot"];
    PerformanceContext context(identity_);
    PerformanceScope profile("snapshot");
    ++state_.versions.snapshot;
    if (definition_.prepare_coefficients)
        definition_.prepare_coefficients(time_);
    projectConstraints();
    compileStaticGroups();
    refreshNative(false);
    if (snapshot_reads_)
        gather(state_.snapshot);
    std::set<std::string> external, accepted;
    for (const auto &n : native_)
        if (!n.spec.trial_field.empty() && n.column < 0) {
            if(n.spec.trial_state==StateLevel::Accepted)accepted.insert(n.spec.trial_field);
            else external.insert(n.spec.trial_field);
        }
    auto collect = [&](const Local &l) {
        for (const auto &r : l.binding->spec.reads) {
            if (r.level == StateLevel::Accepted)
                accepted.insert(r.field);
            else if (optionalIndex(r.field) < 0)
                external.insert(r.field);
        }
    };
    for (const auto &l : local_)
        collect(l);
    for (const auto &m : metrics_)
        collect(m.second);
    for (const auto &name : external) {
        ++calls_["external_extract"];
        registry_.get(name).solution().GetTrueDofs(state_.external[name]);
    }
    for (const auto &name : accepted) {
        ++calls_["accepted_extract"];
        state_.accepted_sources[name] = registry_.get(name).acceptedTrueDofs();
    }
}

DiscretePlan::DiscretePlan(EquationDefinition d, FieldRegistry &f, RuntimeContext &r, std::string a,
                           std::shared_ptr<DiscretePlanCache> cache, std::string identity) {
    PerformanceContext context(identity);
    PerformanceScope profile("construction");
    const auto start = std::chrono::steady_clock::now();
    impl_ = std::make_unique<Impl>(std::move(d), f, r, std::move(a), std::move(cache), identity);
    impl_->identity_ = std::move(identity);
    impl_->construction_seconds_ =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    impl_->calls_["construction"] = 1;
}
std::unique_ptr<StateSnapshot> DiscretePlan::checkpointState() {
    PerformanceContext context(impl_->identity_);
    PerformanceScope measured("transaction.capture");
    auto tx = std::make_unique<StateTransaction>();
    auto &p = *impl_;
    const auto accepted = p.state_.accepted, history = p.state_.history,
               snapshot = p.state_.snapshot, base = p.state_.base, prescribed = p.state_.prescribed;
    std::vector<mfem::Vector> storage_history,step_storage_history;for(const auto& l:p.local_){storage_history.push_back(l.state.storage_history);step_storage_history.push_back(l.state.step_storage_history);}
    const auto metrics = p.accepted_metrics_;
    const auto external = p.state_.external, sources = p.state_.accepted_sources;
    const auto versions = p.state_.versions;
    const double time = p.time_, scale = p.time_scale_;
    tx->add("plan", stateSnapshot([this, accepted, history, snapshot, base, prescribed, metrics,
                                   external, sources, versions, time, scale, storage_history, step_storage_history] {
                auto &p = *impl_;
                for(std::size_t i=0;i<p.local_.size();++i){p.local_[i].state.storage_history=storage_history[i];p.local_[i].state.step_storage_history=step_storage_history[i];}
                p.state_.accepted = accepted;
                p.state_.history = history;
                p.state_.snapshot = snapshot;
                p.state_.base = base;
                p.state_.prescribed = prescribed;
                p.accepted_metrics_ = metrics;
                p.state_.external = external;
                p.state_.accepted_sources = sources;
                p.state_.versions = versions;
                ++p.state_.versions.rollback_epoch;
                p.time_scale_ = scale;
                setTime(time);
                p.pc_.dirty = true;
                p.rollback_requires_base_ = true;
                p.state_.valid_evaluations.clear();
                // Rollback invalidates owners AND every borrowed view. Failure output
                // may inspect the plan before the next snapshot recompiles its forms.
                p.pc_.clear();
                p.cache_ = std::make_shared<DiscretePlanCache>();
                for (auto &n : p.native_) {
                    n.op = nullptr;
                    n.form = nullptr;
                    n.mixed = nullptr;
                    n.load = nullptr;
                    n.execute = true;
                    n.fused = false;
                    n.diagnostic.reset();
                    n.storage.reset();
                }
                p.assembled_tangent_.reset();
                p.assembled_action_.reset();
                p.invalidateCpuTiledTangents();
                for (auto &l : p.local_) {
                    l.state.base_response.reset();
                    l.state.linearization.reset();
                    l.state.linearization_ready = false;
                }
            }));
    if (p.definition_.checkpoint_state)
        tx->add("physical", p.definition_.checkpoint_state());
    std::set<ScalarMaterialResponse *> materials;
    auto capture_materials = [&](const LocalContribution &c) {
        for (const auto &use : c.materials)
            if (materials.insert(use.material.get()).second) {
                auto m = use.material;
                auto data = m->checkpoint();
                tx->add(use.name, stateSnapshot([m, data] { m->replace(data); }));
            }
    };
    for (const auto &c : p.definition_.local_contributions)
        capture_materials(c);
    for (const auto &metric : p.definition_.accepted_metrics)
        capture_materials(metric.second);
    std::set<std::string> outputs;
    for(const auto& item:p.definition_.accepted_metrics)
        if(!item.second.output_field.empty() && outputs.insert(item.second.output_field).second)
            tx->add("derived."+item.second.output_field,p.registry_.get(item.second.output_field).checkpointState());
    return tx;
}
DiscretePlan::~DiscretePlan() = default;
const std::string &DiscretePlan::identity() const { return impl_->identity_; }
const BlockLayout &DiscretePlan::layout() const { return impl_->layout_; }
std::vector<Field *> DiscretePlan::fields() const { return impl_->fields_; }
const mfem::Array<int> &DiscretePlan::essential() const { return impl_->essential_; }
const mfem::Vector &DiscretePlan::prescribed() const {
    if (impl_->state_.prescribed.Size() != impl_->size()) {
        impl_->state_.prescribed.SetSize(impl_->size());
        impl_->state_.prescribed.UseDevice(true);
        impl_->state_.prescribed = 0.0;
    }
    return impl_->state_.prescribed;
}
void DiscretePlan::gather(mfem::Vector &x) const { impl_->gather(x); }
void DiscretePlan::publish(const mfem::Vector &x) { impl_->publish(x); }
void DiscretePlan::snapshotExternal() {
    if (!impl_->runtime_.allTrue(impl_->structureSignature() == impl_->structure_signature_))
        recompile();
    impl_->snapshotExternal();
}
void DiscretePlan::recompile() {
    const std::string measurement_identity = impl_->identity_;
    PerformanceContext context(measurement_identity);
    PerformanceScope profile("recompile");
    ++impl_->calls_["recompile"];
    auto &p = *impl_;
    BlockLayout next(bindFields(p.definition_, p.registry_), p.definition_.local_algebra);
    bool same = next.algebraOffsets().Size() == p.layout_.algebraOffsets().Size();
    if (same)
        for (int i = 0; i < next.algebraOffsets().Size(); ++i)
            same = same && next.algebraOffsets()[i] == p.layout_.algebraOffsets()[i];
    if (!same)
        throw std::runtime_error("Equation DOF layout changed; rebuild the solve group and "
                                 "transfer its accepted/history states explicitly");
    if(hasLocalStorage() && localStorageReady())throw std::runtime_error("Local BDF1 storage requires fixed quadrature; explicitly transfer response history before changing field/mesh structure");
    // A structural change must not borrow forms tied to an earlier space owner.
    auto rebuilt = std::make_unique<Impl>(p.definition_, p.registry_, p.runtime_, p.assembly_,
                                          std::make_shared<DiscretePlanCache>(), p.identity_);
    rebuilt->identity_ = p.identity_;
    for (const auto &count : p.calls_)
        rebuilt->calls_[count.first] += count.second;
    rebuilt->construction_seconds_ = p.construction_seconds_;
    rebuilt->assembly_seconds_ += p.assembly_seconds_;
    rebuilt->pc_.seconds += p.pc_.seconds;
    rebuilt->pc_.builds += p.pc_.builds;
    rebuilt->pc_.hits += p.pc_.hits;
    rebuilt->rollback_requires_base_ = p.rollback_requires_base_;
    rebuilt->solver_ = p.solver_;
    rebuilt->nonlinear_pc_reuse_solves_ = p.nonlinear_pc_reuse_solves_;
    rebuilt->diagnostic_probes_ = p.diagnostic_probes_;
    rebuilt->state_.accepted = p.state_.accepted;
    rebuilt->state_.history = p.state_.history;
    rebuilt->time_scale_ = p.time_scale_;
    rebuilt->state_.versions = p.state_.versions;
    ++rebuilt->state_.versions.structure;
    const double time = p.time_;
    impl_ = std::move(rebuilt);
    setTime(time);
}
const EvaluationVersions &DiscretePlan::versions() const { return impl_->state_.versions; }
void DiscretePlan::restoreAcceptedVersion(std::uint64_t revision) {
    impl_->state_.versions.accepted = revision;
    ++impl_->state_.versions.rollback_epoch;
}

double DiscretePlan::compilationSeconds() const {
    return impl_->assembly_seconds_ + impl_->pc_.seconds;
}
void DiscretePlan::setDiagnosticProbes(bool enabled) { impl_->diagnostic_probes_ = enabled; }
void DiscretePlan::setSolverOptions(const SolverConfig &s) { impl_->solver_ = s; }
void DiscretePlan::setNonlinearPreconditionerReuseSolves(int count) {
    if (count < 1) throw std::runtime_error("preconditioner_reuse_solves must be >= 1");
    impl_->nonlinear_pc_reuse_solves_ = count;
    if (impl_->pc_.reuse_solves_remaining > count - 1) {
        impl_->pc_.reuse_solves_remaining = count - 1;
    }
}
bool DiscretePlan::residual(const mfem::Vector &x, EvaluationPoint p, mfem::Vector &y) {
    const bool ok = impl_->residual(x, p, y);
    if (ok && p == EvaluationPoint::NewtonBase)
        impl_->rollback_requires_base_ = false;
    return ok;
}
void DiscretePlan::analyticAction(const mfem::Vector &x, mfem::Vector &y) const {
    if (impl_->rollback_requires_base_)
        throw std::runtime_error("Restored plan requires a fresh Newton base before JVP");
    ++impl_->calls_["jvp"];
    PerformanceContext context(impl_->identity_);
    PerformanceScope measured("jvp");
    impl_->action(x, y);
}
mfem::Operator &DiscretePlan::affineOperator() {
    for (const auto &n : impl_->native_)
        if (!n.storage)
            throw std::runtime_error("Restored/deferred affine operator requires snapshotExternal");
    return *impl_->affine_operator_;
}
void DiscretePlan::affineRhs(mfem::Vector &rhs) {
    ++impl_->calls_["rhs"];
    PerformanceContext context(impl_->identity_);
    PerformanceScope measured("rhs");
    auto &p = *impl_;
    for (const auto &n : p.native_)
        if (!n.storage)
            throw std::runtime_error(
                "Deferred equation requires snapshotExternal before RHS evaluation");
    if(!p.local_.empty()) {
        // Stabilization also acts on frozen sources and affine offsets. Use
        // precisely the same complete residual for the affine right-hand side.
        mfem::Vector zero(p.size());zero.UseDevice(true);zero=0.;
        if(!p.residual(zero,EvaluationPoint::NewtonBase,rhs))
            throw std::runtime_error("Invalid affine local source: "+p.invalid_reason_);
        rhs*=-1.;p.rollback_requires_base_=false;return;
    }
    rhs.SetSize(p.size());
    rhs.UseDevice(true);
    rhs = 0.0;
    for (auto &n : p.native_) {
        auto out = block(rhs, p.layout_, n.row);
        if (n.load)
            out.Add(n.spec.scale, *n.load);
        else if (n.column < 0 || (n.spec.time_derivative && p.time_scale_ != 0.0)) {
            mfem::Vector input;
            if (n.column < 0)
                input = (n.spec.trial_state==StateLevel::Accepted?p.state_.accepted_sources:p.state_.external).at(n.spec.trial_field);
            else {
                auto view = block(p.state_.history, p.layout_, n.column);
                input = view;
            }
            p.state_.scratch.SetSize(n.op->Height());
            p.state_.scratch.UseDevice(true);
            n.op->Mult(input, p.state_.scratch);
            out.Add(n.spec.scale * (n.column < 0 ? -1.0 : 1.0), p.state_.scratch);
        }
        out.SyncAliasMemory(rhs);
    }
    p.rollback_requires_base_ = false;
}
TransientStepData DiscretePlan::stepData(const mfem::Vector &old_state, const mfem::Vector &state,
                                         double dt) const {
    for (const auto &n : impl_->native_)
        if (!n.storage)
            throw std::runtime_error("Restored/deferred step data requires snapshotExternal");
    auto &p = *impl_;
    TransientStepData data;
    data.dt_ = dt;
    data.old_solution_ = old_state;
    data.solution_ = state;
    data.essential_dofs_ = p.essential_;
    if (p.time_scale_ != 0.0) {
        if (p.state_.history.Size() != state.Size())
            throw std::runtime_error("Step derivative history layout mismatch");
        data.has_time_derivative_ = true;
        data.time_derivative_ = state;
        data.time_derivative_ *= p.time_scale_;
        data.time_derivative_ -= p.state_.history;
    }
    for (int i = 0; i < p.layout_.blocks(); ++i)
        data.field_ranges_[p.layout_.fieldNames()[i]] = {p.layout_.algebraOffsets()[i],
                                                         p.layout_.algebraOffsets()[i + 1]};
    for (const auto &term : p.definition_.local_contributions) {
        data.unrepresented_fields_.insert(term.test_field);
    }
    for (const auto &term : p.definition_.structured_contributions)
        data.unrepresented_fields_.insert(term.fields.begin(), term.fields.end());
    for (const auto &term : p.native_)
        if (term.spec.diagnostic_group.empty())
            data.unrepresented_fields_.insert(term.spec.test_field);
    std::map<std::string, std::vector<int>> grouped;
    for (int i = 0; i < static_cast<int>(p.native_.size()); ++i) {
        const auto &n = p.native_[i];
        if (n.spec.diagnostic_group.empty())
            continue;
        if (n.load) {
            data.load_rows_[n.spec.diagnostic_group].insert(n.spec.test_field);
            auto &load = data.loads_[n.spec.diagnostic_group];
            if (load.Size() == 0) {
                load.SetSize(p.size());
                load.UseDevice(true);
                load = 0.0;
            }
            auto out = block(load, p.layout_, n.row);
            out.Add(n.spec.scale, *n.load);
            out.SyncAliasMemory(load);
        } else {
            grouped[n.spec.diagnostic_group].push_back(i);
            data.operator_rows_[n.spec.diagnostic_group].insert(n.spec.test_field);
            data.operator_fields_[n.spec.diagnostic_group].insert(n.spec.trial_field);
        }
    }
    for (const auto &g : grouped) {
        std::vector<Impl::Native> terms;
        for (int i : g.second) {
            auto &n = p.native_[i];
            if (n.fused && !n.diagnostic) {
                n.diagnostic = std::make_shared<Impl::Native>();
                auto &term = *n.diagnostic;
                term.spec = n.spec;
                term.row = n.row;
                term.column = n.column;
                const bool dirty = p.pc_.dirty;
                p.compileNative(term);
                p.pc_.dirty = dirty;
                ++p.calls_["native_diagnostic_builds"];
            }
            terms.push_back(n.diagnostic ? *n.diagnostic : n);
        }
        // Keep original operators and their AssemblyResult owners alive. A
        // fused execution form must never stand in for an individual diagnostic.
        mfem::Array<int> offsets(p.layout_.algebraOffsets());
        const int size = p.size();
        auto op = std::make_shared<ActionOperator>(
            size,
            [terms = std::move(terms), offsets = std::move(offsets), size](const auto &x, auto &y) {
                y.SetSize(size);
                y.UseDevice(true);
                y = 0.0;
                for (const auto &n : terms) {
                    if (n.column < 0)
                        throw std::runtime_error("Step decomposition requires owned trial fields");
                    auto in = block(x, offsets, n.column);
                    mfem::Vector value(n.op->Height());
                    value.UseDevice(true);
                    n.op->Mult(in, value);
                    auto out = block(y, offsets, n.row);
                    out.Add(n.spec.scale, value);
                    out.SyncAliasMemory(y);
                }
            });
        data.residual_operators_[g.first] = op.get();
        data.owned_operators_.push_back(std::move(op));
    }
    return data;
}
void DiscretePlan::setTime(double time) {
    ++impl_->calls_["time_refresh"];
    PerformanceContext context(impl_->identity_);
    PerformanceScope measured("time_refresh");
    impl_->time_ = time;
    for (auto &n : impl_->native_) {
        if (n.spec.coefficient)
            n.spec.coefficient->SetTime(time);
        if (n.spec.vector_coefficient)
            n.spec.vector_coefficient->SetTime(time);
        if (n.spec.matrix_coefficient)
            n.spec.matrix_coefficient->SetTime(time);
    }
    impl_->refreshNative(true);
}
void DiscretePlan::setTimeDerivative(double scale, const mfem::Vector &history) {
    if (history.Size() != impl_->size())
        throw std::runtime_error("Time history layout mismatch");
    if (std::abs(impl_->time_scale_ - scale) >
        64 * std::numeric_limits<double>::epsilon() *
            std::max({1.0, std::abs(scale), std::abs(impl_->time_scale_)}))
        impl_->pc_.dirty = true;
    if (impl_->time_scale_ != scale)
        impl_->invalidateCpuTiledTangents();
    impl_->time_scale_ = scale;
    impl_->state_.history = history;
}

bool DiscretePlan::hasLocalStorage()const {
    return std::any_of(impl_->local_.begin(),impl_->local_.end(),[](const auto& l){return l.binding->spec.time_derivative;});
}
bool DiscretePlan::localStorageReady()const {
    for(const auto& l:impl_->local_)if(l.binding->spec.time_derivative&&l.state.storage_history.Size()!=l.binding->test->points())return false;
    return true;
}
void DiscretePlan::beginLocalStorageStep() {
    if(!localStorageReady())throw std::runtime_error("Local storage history not initialized before a step");
    for(auto& l:impl_->local_)if(l.binding->spec.time_derivative)l.state.step_storage_history=l.state.storage_history;
}
void DiscretePlan::commitLocalStorage() {
    auto& p=*impl_;if(!hasLocalStorage())return;
    const auto snapshot=p.state_.snapshot;const auto external=p.state_.external;
    StateTransaction restore(true);restore.add("views",stateSnapshot([&]{p.state_.snapshot=snapshot;p.state_.external=external;p.state_.valid_evaluations.clear();}));
    mfem::Vector state;p.gather(state);p.state_.snapshot=state;
    for(auto& x:p.state_.external)p.registry_.get(x.first).solution().GetTrueDofs(x.second);
    p.state_.valid_evaluations.clear();
    // Capture all responses before replacing any history. An exception leaves
    // the whole previous accepted response plane intact.
    std::vector<std::pair<int,mfem::Vector>> values;
    for(int i=0;i<static_cast<int>(p.local_.size());++i) {
        auto& l=p.local_[i];if(!l.binding->spec.time_derivative)continue;
        p.evaluate(l,state,EvaluationPoint::Accepted,l.state.scratch,false,false);
        const auto* data=l.state.output.HostRead();bool valid=true;
        for(int j=0;j<l.state.output.Size();++j)valid=valid&&std::isfinite(data[j]);
        if(!p.runtime_.allTrue(valid)){restore.restore();throw std::runtime_error("Invalid accepted storage response: "+l.binding->spec.name);}
        values.emplace_back(i,l.state.output);
    }
    restore.restore();for(auto& value:values)p.local_[value.first].state.storage_history=std::move(value.second);
}
void DiscretePlan::saveLocalStorage(const std::filesystem::path& directory)const {
    if(!hasLocalStorage())return;
    if(!localStorageReady())throw std::runtime_error("Cannot checkpoint uninitialized local storage");
    std::ofstream out(directory/"local_storage.txt");out<<"NEXUS_LOCAL_STORAGE_V1\n";
    int count=0;for(const auto& l:impl_->local_)if(l.binding->spec.time_derivative)++count;
    out<<count<<'\n';int i=0;
    for(const auto& l:impl_->local_)if(l.binding->spec.time_derivative) {
        out<<std::quoted(l.binding->spec.name)<<' '<<l.state.storage_history.Size()<<'\n';
        saveVectorState(directory/("local_storage_"+std::to_string(i)+".vec"),l.state.storage_history);
        saveVectorState(directory/("step_storage_"+std::to_string(i++)+".vec"),l.state.step_storage_history);
    }
    if(!out)throw std::runtime_error("Cannot save local storage metadata");
}
void DiscretePlan::loadLocalStorage(const std::filesystem::path& directory) {
    if(!hasLocalStorage())return;
    std::ifstream in(directory/"local_storage.txt");std::string version;int count=0;in>>version>>count;
    if(!in||version!="NEXUS_LOCAL_STORAGE_V1")throw std::runtime_error("Invalid local storage checkpoint version");
    std::vector<std::pair<int,mfem::Vector>> data,active;int j=0;
    for(int i=0;i<static_cast<int>(impl_->local_.size());++i) {
        const auto& l=impl_->local_[i];if(!l.binding->spec.time_derivative)continue;
        std::string name;int size;in>>std::quoted(name)>>size;
        if(!in||name!=l.binding->spec.name||size!=l.binding->test->points())throw std::runtime_error("Local storage checkpoint layout/identity mismatch");
        data.emplace_back(i,loadVectorState(directory/("local_storage_"+std::to_string(j)+".vec"),size));
        active.emplace_back(i,loadVectorState(directory/("step_storage_"+std::to_string(j++)+".vec"),size));
    }
    if(j!=count)throw std::runtime_error("Local storage checkpoint count mismatch");
    for(auto& value:data)impl_->local_[value.first].state.storage_history=std::move(value.second);
    for(auto& value:active)impl_->local_[value.first].state.step_storage_history=std::move(value.second);
}
bool DiscretePlan::steadyResidual(mfem::Vector& residual) {
    auto& p=*impl_;const double scale=p.time_scale_;p.time_scale_=0.;
    StateTransaction restore(true);restore.add("time_scale",stateSnapshot([&]{p.time_scale_=scale;}));
    snapshotExternal();mfem::Vector state;gather(state);
    const bool valid=this->residual(state,EvaluationPoint::Trial,residual);restore.restore();return valid;
}

void DiscretePlan::accept(const mfem::Vector &state, bool notify) {
    ++impl_->calls_["observation"];
    PerformanceContext context(impl_->identity_);
    PerformanceScope measured("observation");
    impl_->state_.valid_evaluations.clear();
    if (notify)
        ++impl_->state_.versions.accepted;
    if (impl_->accepted_reads_)
        impl_->state_.accepted = state;
    if (notify)
        for (int i = 0; i < static_cast<int>(impl_->fields_.size()); ++i) {
            auto values = block(state, impl_->layout_, i);
            impl_->fields_[i]->acceptTrueDofs(values);
        }
    for (auto &source : impl_->state_.accepted_sources)
        source.second = impl_->registry_.get(source.first).acceptedTrueDofs();
    impl_->observeResponses(state);
    for (const auto &observable : impl_->observable_weights_) {
        double value = 0.;
        for (const auto &weight : observable.second) {
            auto values = block(state, impl_->layout_, weight.row);
            value += weight.spec.scale * (*weight.load * values);
        }
        impl_->accepted_metrics_[observable.first] =
            impl_->layout_.parallel() ? impl_->runtime_.sum(value) : value;
    }
    auto observe = [&](const std::function<void()> &callback) {
        bool ok = true;
        std::string message;
        try {
            callback();
        } catch (const std::exception &e) {
            ok = false;
            message = e.what();
        }
        if (!impl_->runtime_.allTrue(ok))
            throw std::runtime_error("Accepted observer failed collectively: " + message);
    };
    if (notify && impl_->definition_.observe_accepted)
        observe([&] { impl_->definition_.observe_accepted(impl_->time_, impl_->registry_); });
    if (notify && impl_->definition_.observe_values)
        observe([&] { impl_->definition_.observe_values(impl_->time_, impl_->accepted_metrics_); });
}
void DiscretePlan::writeDiagnostics(const std::filesystem::path &path) const {
    ++impl_->calls_["output_observation"];
    PerformanceContext context(impl_->identity_);
    PerformanceScope measured("output_observation");
    mfem::Vector state;
    impl_->gather(state);
    impl_->observeResponses(state, true);
    if (impl_->definition_.write_diagnostics)
        impl_->definition_.write_diagnostics(path);
}
const std::map<std::string, double> &DiscretePlan::acceptedMetrics() const {
    return impl_->accepted_metrics_;
}
const std::string &DiscretePlan::preconditionerName() const { return impl_->pc_.name; }
std::shared_ptr<DiscretePlanCache> DiscretePlan::cache() const { return impl_->cache_; }
bool DiscretePlan::requiresOuterIteration() const {
    for (const auto &l : impl_->local_)
        for (const auto &r : l.binding->spec.reads)
            if (impl_->optionalIndex(r.field) < 0 ||
                (r.level == StateLevel::Snapshot && r.refresh == "per_iteration"))
                return true;
    for (const auto &n : impl_->native_)
        if (!n.spec.trial_field.empty() && n.column < 0)
            return true;
    return false;
}
std::vector<EquationDependency> DiscretePlan::dependencies() const {
    std::vector<EquationDependency> out;
    for (const auto &l : impl_->local_) {
        if (!l.binding->spec.nonlinear_pairs.empty()) {
            for (auto pair : l.binding->spec.nonlinear_pairs) {
                const auto &first = l.binding->spec.reads.at(pair.first);
                const auto &second = l.binding->spec.reads.at(pair.second);
                if (first.level == StateLevel::Current && second.level == StateLevel::Current &&
                    impl_->optionalIndex(first.field) >= 0 &&
                    impl_->optionalIndex(second.field) >= 0)
                    out.push_back({l.binding->spec.name, first.field, true, false});
            }
        } else
            for (const auto &r : l.binding->spec.reads)
                out.push_back({l.binding->spec.name, r.field, !l.binding->spec.affine,
                               r.level != StateLevel::Current});
    }
    return out;
}
std::map<std::string, double> DiscretePlan::diagnostics() const {
    PerformanceContext context(impl_->identity_);
    PerformanceScope measured("diagnostics.evaluate");
    mfem::Vector state;
    impl_->gather(state);
    impl_->observeResponses(state,true);
    auto result = impl_->definition_.diagnostics ? impl_->definition_.diagnostics(impl_->registry_)
                                                 : std::map<std::string, double>{};
    result.insert(impl_->pc_.probe_metrics.begin(), impl_->pc_.probe_metrics.end());
    result.insert(impl_->definition_.constant_metrics.begin(),
                  impl_->definition_.constant_metrics.end());
    result.insert(impl_->accepted_metrics_.begin(), impl_->accepted_metrics_.end());
    result["state_structure_version"] = impl_->state_.versions.structure;
    result["state_snapshot_version"] = impl_->state_.versions.snapshot;
    result["state_accepted_version"] = impl_->state_.versions.accepted;
    result["state_newton_base_version"] = impl_->state_.versions.newton_base;
    result["state_trial_version"] = impl_->state_.versions.trial;
    result["state_rollback_epoch"] = impl_->state_.versions.rollback_epoch;
    result["compiled_contributions"] = impl_->native_.size() + impl_->local_.size();
    result["compiled_contributions"] += impl_->structured_.size();
    result["local_execution_groups"] = impl_->local_groups_.size();
    result["quadrature_view_count"] = impl_->bases_.size();
    result["h1_gradient_entries"] = 0;
    for (const auto &data : impl_->h1_data_)
        if (data.second)
            result["h1_gradient_entries"] += data.second->gradient().Size();
    result["compiled_input_channels"] = 0;
    for (const auto &demand : impl_->input_demands_)
        result["compiled_input_channels"] += demand.second.size();
    result["local_combined_groups"] = 0;
    result["local_combined_contributions"] = 0;
    for (const auto &group : impl_->local_groups_)
        if (group.members.size() > 1) {
            result["local_combined_groups"] += 1;
            result["local_combined_contributions"] += group.members.size();
        }
    if (impl_->definition_.repeated_diagonal) {
        std::set<mfem::Vector *> loads;
        for (const auto &n : impl_->native_)
            if (n.load)
                loads.insert(n.load);
        result["assembly_unique_group_loads"] = loads.size();
        result["assembly_unique_group_diagonals"] = impl_->pc_.unique_diagonals;
        result["assembly_material_mass_operators"] =
            impl_->structured_.empty() ? 0 : impl_->structured_.front().spec.regions;
    }
    result["assembly_batched_groups"] =
        impl_->structured_.empty() ? 0 : impl_->structured_.front().indices.size();
    if (!impl_->structured_.empty()) {
        result["group_mixing_sparse"] = 1.0;
        result["production_rank_one"] = 0.0;
        result["group_mixing_fp32"] = 0.0;
        for (const auto &s : impl_->structured_) {
            if (!s.spec.left.empty())
                result["production_rank_one"] = 1.0;
            if (s.spec.fp32)
                result["group_mixing_fp32"] = 1.0;
        }
    }
    result["operator_cache_enabled"] = impl_->definition_.reuse_preconditioner ? 1.0 : 0.0;
    result["operator_cache_builds"] = impl_->pc_.builds;
    result["operator_cache_hits"] = impl_->pc_.hits;
    result["plan_construction_host_seconds"] = impl_->construction_seconds_;
    result["plan_profiled"] = Performance::enabled() ? 1 : 0;
    for (const auto &count : impl_->calls_)
        result["plan_calls_" + count.first] = count.second;
    result["compiled_assembly_seconds"] = impl_->assembly_seconds_;
    result["operator_cache_build_seconds"] = impl_->pc_.seconds;
    result["preconditioner_mass_inverse_schur"] =
        !impl_->definition_.saddle_blocks.empty() && impl_->pc_.op ? 1. : 0.;
    result["compiled_field_blocks"] = impl_->layout_.blocks();
    result["platform_equation_plan"] = 1.0;
    result["block_count"] = impl_->layout_.blocks();
    std::set<std::pair<int, int>> blocks;
    for (const auto &n : impl_->native_)
        if (n.op && n.column >= 0)
            blocks.insert({n.row, n.column});
    for (const auto &l : impl_->local_)
        for (const auto &read : l.binding->spec.reads)
            if (read.level == StateLevel::Current) {
                const int column = impl_->optionalIndex(read.field);
                if (column >= 0)
                    blocks.insert({l.binding->row, column});
            }
    for (const auto &s : impl_->structured_)
        for (int i = 0; i < static_cast<int>(s.indices.size()); ++i)
            for (int j = 0; j < static_cast<int>(s.indices.size()); ++j) {
                bool present = false;
                const int groups = s.indices.size();
                for (int region = 0; region < s.spec.regions; ++region)
                    present =
                        present || (!s.spec.left.empty()
                                        ? s.spec.left[region * groups + i] *
                                                  s.spec.right[region * groups + j] !=
                                              0
                                        : s.spec.coupling[(region * groups + i) * groups + j] != 0);
                if (present)
                    blocks.insert({s.indices[i], s.indices[j]});
            }
    result["block_nonzero_count"] = blocks.size();
    bool symmetric = true;
    for (auto entry : blocks)
        if (!blocks.count({entry.second, entry.first}))
            symmetric = false;
    result["block_graph_symmetric"] = symmetric ? 1.0 : 0.0;
    result["preconditioner_zero_mean_projection"] = impl_->gauges_.empty() ? 0.0 : 1.0;
    if (!impl_->definition_.saddle_blocks.empty())
        result["preconditioner_full_matrix"] =
            (impl_->assembly_ == "full" || impl_->solver_.preconditioner == "local_ilu" || impl_->pc_.name.find("amg") != std::string::npos) ? 1.0
                                                                                             : 0.0;
    result["essential_flux_tdofs"] = impl_->essential_.Size();
    for (const auto &n : impl_->native_)
        if (n.mixed)
            for (auto *integrator : *n.mixed->GetDBFI()) {
                const auto *split = dynamic_cast<const RtL2DivergenceIntegrator *>(integrator);
                if (split && split->usesSplitAction())
                    result["divergence_split_pa"] = 1.0;
            }
    if (!result.count("divergence_split_pa"))
        result["divergence_split_pa"] = 0.0;
    if (!impl_->definition_.saddle_blocks.empty()) {
        auto metrics = PressureSolverService::metrics(
            {"compiled_saddle", "mass_inverse_schur", false, false, true}, true);
        result.insert(metrics.begin(), metrics.end());
        result["pressure_hypre_device_policy"] =
            HypreCompatibility::isDevicePolicy(HypreCompatibility::policy()) ? 1.0 : 0.0;
    }
    return result;
}

} // namespace Nexus
