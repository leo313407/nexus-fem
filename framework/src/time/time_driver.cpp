#include "nexus/time/time_driver.hpp"
#include "checkpoint_metadata.hpp"
#include "checkpoint_payload.hpp"

#include "nexus/solver/fixed_point.hpp"
#include "nexus/runtime/performance.hpp"
#include "nexus/field/field_registry.hpp"

#include <algorithm>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

namespace Nexus {

namespace {

std::string padded(const char* prefix, int value)
{
    std::ostringstream output;
    output << prefix << std::setfill('0') << std::setw(8) << value;
    return output.str();
}

std::string hashText(const std::string& text)
{
    std::uint64_t hash = 14695981039346656037ULL;
    for (const unsigned char byte : text) {
        hash ^= static_cast<std::uint64_t>(byte);
        hash *= 1099511628211ULL;
    }
    std::ostringstream output;
    output << std::hex << std::setfill('0') << std::setw(16) << hash;
    return output.str();
}

std::string meshContent(const mfem::Mesh& mesh)
{
    std::ostringstream output;
    output << std::setprecision(std::numeric_limits<double>::max_digits10);
    mesh.Print(output);
    return output.str();
}

std::string globalMeshHash(const mfem::Mesh& mesh, const RuntimeContext& runtime)
{
    const std::string local_hash = hashText(meshContent(mesh));
    constexpr int hash_length = 16;
    std::vector<char> gathered(static_cast<std::size_t>(runtime.size() * hash_length));
    MPI_Allgather(local_hash.data(), hash_length, MPI_CHAR,
                  gathered.data(), hash_length, MPI_CHAR, runtime.communicator());
    std::ostringstream ordered;
    for (int rank = 0; rank < runtime.size(); ++rank) {
        ordered << "rank " << rank << ' '
                << std::string(gathered.data() + rank * hash_length, hash_length) << '\n';
    }
    return hashText(ordered.str());
}

std::string systemMeshFingerprint(const LinearSystem& system, const RuntimeContext& runtime)
{
    std::ostringstream local;
    for (const auto* field : system.fields()) {
        local << field->descriptor().mesh << ' '
              << hashText(meshContent(*field->space().GetMesh())) << '\n';
    }
    const std::string local_hash = hashText(local.str());
    constexpr int hash_length = 16;
    std::vector<char> gathered(static_cast<std::size_t>(runtime.size() * hash_length));
    MPI_Allgather(local_hash.data(), hash_length, MPI_CHAR,
                  gathered.data(), hash_length, MPI_CHAR, runtime.communicator());
    std::ostringstream ordered;
    for (int rank = 0; rank < runtime.size(); ++rank) {
        ordered << "rank " << rank << ' '
                << std::string(gathered.data() + rank * hash_length, hash_length) << '\n';
    }
    return hashText(ordered.str());
}

std::string partitionDescription(const LinearSystem& system, const RuntimeContext& runtime)
{
    std::ostringstream output;
    output << "NEXUS_PARTITION_V1\n"
           << "rank " << runtime.rank() << '\n'
           << "mpi_size " << runtime.size() << '\n'
           << "system " << system.name() << '\n';
    const auto fields = system.fields();
    output << "field_count " << fields.size() << '\n';
    for (const auto* field : fields) {
        const auto& descriptor = field->descriptor();
        const auto& space = field->space();
        const auto* mesh = space.GetMesh();
        long long global_true_size = space.GetTrueVSize();
        if (field->isParallel()) {
            global_true_size = static_cast<long long>(field->parSpace().GlobalTrueVSize());
        }
        const std::string local_mesh_hash = hashText(meshContent(*mesh));
        const std::string global_mesh_hash = globalMeshHash(*mesh, runtime);
        output << "field " << descriptor.name
               << " mesh " << descriptor.mesh
               << " family " << descriptor.family
               << " order " << descriptor.order
               << " vdim " << descriptor.components
               << " local_elements " << mesh->GetNE()
               << " local_vsize " << space.GetVSize()
               << " local_true_size " << space.GetTrueVSize()
               << " global_true_size " << global_true_size
               << " local_mesh_hash " << local_mesh_hash
               << " global_mesh_hash " << global_mesh_hash << '\n';
    }
    return output.str();
}

void writePartitionDescription(const std::filesystem::path& path,
                               const LinearSystem& system,
                               const RuntimeContext& runtime)
{
    const std::string description = partitionDescription(system, runtime);
    std::ofstream output(path);
    if (!output) { throw std::runtime_error("Cannot write checkpoint partition metadata: " + path.string()); }
    output << "partition_fingerprint " << hashText(description) << '\n' << description;
    if (!output) { throw std::runtime_error("Failed to write checkpoint partition metadata: " + path.string()); }
}

void validatePartitionDescription(const std::filesystem::path& path,
                                  const std::string& current,
                                  const std::string& system_name,
                                  int rank)
{
    std::ifstream input(path);
    if (!input) { throw std::runtime_error("Cannot read checkpoint partition metadata: " + path.string()); }
    std::string key;
    std::string stored_fingerprint;
    input >> key >> stored_fingerprint;
    if (key != "partition_fingerprint") {
        throw std::runtime_error("Invalid checkpoint partition metadata header: " + path.string());
    }
    input.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    std::ostringstream stored;
    stored << input.rdbuf();
    if (stored_fingerprint != hashText(stored.str())) {
        throw std::runtime_error("Checkpoint partition metadata checksum mismatch: " + path.string());
    }
    if (stored.str() != current) {
        throw std::runtime_error("Checkpoint partition mismatch for system " + system_name +
                                 " on rank " + std::to_string(rank));
    }
}

} // namespace

TimeDriver::TimeDriver(RuntimeContext& runtime, TimeConfig config,
                       CouplingConfig coupling,
                       std::vector<LinearSystem*> systems,
                       BeforeSystem before_system, std::string case_fingerprint,
                       StepObserver observer, const DependencySchedule* schedule, std::function<std::unique_ptr<StateSnapshot>()> checkpoint_inputs, std::function<void()> publish_accepted)
    : publish_accepted_(std::move(publish_accepted)), checkpoint_inputs_(std::move(checkpoint_inputs)), schedule_(schedule), runtime_(runtime), config_(std::move(config)), coupling_(std::move(coupling)),
      systems_(std::move(systems)),
      before_system_(std::move(before_system)), case_fingerprint_(std::move(case_fingerprint)),
      observer_(std::move(observer))
{
    if (case_fingerprint_.empty()) { throw std::runtime_error("TimeDriver requires a case fingerprint"); }
    state_.time = config_.initial;
    state_.dt = config_.dt;
}

std::filesystem::path TimeDriver::checkpointPath() const
{
    const auto base = std::filesystem::path(
        !config_.restart_from.empty() ? config_.restart_from : config_.checkpoint_directory);
    std::ifstream latest(base / "latest");
    if (!latest) { return base; }
    std::string generation;
    std::getline(latest, generation);
    if (generation.empty() || generation.find("..") != std::string::npos ||
        std::filesystem::path(generation).is_absolute()) {
        throw std::runtime_error("Invalid checkpoint latest pointer: " + generation);
    }
    const auto path = base / generation;
    if (!std::filesystem::exists(path / "COMMITTED")) {
        throw std::runtime_error("Checkpoint generation is not committed: " + path.string());
    }
    return path;
}

void TimeDriver::writeCheckpoint() const
{
    const auto base = std::filesystem::path(config_.checkpoint_directory);
    const std::string generation = padded("step-", state_.accepted_steps);
    const auto staging = base / (generation + ".tmp");
    const auto committed = base / generation;
    bool local_success = true;
    std::string local_error;
    std::map<std::string, std::string> mesh_fingerprints;
    std::map<std::string, std::map<std::string, std::string>> system_metadata;
    try {
        for (const auto* system : systems_) {
            if (dynamic_cast<const TransientSystem*>(system)) {
                mesh_fingerprints.emplace(system->name(), systemMeshFingerprint(*system, runtime_));
                system_metadata.emplace(system->name(),
                                        dynamic_cast<const TransientSystem*>(system)->checkpointIdentity());
            }
        }
    } catch (const std::exception& error) {
        local_success = false;
        local_error = error.what();
    }
    if (!runtime_.allTrue(local_success)) {
        throw std::runtime_error("Collective checkpoint mesh inspection failed" +
                                 (local_error.empty() ? std::string() : ": " + local_error));
    }
    try {
        if (runtime_.isRoot()) {
            std::filesystem::create_directories(base);
            if (std::filesystem::exists(committed)) {
                throw std::runtime_error("Checkpoint generation already exists: " + committed.string());
            }
            std::filesystem::remove_all(staging);
            std::filesystem::create_directories(staging / "systems");
        }
    } catch (const std::exception& error) {
        local_success = false;
        local_error = error.what();
    }
    if (!runtime_.allTrue(local_success)) {
        throw std::runtime_error("Collective checkpoint setup failed" +
                                 (local_error.empty() ? std::string() : ": " + local_error));
    }
    runtime_.barrier();

    try {
        for (const auto* system : systems_) {
            const auto* transient = dynamic_cast<const TransientSystem*>(system);
            if (!transient) { continue; }
            const auto rank_path = staging / "systems" / system->name() /
                                   padded("rank-", runtime_.rank());
            std::filesystem::create_directories(rank_path);
            writePartitionDescription(rank_path / "partition.txt", *system, runtime_);
            transient->saveState(rank_path);
            // Preserve every rank's actual identity atomically with its payload.
            std::ofstream metadata(rank_path/"system-metadata.txt");
            metadata << "NEXUS_SYSTEM_METADATA_V1\n";
            CheckpointDetail::write(metadata,system->name(),system_metadata.at(system->name()));
            metadata.close();
            if(!metadata)throw std::runtime_error("Failed to close checkpoint system metadata");
            CheckpointDetail::writePayloadIndex(rank_path);
        }
    } catch (const std::exception& error) {
        local_success = false;
        local_error = error.what();
    }
    if (!runtime_.allTrue(local_success)) {
        throw std::runtime_error("Collective checkpoint payload write failed" +
                                 (local_error.empty() ? std::string() : ": " + local_error));
    }
    runtime_.barrier();

    try {
        if (runtime_.isRoot()) {
            std::ofstream manifest(staging / "manifest.txt");
            if (!manifest) { throw std::runtime_error("Cannot write checkpoint manifest"); }
            manifest << "NEXUS_CHECKPOINT_V6\n" << std::setprecision(17)
                     << state_.time << ' ' << state_.dt << ' ' << state_.step << ' '
                     << state_.attempted_steps << ' ' << state_.accepted_steps << '\n'
                     << "mpi_size " << runtime_.size() << '\n'
                     << "case_fingerprint " << case_fingerprint_ << '\n';
            for (const auto* system : systems_) {
                if (dynamic_cast<const TransientSystem*>(system)) {
                    manifest << "mesh_fingerprint " << system->name() << ' '
                             << mesh_fingerprints.at(system->name()) << '\n';
                    manifest << "system " << system->name() << '\n';
                    CheckpointDetail::write(manifest,system->name(),system_metadata.at(system->name()));
                }
            }
            manifest.close();
            std::ofstream marker(staging / "COMMITTED");
            marker << generation << '\n';
            marker.close();
            std::filesystem::rename(staging, committed);
            const auto latest_tmp = base / "latest.tmp";
            std::ofstream latest(latest_tmp);
            latest << generation << '\n';
            latest.close();
            std::filesystem::rename(latest_tmp, base / "latest");
        }
    } catch (const std::exception& error) {
        local_success = false;
        local_error = error.what();
    }
    if (!runtime_.allTrue(local_success)) {
        throw std::runtime_error("Collective checkpoint commit failed" +
                                 (local_error.empty() ? std::string() : ": " + local_error));
    }
    runtime_.barrier();
}

void TimeDriver::restoreCheckpoint()
{
    bool local_success = true;
    std::string local_error;
    std::map<std::string, std::string> current_partitions;
    std::map<std::string, std::string> current_mesh_fingerprints;
    try {
        // MFEM may use communicator operations while reporting global true sizes.
        // Every rank must complete these calls before any rank can short-circuit on
        // a damaged local metadata file.
        for (const auto* system : systems_) {
            if (dynamic_cast<const TransientSystem*>(system)) {
                current_partitions.emplace(system->name(), partitionDescription(*system, runtime_));
                current_mesh_fingerprints.emplace(
                    system->name(), systemMeshFingerprint(*system, runtime_));
            }
        }
    } catch (const std::exception& error) {
        local_success = false;
        local_error = error.what();
    }
    if (!runtime_.allTrue(local_success)) {
        throw std::runtime_error("Collective current-partition inspection failed" +
                                 (local_error.empty() ? std::string() : ": " + local_error));
    }

    local_success = true;
    local_error.clear();
    std::filesystem::path directory;
    std::string version;
    TimeState restored_state;
    try {
        directory = checkpointPath();
        std::ifstream manifest(directory / "manifest.txt");
        if (!manifest) { throw std::runtime_error("Cannot read checkpoint manifest: " + directory.string()); }
        std::getline(manifest, version);
        if (version != "NEXUS_CHECKPOINT_V6")
            throw std::runtime_error("Unsupported checkpoint version: " + version + "; use the matching archived release");
        manifest >> restored_state.time >> restored_state.dt >> restored_state.step
                 >> restored_state.attempted_steps >> restored_state.accepted_steps;
        if (!manifest) { throw std::runtime_error("Invalid checkpoint time state: " + directory.string()); }
        {
            std::string key;
            int checkpoint_size = 0;
            manifest >> key >> checkpoint_size;
            if (key != "mpi_size" || checkpoint_size != runtime_.size()) {
                throw std::runtime_error("Checkpoint MPI size mismatch: checkpoint=" +
                                         std::to_string(checkpoint_size) + ", runtime=" +
                                         std::to_string(runtime_.size()));
            }
            std::string checkpoint_fingerprint;
            manifest >> key >> checkpoint_fingerprint;
            if (key != "case_fingerprint" || checkpoint_fingerprint != case_fingerprint_) {
                throw std::runtime_error("Checkpoint case fingerprint mismatch: checkpoint=" +
                                         checkpoint_fingerprint + ", runtime=" + case_fingerprint_);
            }
            for (const auto* system : systems_) {
                if (!dynamic_cast<const TransientSystem*>(system)) { continue; }
                std::string checkpoint_system;
                std::string checkpoint_mesh_fingerprint;
                manifest >> key >> checkpoint_system >> checkpoint_mesh_fingerprint;
                if (key != "mesh_fingerprint" || checkpoint_system != system->name() ||
                    checkpoint_mesh_fingerprint != current_mesh_fingerprints.at(system->name())) {
                    throw std::runtime_error("Checkpoint mesh fingerprint mismatch for system " +
                                             system->name());
                }
                manifest >> key >> checkpoint_system;
                if (key != "system" || checkpoint_system != system->name()) {
                    throw std::runtime_error("Invalid checkpoint system manifest entry for " +
                                             system->name());
                }
                const auto stored = CheckpointDetail::read(manifest, system->name());
                const auto current = dynamic_cast<const TransientSystem*>(system)->checkpointIdentity();
                if (runtime_.isRoot()) CheckpointDetail::validate(stored, current, system->name());
                const auto path = directory / "systems" / system->name() /
                    padded("rank-", runtime_.rank()) / "system-metadata.txt";
                std::ifstream local(path);
                std::string magic;
                std::getline(local, magic);
                if (!local || magic != "NEXUS_SYSTEM_METADATA_V1")
                    throw std::runtime_error("Missing or invalid rank-local checkpoint system metadata: " + path.string());
                const auto rank_values = CheckpointDetail::read(local, system->name());
                CheckpointDetail::validate(rank_values, current, system->name());
                if (runtime_.isRoot() && rank_values != stored)
                    throw std::runtime_error("Checkpoint root and rank system metadata mismatch for " + system->name());
            }
            for (const auto* system : systems_) {
                if (!dynamic_cast<const TransientSystem*>(system)) { continue; }
                const auto path = directory / "systems" / system->name() / padded("rank-", runtime_.rank());
                validatePartitionDescription(path / "partition.txt",
                                             current_partitions.at(system->name()),
                                             system->name(), runtime_.rank());
                CheckpointDetail::validatePayloadIndex(path);
            }
        }
    } catch (const std::exception& error) {
        local_success = false;
        local_error = error.what();
    }
    if (!runtime_.allTrue(local_success)) {
        throw std::runtime_error("Collective checkpoint validation failed" +
                                 (local_error.empty() ? std::string() : ": " + local_error));
    }

    state_ = restored_state;
    local_success = true;
    local_error.clear();
    for (auto* system : systems_) {
        if (auto* transient = dynamic_cast<TransientSystem*>(system)) {
            try {
                const auto path = directory / "systems" / system->name() / padded("rank-", runtime_.rank());
                transient->loadState(path, state_);
            } catch (const std::exception& error) {
                local_success = false;
                local_error = error.what();
            }
        }
    }
    if (!runtime_.allTrue(local_success)) {
        throw std::runtime_error("Collective checkpoint payload restore failed" +
                                 (local_error.empty() ? std::string() : ": " + local_error));
    }
}

bool TimeDriver::run()
{
    if(recovery_failed_)throw std::runtime_error("Cannot resume after incomplete rollback; restore a valid checkpoint");
    if (systems_.empty()) { throw std::runtime_error("TimeDriver requires at least one transient system"); }
    if (coupling_.fault_injection.enabled &&
        coupling_.fault_injection.rank >= runtime_.size()) {
        throw std::runtime_error("Coupling fault-injection rank is outside the communicator");
    }
    std::vector<Field*> publication_fields;for(auto* system:systems_){const auto fs=system->fields();publication_fields.insert(publication_fields.end(),fs.begin(),fs.end());}
    AcceptedFieldScope publication(publication_fields);
    auto publish=[&]{if(publish_accepted_)publish_accepted_();else publication.publish();};
    if(!initialized_) {
    for (auto* system : systems_) {
        if (auto* transient = dynamic_cast<TransientSystem*>(system)) {
            if (!config_.restart_from.empty()) { transient->setupRestart(state_); }
            else { transient->setupTime(state_); }
        }
    }
    if (!config_.restart_from.empty()) { restoreCheckpoint(); }
    if (before_system_) {
        for (const auto* system : systems_) { before_system_(system->name(), "setup"); }
    }
    publish();
    if(config_.pseudo.enabled)for(auto* system:systems_)
        if(!system->assessSteadyState())throw std::runtime_error("Pseudo-steady stopping requires a complete steady residual capability: "+system->name());
    if (observer_) { observer_(state_); }

        initialized_=true;
    }
    auto timeEpsilon = [&](double step_dt) {
        const double abs_dt = std::abs(step_dt);
        const double scale = std::max({std::abs(config_.initial), std::abs(config_.final), abs_dt});
        const double base = std::max(1.0e-12 * scale, 1.0e-9 * abs_dt);
        return abs_dt > 0.0 ? std::min(0.25 * abs_dt, base) : base;
    };
    const auto& pseudo=config_.pseudo;
    double next_dt=pseudo.enabled&&state_.accepted_steps>0?std::min(pseudo.max_dt,state_.dt*pseudo.growth):config_.dt;
    int retries=0;
    auto retry=[&] {
        if(!pseudo.enabled||retries>=pseudo.max_retries||state_.dt*pseudo.shrink<pseudo.min_dt)return false;
        next_dt=state_.dt*pseudo.shrink;++retries;
        steady_metrics_["pseudo.rejected_steps"]+=1.;
        if(runtime_.isRoot())std::cout<<"Pseudo-steady retry with dt="<<next_dt<<", retry="<<retries<<std::endl;
        return true;
    };
    while (state_.time < config_.final - timeEpsilon(next_dt) && state_.accepted_steps < config_.max_steps) {
        const double remaining = config_.final - state_.time;
        const double step_eps = timeEpsilon(next_dt);
        bool snap_final = false;
        if (remaining <= next_dt + step_eps) {
            snap_final = true;
            // Preserve exact fixed step when remaining differs only by accumulated drift so BDF2/3 stays intact.
            state_.dt = (std::abs(remaining - next_dt) <= step_eps) ? next_dt : remaining;
        } else {
            state_.dt = next_dt;
        }
        state_.attempted_steps++;
        auto capture_measurement=Performance::enabled()?std::make_unique<PerformanceScope>("step.transaction.capture"):nullptr;
        // Address order is process-local. Any per-field collective (including
        // the pseudo-step update norm) must visit the same semantic field on
        // every rank. Field snapshots below already own the restoration data.
        std::map<std::string, Field*> accepted_fields;
        for (auto* system : systems_) {
            for (auto* field : system->fields()) {
                const auto inserted=accepted_fields.emplace(field->descriptor().name,field);
                if(!inserted.second && inserted.first->second!=field)
                    throw std::runtime_error("Transient participants have distinct fields with the same identity: "+field->descriptor().name);
            }
        }
        std::map<std::string,mfem::Vector> old_true;
        if(pseudo.enabled)for(const auto& item:accepted_fields)item.second->solution().GetTrueDofs(old_true[item.first]);
        StateTransaction transaction(true);
        if(checkpoint_inputs_)transaction.add("transfers",checkpoint_inputs_());
        for(const auto& item:accepted_fields)transaction.add(item.first,item.second->checkpointState());
        for(auto* system:systems_) {
            std::unique_ptr<StateSnapshot> point;bool ok=true;
            try{point=system->checkpointState();if(schedule_&&!point)throw std::runtime_error("Application participant requires a reversible state contract: "+system->name());}
            catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}
            if(!runtime_.allTrue(ok)){transaction.release();return false;}
            transaction.add(system->name(),std::move(point));
        }
        capture_measurement.reset();
        auto restore=[&] {
            bool ok=true;try{transaction.restore();}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}
            if(!runtime_.allTrue(ok)){recovery_failed_=true;throw std::runtime_error("Collective group rollback incomplete");}
        };
        bool accepted = true;
        for (auto* system : systems_) {
            bool local_accepted = true;
            try {
                if (auto* transient = dynamic_cast<TransientSystem*>(system)) {
                    local_accepted = transient->beginStep(state_);
                }
            } catch (const std::exception& error) {
                local_accepted = false;
                std::cerr << "[Rank " << runtime_.rank() << "] beginStep failed for "
                          << system->name() << ": " << error.what() << std::endl;
            }
            accepted = runtime_.allTrue(local_accepted);
            if (!accepted) { break; }
        }
        for (auto* system : systems_) {
            bool local_prepared = true;
            try {
                if (auto* transient = dynamic_cast<TransientSystem*>(system)) {
                    local_prepared = transient->prepareStep(state_);
                }
            } catch (const std::exception& error) {
                local_prepared = false;
                std::cerr << "[Rank " << runtime_.rank() << "] prepareStep failed for "
                          << system->name() << ": " << error.what() << std::endl;
            }
            accepted = runtime_.allTrue(local_prepared) && accepted;
            if (!accepted) { break; }
        }
        if (schedule_) {
            if(accepted&&before_system_)for(const auto* system:systems_){bool ok=true;try{before_system_(system->name(),"per_step");}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}accepted=runtime_.allTrue(ok);if(!accepted)break;}
            ScheduleResult result;
            if(accepted)accepted=executeSchedule(runtime_,coupling_,systems_,*schedule_,before_system_,
                [&](LinearSystem& system,int iteration) {
                    bool ok=true,injected=false;
                    try {
                        if(auto* transient=dynamic_cast<TransientSystem*>(&system)) {
                            if(iteration>1)transient->resetTrial(state_);
                            ok=transient->advanceStep(state_);
                        } else ok=system.solve();
                        const auto& fault=coupling_.fault_injection;
                        injected=fault.enabled && runtime_.rank()==fault.rank && system.name()==fault.subsystem && iteration==fault.iteration;
                    } catch(const std::exception& error) {
                        ok=false;std::cerr<<"[Rank "<<runtime_.rank()<<"] advanceStep failed for "<<system.name()<<": "<<error.what()<<std::endl;
                    }
                    if(runtime_.sum(injected?1LL:0LL)>0) {
                        ok=false;const auto& fault=coupling_.fault_injection;
                        failure_location_="rank="+std::to_string(fault.rank)+",subsystem="+fault.subsystem+",iteration="+std::to_string(iteration);
                        if(runtime_.isRoot())std::cerr<<"[Error] injected coupling fault in subsystem "
                            <<fault.subsystem<<" at iteration "<<iteration<<" on rank "<<fault.rank<<std::endl;
                    }
                    return ok;
                },result,[&](std::size_t block,int iteration,const FixedPointControl& fp,double residual) {
                    IterationMetrics m;m.block=block;m.step=state_.step;m.iteration=iteration;m.relaxation=fp.relaxation();m.fixed_point_defect=fp.defect();
                    m.update_min=runtime_.min(fp.update());m.update_max=runtime_.max(fp.update());m.update_mean=runtime_.sum(fp.update())/runtime_.size();
                    m.residual_min=runtime_.min(residual);m.residual_max=runtime_.max(residual);m.residual_mean=runtime_.sum(residual)/runtime_.size();iteration_metrics_.push_back(m);
                    auto& record=iteration_metrics_.back();record.has_residual_monitor=result.has_residual_monitor;
                    record.residual_l2=result.residual_l2;record.initial_residual_l2=result.initial_residual_l2;record.normalized_residual_l2=result.normalized_residual_l2;
                    if(runtime_.isRoot()) {
                        std::cout<<std::setprecision(17)<<"Transient Picard block "<<block<<" iteration "<<iteration
                            <<": step="<<state_.step<<", attempt="<<state_.attempted_steps<<", update="<<m.update_max<<", defect="<<m.fixed_point_defect;
                        if(result.has_residual_monitor)std::cout<<", scaled_residual_l2="<<result.residual_l2
                            <<", initial_residual_l2="<<result.initial_residual_l2<<", normalized_residual_l2="<<result.normalized_residual_l2;
                        else std::cout<<", subsolve_max_final_norm="<<m.residual_max;
                        std::cout<<", tolerance="<<coupling_.relative_tolerance<<std::endl;
                    }
                });
            coupling_iterations_=result.iterations;coupling_relative_error_=result.update;coupling_defect_=result.defect;
        } else {
        const bool use_picard = coupling_.scheme == "picard";
        if (accepted && before_system_) {
            for(const auto* system:systems_){bool ok=true;try{before_system_(system->name(),"per_step");}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}accepted=runtime_.allTrue(ok);if(!accepted)break;}
        }
        const int iteration_limit = use_picard ? coupling_.max_iterations : 1;
        bool coupling_converged = !use_picard;
        std::vector<Field*> iteration_fields;
        if (use_picard) {
            for (const auto* system : systems_) {
                const auto group = system->fields();
                iteration_fields.insert(iteration_fields.end(), group.begin(), group.end());
            }
        }
        FixedPointControl fixed_point(runtime_, coupling_, iteration_fields);
        for (int iteration = 1; accepted && iteration <= iteration_limit; ++iteration) {
            if (use_picard) { fixed_point.beginSweep(); }
            double local_residual = 0.0;
            for (auto* system : systems_) {
                bool local_accepted = true;
                bool injected_fault = false;
                try {
                    if (before_system_ && use_picard) {
                        before_system_(system->name(), "per_iteration");
                    }
                    if (auto* transient = dynamic_cast<TransientSystem*>(system)) {
                        if (iteration > 1) { transient->resetTrial(state_); }
                        local_accepted = transient->advanceStep(state_);
                        injected_fault =
                            coupling_.fault_injection.enabled &&
                            runtime_.rank() == coupling_.fault_injection.rank &&
                            system->name() == coupling_.fault_injection.subsystem &&
                            iteration == coupling_.fault_injection.iteration;
                    } else {
                        local_accepted = system->solve();
                        injected_fault =
                            coupling_.fault_injection.enabled &&
                            runtime_.rank() == coupling_.fault_injection.rank &&
                            system->name() == coupling_.fault_injection.subsystem &&
                            iteration == coupling_.fault_injection.iteration;
                    }
                } catch (const std::exception& error) {
                    local_accepted = false;
                    std::cerr << "[Rank " << runtime_.rank() << "] advanceStep failed for "
                              << system->name() << ": " << error.what() << std::endl;
                }
                const long long global_injected_faults =
                    runtime_.sum(injected_fault ? 1LL : 0LL);
                if (global_injected_faults > 0) { local_accepted = false; }
                local_residual = std::max(local_residual,
                                          std::abs(system->statistics().final_norm));
                const long long global_failures =
                    runtime_.sum(local_accepted ? 0LL : 1LL);
                if (global_failures > 0) {
                    accepted = false;
                    const auto& fault = coupling_.fault_injection;
                    if (fault.enabled && system->name() == fault.subsystem &&
                        iteration == fault.iteration) {
                        failure_location_ = "rank=" + std::to_string(fault.rank) +
                            ",subsystem=" + fault.subsystem +
                            ",iteration=" + std::to_string(iteration);
                        if (runtime_.isRoot()) {
                            std::cerr << "[Error] injected coupling fault in subsystem "
                                      << fault.subsystem << " at iteration "
                                      << iteration << " on rank " << fault.rank << std::endl;
                        }
                    }
                    break;
                }
                if (use_picard) { fixed_point.finishFields(system->fields()); }
            }
            if (!use_picard || !accepted) { break; }
            fixed_point.finishSweep();
            const double maximum_error = fixed_point.update();
            coupling_iterations_ = iteration;
            coupling_relative_error_ = runtime_.max(maximum_error);
            coupling_defect_ = fixed_point.defect();
            IterationMetrics metrics;
            metrics.step = state_.step;
            metrics.iteration = iteration;
            metrics.relaxation = fixed_point.relaxation();
            metrics.fixed_point_defect = coupling_defect_;
            metrics.update_min = runtime_.min(maximum_error);
            metrics.update_max = coupling_relative_error_;
            metrics.update_mean = runtime_.sum(maximum_error) / runtime_.size();
            metrics.residual_min = runtime_.min(local_residual);
            metrics.residual_max = runtime_.max(local_residual);
            metrics.residual_mean = runtime_.sum(local_residual) / runtime_.size();
            iteration_metrics_.push_back(metrics);
            if (runtime_.isRoot()) {
                std::cout << "Transient Picard iteration " << iteration
                          << ": relaxation=" << metrics.relaxation
                          << ", update[min/max/mean]=" << metrics.update_min << '/'
                          << metrics.update_max << '/' << metrics.update_mean
                          << ", residual[min/max/mean]=" << metrics.residual_min << '/'
                          << metrics.residual_max << '/' << metrics.residual_mean << std::endl;
            }
            coupling_converged = fixed_point.converged();
            if (coupling_converged) { break; }
        }
        if (accepted && use_picard) { accepted = runtime_.allTrue(coupling_converged); }
        }
        if (!accepted) {
            for (auto it=systems_.rbegin();it!=systems_.rend();++it) {
                bool ok=true;try{if(auto* transient=dynamic_cast<TransientSystem*>(*it))transient->rejectStep(state_);}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}
                runtime_.allTrue(ok); // continue recovery even if a participant's notification fails
            }
            restore();
            if (runtime_.isRoot()) {
                std::cerr << "[Error] transient step " << state_.step
                          << " rejected collectively" << std::endl;
            }
            if(retry())continue;
            return false;
        }
        const double accepted_time = state_.time;
        const int accepted_step = state_.step;
        const int accepted_count = state_.accepted_steps;
        state_.time = snap_final ? config_.final : (state_.time + state_.dt);
        state_.step++;
        state_.accepted_steps++;
        bool committed = true;
        for (auto* system : systems_) {
            bool local_committed = true;
            try {
                if (auto* transient = dynamic_cast<TransientSystem*>(system)) {
                    transient->acceptStep(state_);
                }
            } catch (const std::exception& error) {
                local_committed = false;
                std::cerr << "[Rank " << runtime_.rank() << "] acceptStep failed for "
                          << system->name() << ": " << error.what() << std::endl;
            }
            committed = runtime_.allTrue(local_committed) && committed;
            if(!committed)break;
        }
        if (committed) {
            for (auto* system : systems_) {
                bool local_committed = true;
                try {
                    if (auto* transient = dynamic_cast<TransientSystem*>(system)) {
                        transient->commitStep(state_);
                    }
                } catch (const std::exception& error) {
                    local_committed = false;
                    std::cerr << "[Rank " << runtime_.rank() << "] commitStep failed for "
                              << system->name() << ": " << error.what() << std::endl;
                }
                committed = runtime_.allTrue(local_committed) && committed;
            if(!committed)break;
            }
        }
        if(committed){bool ok=true;try{publish();}catch(const std::exception& e){ok=false;std::cerr<<"Accepted publication failed: "<<e.what()<<std::endl;}committed=runtime_.allTrue(ok);}
        if (!committed) {
            for(auto it=systems_.rbegin();it!=systems_.rend();++it) {
                bool ok=true;try{if(auto* transient=dynamic_cast<TransientSystem*>(*it))transient->rollbackStep(state_);}catch(const std::exception& e){ok=false;std::cerr<<e.what()<<std::endl;}
                runtime_.allTrue(ok);
            }
            state_.time = accepted_time;
            state_.step = accepted_step;
            state_.accepted_steps = accepted_count;
            restore();
            std::cerr << "[Error] transient step " << state_.step
                      << " commit rejected collectively" << std::endl;
            if(retry())continue;
            return false;
        }
        transaction.release();
        retries=0;next_dt=pseudo.enabled?std::min(pseudo.max_dt,state_.dt*pseudo.growth):config_.dt;
        bool steady=false;
        if(pseudo.enabled) {
            double residual=0.,balance=0.,update=0.;
            for(auto* system:systems_) {
                const auto assessment=system->assessSteadyState();
                if(!assessment)throw std::runtime_error("Pseudo-steady stopping requires a complete steady residual capability: "+system->name());
                residual=std::max(residual,assessment->residual);balance=std::max(balance,assessment->balance);
            }
            for(const auto& item:old_true) {
                auto* field=accepted_fields.at(item.first);mfem::Vector change;field->solution().GetTrueDofs(change);change-=item.second;
                const auto found=coupling_.field_scales.find(field->descriptor().name);const double scale=found==coupling_.field_scales.end()?1.:found->second;
                const double count=runtime_.sum(static_cast<double>(change.Size()));
                update=std::max(update,std::sqrt(runtime_.sum(change*change)/std::max(1.,count))/scale);
            }
            residual=runtime_.max(residual);balance=runtime_.max(balance);update=runtime_.max(update);
            steady=std::isfinite(residual)&&std::isfinite(balance)&&std::isfinite(update)&&residual<=pseudo.residual_tolerance&&balance<=pseudo.balance_tolerance&&update<=pseudo.update_tolerance;
            steady_metrics_["pseudo.steady_residual"]=residual;steady_metrics_["pseudo.steady_balance"]=balance;steady_metrics_["pseudo.steady_update"]=update;steady_metrics_["pseudo.converged"]=steady?1.:0.;
            if(runtime_.isRoot())std::cout<<"Pseudo-steady step "<<state_.accepted_steps<<": dt="<<state_.dt<<", R_st="<<residual<<", update="<<update<<", no_accumulation_balance="<<balance<<std::endl;
        }
        if (observer_) { observer_(state_); }
        if (config_.checkpoint_interval > 0 && state_.accepted_steps % config_.checkpoint_interval == 0) {
            writeCheckpoint();
        }
        if(steady)return true;
    }
    if(pseudo.enabled){if(runtime_.isRoot())std::cerr<<"[Error] pseudo-steady limit reached without simultaneous steady residual, update and no-accumulation balance convergence"<<std::endl;return false;}
    if (state_.time < config_.final - timeEpsilon(next_dt)) {
        std::cerr << "[Error] TimeDriver exceeded max_steps before final time" << std::endl;
        return false;
    }
    return true;
}

} // namespace Nexus
