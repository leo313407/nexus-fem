#include "nexus/runtime/runtime_context.hpp"

#include <mpi.h>

#include <algorithm>
#include <cctype>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <utility>

#ifdef MFEM_USE_CUDA
#include <cuda_runtime_api.h>
#endif

namespace Nexus {

namespace {

std::string singleLine(std::string value)
{
    for (char& c : value) {
        if (c == '\n' || c == '\r' || c == '\t') { c = ' '; }
    }
    std::ostringstream normalized;
    std::istringstream input(value);
    std::string word;
    while (input >> word) {
        if (normalized.tellp() > 0) { normalized << ' '; }
        normalized << word;
    }
    return normalized.str();
}

} // namespace

RuntimeContext::RuntimeContext(int& argc, char**& argv, std::string device_configuration,
                               std::string device_policy, std::vector<int> device_ids,
                               MPI_Comm communicator)
    : device_configuration_(std::move(device_configuration)),
      device_policy_(std::move(device_policy)),
      configured_device_ids_(std::move(device_ids))
{
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized) {
        MPI_Init(&argc, &argv);
        owns_mpi_ = true;
    }
    if (communicator == MPI_COMM_NULL) {
        throw std::runtime_error("RuntimeContext requires a valid MPI communicator");
    }
    MPI_Comm_dup(communicator, &communicator_);
    MPI_Comm_rank(communicator_, &rank_);
    MPI_Comm_size(communicator_, &size_);
    MPI_Comm_split_type(communicator_, MPI_COMM_TYPE_SHARED, rank_, MPI_INFO_NULL,
                        &local_communicator_);
    MPI_Comm_rank(local_communicator_, &local_rank_);
    MPI_Comm_size(local_communicator_, &local_size_);

    char library[MPI_MAX_LIBRARY_VERSION_STRING] = {};
    int library_length = 0;
    MPI_Get_library_version(library, &library_length);
    std::string library_details(library, library_length);
    const auto configure = library_details.find("MPICH configure:");
    if (configure != std::string::npos) { library_details.resize(configure); }
    mpi_library_version_ = singleLine(std::move(library_details));
    char processor[MPI_MAX_PROCESSOR_NAME] = {};
    int processor_length = 0;
    MPI_Get_processor_name(processor, &processor_length);
    processor_name_.assign(processor, processor_length);

    int mapping_valid = 1;
#ifdef MFEM_USE_CUDA
    if (usesDevice()) {
        if (cudaGetDeviceCount(&visible_device_count_) != cudaSuccess ||
            visible_device_count_ <= 0) {
            mapping_valid = 0;
        } else if (device_policy_ == "exclusive") {
            device_id_ = local_rank_;
            mapping_valid = local_size_ <= visible_device_count_;
        } else if (device_policy_ == "round_robin_shared") {
            device_id_ = local_rank_ % visible_device_count_;
        } else if (device_policy_ == "explicit") {
            mapping_valid = static_cast<int>(configured_device_ids_.size()) == local_size_;
            if (mapping_valid) { device_id_ = configured_device_ids_[static_cast<std::size_t>(local_rank_)]; }
            if (device_id_ < 0 || device_id_ >= visible_device_count_) { mapping_valid = 0; }
        } else {
            mapping_valid = 0;
        }
    }
#else
    if (usesDevice()) { mapping_valid = 0; }
#endif
    int global_mapping_valid = 0;
    MPI_Allreduce(&mapping_valid, &global_mapping_valid, 1, MPI_INT, MPI_MIN, communicator_);
    if (!global_mapping_valid) {
        throw std::runtime_error(
            "Invalid GPU mapping: policy=" + device_policy_ +
            ", local_rank=" + std::to_string(local_rank_) +
            ", local_size=" + std::to_string(local_size_) +
            ", visible_devices=" + std::to_string(visible_device_count_));
    }

    device_ = std::make_unique<mfem::Device>(device_configuration_.c_str(),
                                             device_id_ < 0 ? 0 : device_id_);
#ifdef MFEM_USE_CUDA
    if (usesDevice()) {
        if (cudaSetDevice(device_id_) != cudaSuccess) {
            throw std::runtime_error("Failed to select CUDA device " + std::to_string(device_id_));
        }
    }
#endif
    // Initialize HYPRE exactly once after the CUDA device selection. MFEM's
    // public initialization configures HYPRE's memory/execution policy and
    // calls HYPRE_DeviceInitialize() for GPU backends.
    mfem::Hypre::Init();
#ifdef MFEM_USE_CUDA
    if (usesDevice()) {
        int active_device = -1;
        if (cudaGetDevice(&active_device) != cudaSuccess || active_device != device_id_) {
            throw std::runtime_error("HYPRE initialization changed the active CUDA device");
        }
        int same_device = 0;
        const int selected = device_id_;
        std::vector<int> selected_devices(static_cast<std::size_t>(local_size_));
        MPI_Allgather(&selected, 1, MPI_INT, selected_devices.data(), 1, MPI_INT,
                      local_communicator_);
        for (const int id : selected_devices) { if (id == device_id_) { ++same_device; } }
        ranks_per_device_ = same_device;
    }
#endif
}

RuntimeContext::~RuntimeContext()
{
    device_.reset();
    if (local_communicator_ != MPI_COMM_NULL) { MPI_Comm_free(&local_communicator_); }
    if (communicator_ != MPI_COMM_NULL) { MPI_Comm_free(&communicator_); }
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (owns_mpi_ && !finalized) { MPI_Finalize(); }
}

bool RuntimeContext::allTrue(bool local_value) const
{
    int local = local_value ? 1 : 0;
    int global = 0;
    MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MIN, communicator_);
    return global != 0;
}

double RuntimeContext::sum(double local_value) const
{
    double global = 0.0;
    MPI_Allreduce(&local_value, &global, 1, MPI_DOUBLE, MPI_SUM, communicator_);
    return global;
}

long long RuntimeContext::sum(long long local_value) const
{
    long long global = 0;
    MPI_Allreduce(&local_value, &global, 1, MPI_LONG_LONG, MPI_SUM, communicator_);
    return global;
}

double RuntimeContext::min(double local_value) const
{
    double global = 0.0;
    MPI_Allreduce(&local_value, &global, 1, MPI_DOUBLE, MPI_MIN, communicator_);
    return global;
}

double RuntimeContext::max(double local_value) const
{
    double global = 0.0;
    MPI_Allreduce(&local_value, &global, 1, MPI_DOUBLE, MPI_MAX, communicator_);
    return global;
}

long long RuntimeContext::min(long long local_value) const
{
    long long global = 0;
    MPI_Allreduce(&local_value, &global, 1, MPI_LONG_LONG, MPI_MIN, communicator_);
    return global;
}

long long RuntimeContext::max(long long local_value) const
{
    long long global = 0;
    MPI_Allreduce(&local_value, &global, 1, MPI_LONG_LONG, MPI_MAX, communicator_);
    return global;
}

void RuntimeContext::barrier() const { MPI_Barrier(communicator_); }

bool RuntimeContext::usesDevice() const
{
    std::string value = device_configuration_;
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return value.find("cuda") != std::string::npos || value.find("hip") != std::string::npos;
}

void RuntimeContext::print() const
{
    if (!isRoot()) { return; }
    device_->Print();
    std::cout << "NEXUS runtime: rank " << rank_ << "/" << size_
              << ", local rank=" << local_rank_ << "/" << local_size_
              << ", requested device=" << device_configuration_;
    if (usesDevice()) {
        std::cout << ", device id=" << device_id_ << "/" << visible_device_count_
                  << ", mapping=" << device_policy_
                  << ", ranks/device=" << ranks_per_device_;
    }
    std::cout << std::endl
              << "MPI runtime: " << mpi_library_version_ << std::endl;
}

} // namespace Nexus
