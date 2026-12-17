#pragma once

#include "mfem.hpp"

#include <memory>
#include <string>
#include <vector>

namespace Nexus {

class RuntimeContext {
public:
    RuntimeContext(int& argc, char**& argv, std::string device_configuration,
                   std::string device_policy = "exclusive",
                   std::vector<int> device_ids = {},
                   MPI_Comm communicator = MPI_COMM_WORLD);
    ~RuntimeContext();

    RuntimeContext(const RuntimeContext&) = delete;
    RuntimeContext& operator=(const RuntimeContext&) = delete;

    const std::string& deviceConfiguration() const { return device_configuration_; }
    const std::string& devicePolicy() const { return device_policy_; }
    const std::string& mpiLibraryVersion() const { return mpi_library_version_; }
    const std::string& processorName() const { return processor_name_; }
    MPI_Comm communicator() const { return communicator_; }
    int rank() const { return rank_; }
    int size() const { return size_; }
    int localRank() const { return local_rank_; }
    int localSize() const { return local_size_; }
    int deviceId() const { return device_id_; }
    int visibleDeviceCount() const { return visible_device_count_; }
    int ranksPerDevice() const { return ranks_per_device_; }
    bool isRoot() const { return rank_ == 0; }
    bool usesDevice() const;
    bool allTrue(bool local_value) const;
    double sum(double local_value) const;
    long long sum(long long local_value) const;
    double min(double local_value) const;
    double max(double local_value) const;
    long long min(long long local_value) const;
    long long max(long long local_value) const;
    void barrier() const;
    mfem::MemoryType memoryType() const { return device_->GetMemoryType(); }
    void print() const;

private:
    std::string device_configuration_;
    std::string device_policy_;
    std::vector<int> configured_device_ids_;
    std::string mpi_library_version_;
    std::string processor_name_;
    std::unique_ptr<mfem::Device> device_;
    MPI_Comm communicator_ = MPI_COMM_NULL;
    MPI_Comm local_communicator_ = MPI_COMM_NULL;
    bool owns_mpi_ = false;
    int rank_ = 0;
    int size_ = 1;
    int local_rank_ = 0;
    int local_size_ = 1;
    int device_id_ = -1;
    int visible_device_count_ = 0;
    int ranks_per_device_ = 0;
};

} // namespace Nexus
