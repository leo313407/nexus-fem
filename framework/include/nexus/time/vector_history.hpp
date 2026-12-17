#pragma once

#include "mfem.hpp"

#include <cstddef>
#include <filesystem>
#include <vector>

namespace Nexus {

class VectorHistory {
public:
    explicit VectorHistory(std::size_t capacity = 3);

    void initialize(const mfem::Vector& current);
    void captureAccepted(const mfem::Vector& current);
    void accept(const mfem::Vector& current);
    void reject(mfem::Vector& current) const;
    void restore(std::vector<mfem::Vector> history, const mfem::Vector& current);

    std::size_t size() const { return history_.size(); }
    std::size_t capacity() const { return capacity_; }
    const mfem::Vector& at(std::size_t index) const { return history_.at(index); }
    const std::vector<mfem::Vector>& values() const { return history_; }

private:
    std::size_t capacity_;
    std::vector<mfem::Vector> history_;
    mfem::Vector accepted_;
};

void saveVectorState(const std::filesystem::path& path, const mfem::Vector& vector);
mfem::Vector loadVectorState(const std::filesystem::path& path, int expected_size);

} // namespace Nexus
