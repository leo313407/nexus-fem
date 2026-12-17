#include "nexus/time/vector_history.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace Nexus {

VectorHistory::VectorHistory(std::size_t capacity) : capacity_(capacity)
{
    if (capacity_ == 0) { throw std::runtime_error("Vector history capacity must be positive"); }
}

void VectorHistory::initialize(const mfem::Vector& current)
{
    history_.assign(1, mfem::Vector(current));
    accepted_ = current;
}

void VectorHistory::captureAccepted(const mfem::Vector& current)
{
    accepted_ = current;
}

void VectorHistory::accept(const mfem::Vector& current)
{
    history_.insert(history_.begin(), mfem::Vector(current));
    if (history_.size() > capacity_) { history_.resize(capacity_); }
    accepted_ = current;
}

void VectorHistory::reject(mfem::Vector& current) const
{
    if (accepted_.Size() != current.Size()) {
        throw std::runtime_error("Cannot reject a vector state before capturing an accepted state");
    }
    current = accepted_;
}

void VectorHistory::restore(std::vector<mfem::Vector> history,
                            const mfem::Vector& current)
{
    if (history.empty() || history.size() > capacity_) {
        throw std::runtime_error("Restored vector history has an invalid length");
    }
    for (const auto& state : history) {
        if (state.Size() != current.Size()) {
            throw std::runtime_error("Restored vector history has an incompatible vector size");
        }
    }
    history_ = std::move(history);
    accepted_ = current;
}

void saveVectorState(const std::filesystem::path& path, const mfem::Vector& vector)
{
    std::ofstream output(path);
    if (!output) { throw std::runtime_error("Cannot write vector state: " + path.string()); }
    output << vector.Size() << '\n' << std::setprecision(17);
    const auto* values = vector.HostRead();
    for (int i = 0; i < vector.Size(); ++i) { output << values[i] << '\n'; }
    output.close();
    if (!output) { throw std::runtime_error("Cannot finish vector state: " + path.string()); }
}

mfem::Vector loadVectorState(const std::filesystem::path& path, int expected_size)
{
    std::ifstream input(path);
    int size = -1;
    input >> size;
    if (!input || size != expected_size) {
        throw std::runtime_error("Invalid vector state: " + path.string());
    }
    mfem::Vector result(size);
    for (int i = 0; i < size; ++i) { input >> result[i]; }
    if (!input) { throw std::runtime_error("Truncated vector state: " + path.string()); }
    return result;
}

} // namespace Nexus
