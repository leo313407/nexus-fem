#include "nexus/solver/linearization_audit.hpp"
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <cmath>
#include "nexus/runtime/performance.hpp"
#include <chrono>
namespace Nexus {
void writeLinearizationAudit(GroupLinearization& equation,const mfem::Vector& base,
    const mfem::Array<int>& essential,mfem::Solver* pc,const mfem::Operator& approximate,
    const mfem::Vector& diagonal,MPI_Comm comm) {
    const char* dir=std::getenv("NEXUS_LINEARIZATION_AUDIT_DIR");if(!dir)return;
    int size;MPI_Comm_size(comm,&size);if(size!=1)throw std::runtime_error("Linearization audit requires one rank");
    const std::filesystem::path path(dir);std::filesystem::create_directories(path);
    auto save=[&](const char* name,const mfem::Vector& v){std::ofstream out(path/(std::string(name)+".vec"));out<<std::setprecision(17);const auto* p=v.HostRead();for(int i=0;i<v.Size();++i)out<<p[i]<<'\n';if(!out)throw std::runtime_error("Cannot write audit vector");};
    mfem::Vector direction(base.Size()),r,j,a,p(base.Size());direction.UseDevice(true);auto* d=direction.Write();
    mfem::forall(base.Size(),[=] MFEM_HOST_DEVICE(int i){d[i]=sin(.17*(i+1));});direction.SetSubVector(essential,0.0);
    if(!equation.residual(base,EvaluationPoint::NewtonBase,r))throw std::runtime_error("Invalid audit base");r.SetSubVector(essential,0.0);
    equation.analyticAction(direction,j);j.SetSubVector(essential,0.0);
    mfem::ConstrainedOperator constrained(const_cast<mfem::Operator*>(&approximate),essential);
    a.SetSize(base.Size());a.UseDevice(true);constrained.Mult(direction,a);
    if(pc)pc->Mult(direction,p);else p=direction;
    save("base",base);save("direction",direction);save("residual",r);save("jvp",j);save("approximate_action",a);save("diagonal",diagonal);save("preconditioner_action",p);
    // Separate opt-in experiment. Reuse identical base/direction/constraints and
    // the actual PC after solver binding. Timings are never normal App timings.
    if (const char* count_text = std::getenv("NEXUS_FIXED_BASE_REPLAY")) {
        if (Performance::enabled()) throw std::runtime_error("Replay requires profiling disabled");
        const int count = std::stoi(count_text);
        if (count < 10 || count > 100000) throw std::runtime_error("Replay count must be 10..100000");
        auto measure = [&](auto operation) {
            for (int i = 0; i < 10; ++i) operation();
            Performance::sync();
            const auto start = std::chrono::steady_clock::now();
            for (int i = 0; i < count; ++i) operation();
            Performance::sync();
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() / count;
        };
        const double residual_seconds = measure([&] {
            if (!equation.residual(base, EvaluationPoint::Trial, r))
                throw std::runtime_error("Invalid replay residual");
            r.SetSubVector(essential, 0.0);
        });
        const double jvp_seconds = measure([&] {
            equation.analyticAction(direction, j); j.SetSubVector(essential, 0.0);
        });
        const double approximate_seconds = measure([&] { constrained.Mult(direction, a); });
        const double pc_seconds = measure([&] { if (pc) pc->Mult(direction, p); else p = direction; });
        save("replayed_residual", r); save("replayed_jvp", j);
        save("replayed_approximate_action", a); save("replayed_preconditioner_action", p);
        std::ofstream replay(path / "replay.json");
        replay << std::setprecision(17) << "{\"warmup\":10,\"repeats\":" << count
               << ",\"residual_seconds\":" << residual_seconds
               << ",\"jvp_seconds\":" << jvp_seconds
               << ",\"approximate_seconds\":" << approximate_seconds
               << ",\"preconditioner_seconds\":" << pc_seconds << "}";
    }
    mfem::OperatorJacobiSmoother inverse(diagonal,essential,1.0);mfem::ProductOperator scaled(&inverse,&constrained,false,false);
    mfem::PowerMethod power(comm);mfem::Vector ev(base.Size());const double spectral=power.EstimateLargestEigenvalue(scaled,ev,10,1e-8,12345);
    std::ofstream metadata(path/"settings.json");metadata<<std::setprecision(17)<<"{\"spectral_estimate_reconstructed\":"<<spectral<<",\"power_iterations\":10,\"power_tolerance\":1e-8,\"power_seed\":12345,\"essential_count\":"<<essential.Size()<<"}";
}
}
