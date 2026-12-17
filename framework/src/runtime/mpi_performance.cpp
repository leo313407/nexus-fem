// MPI profiling interface covers framework AND numerical-library collectives.
// Timings are host call durations (wait time included), not additive network cost.
#include <mpi.h>
#include "nexus/runtime/performance.hpp"
extern "C" int MPI_Allreduce(const void* s,void* r,int n,MPI_Datatype t,MPI_Op op,MPI_Comm c) {
    Nexus::PerformanceScope scope("communication.allreduce",false);return PMPI_Allreduce(s,r,n,t,op,c);
}
extern "C" int MPI_Allgather(const void* s,int n,MPI_Datatype t,void* r,int m,MPI_Datatype u,MPI_Comm c) {
    Nexus::PerformanceScope scope("communication.allgather",false);return PMPI_Allgather(s,n,t,r,m,u,c);
}
extern "C" int MPI_Alltoallv(const void* s,const int* n,const int* d,MPI_Datatype t,void* r,const int* m,const int* e,MPI_Datatype u,MPI_Comm c) {
    Nexus::PerformanceScope scope("communication.alltoallv",false);return PMPI_Alltoallv(s,n,d,t,r,m,e,u,c);
}
extern "C" int MPI_Waitall(int n,MPI_Request* r,MPI_Status* s) {
    Nexus::PerformanceScope scope("communication.waitall",false);return PMPI_Waitall(n,r,s);
}
extern "C" int MPI_Wait(MPI_Request* r,MPI_Status* s) {
    Nexus::PerformanceScope scope("communication.wait",false);return PMPI_Wait(r,s);
}
