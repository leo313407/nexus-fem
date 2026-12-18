nexus_add_application(nexus_navier_mms MODULES NavierStokes)
nexus_add_application(nexus_flow_thermal MODULES NavierStokes HeatTransfer)
nexus_add_application(nexus_three_system
    MODULES Diffusion Neutronics NavierStokes HeatTransfer)
nexus_add_application(nexus_stokes MODULES NavierStokes)
nexus_add_application(nexus_darcy MODULES PorousFlow)


add_executable(nexus_equation_plan framework/tests/equation_plan.cpp)
target_link_libraries(nexus_equation_plan PRIVATE Nexus::Framework)
nexus_configure_library(nexus_equation_plan)
if(BUILD_TESTING)
    add_test(NAME nexus_equation_plan_cpu COMMAND nexus_equation_plan cpu)
    add_test(NAME nexus_equation_plan_cpu_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_equation_plan> cpu)
    if(MFEM_USE_CUDA)
        add_test(NAME nexus_equation_plan_cuda COMMAND nexus_equation_plan cuda)
        add_test(NAME nexus_equation_plan_cuda_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_equation_plan> cuda)
        set_tests_properties(nexus_equation_plan_cuda nexus_equation_plan_cuda_mpi2 PROPERTIES RUN_SERIAL TRUE LABELS "platform;cuda")
    endif()
endif()

add_executable(nexus_material_library_providers materiallibrary/tests/material_library_providers.cpp)
nexus_configure_executable(nexus_material_library_providers)
target_link_libraries(nexus_material_library_providers PRIVATE Nexus::MaterialLibrary)
add_test(NAME nexus_material_library_providers COMMAND nexus_material_library_providers cpu)
if(MFEM_USE_CUDA)
    add_test(NAME nexus_material_library_providers_cuda COMMAND nexus_material_library_providers cuda)
    set_tests_properties(nexus_material_library_providers_cuda PROPERTIES RUN_SERIAL TRUE LABELS "material;analytic;table;cuda")
endif()

add_executable(nexus_transfer_nonmatching framework/tests/transfer_nonmatching.cpp)
target_link_libraries(nexus_transfer_nonmatching PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_transfer_nonmatching)

add_executable(nexus_transfer_global_integral_mpi framework/tests/transfer_global_integral_mpi.cpp)
target_link_libraries(nexus_transfer_global_integral_mpi PRIVATE
    nexus_framework)
nexus_configure_executable(nexus_transfer_global_integral_mpi)

add_executable(nexus_transfer_partial_overlap framework/tests/transfer_partial_overlap.cpp)
target_link_libraries(nexus_transfer_partial_overlap PRIVATE
    nexus_framework)
nexus_configure_executable(nexus_transfer_partial_overlap)

add_executable(nexus_transfer_boundary_trace framework/tests/transfer_boundary_trace.cpp)
target_link_libraries(nexus_transfer_boundary_trace PRIVATE
    nexus_framework)
nexus_configure_executable(nexus_transfer_boundary_trace)

add_executable(nexus_navier_hypre_policy modules/navier_stokes/tests/navier_hypre_policy.cpp)
target_include_directories(nexus_navier_hypre_policy PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/include")
target_link_libraries(nexus_navier_hypre_policy PRIVATE
    nexus_navier_stokes)
nexus_configure_executable(nexus_navier_hypre_policy)

add_executable(nexus_navier_free_slip modules/navier_stokes/tests/free_slip.cpp)
target_include_directories(nexus_navier_free_slip PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/include")
target_link_libraries(nexus_navier_free_slip PRIVATE Nexus::NavierStokes)
nexus_configure_executable(nexus_navier_free_slip)

add_executable(nexus_dependency_smoke framework/tests/dependency_smoke.cpp)
target_link_libraries(nexus_dependency_smoke PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_dependency_smoke)

add_executable(nexus_scalar_coefficient framework/tests/scalar_coefficient.cpp)
target_link_libraries(nexus_scalar_coefficient PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_scalar_coefficient)

add_executable(nexus_regional_time_coefficient framework/tests/regional_time_coefficient.cpp)
target_link_libraries(nexus_regional_time_coefficient PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_regional_time_coefficient)

add_executable(nexus_stokes_schur modules/navier_stokes/tests/stokes_schur.cpp)
target_link_libraries(nexus_stokes_schur PRIVATE Nexus::NavierStokes)
nexus_configure_executable(nexus_stokes_schur)

add_executable(nexus_state_integrity framework/tests/state_integrity.cpp)
target_link_libraries(nexus_state_integrity PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_state_integrity)

find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_test(NAME nexus_material_config_matrix
    COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_material_config.py"
    --nexus $<TARGET_FILE:nexus> --case "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-energy.json"
    --mesh "${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer.mesh"
    --output "${CMAKE_CURRENT_BINARY_DIR}/test-results/material-config")
set_tests_properties(nexus_material_config_matrix PROPERTIES TIMEOUT 180 RUN_SERIAL TRUE LABELS "material;config;negative;templates")

add_executable(nexus_material_framework_link framework/tests/material_framework_link.cpp)
target_link_libraries(nexus_material_framework_link PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_material_framework_link)
add_test(NAME nexus_material_framework_link COMMAND nexus_material_framework_link)
set_tests_properties(nexus_material_framework_link PROPERTIES LABELS "material;architecture;registration")

add_executable(nexus_material_contracts framework/tests/material_contracts.cpp)
target_link_libraries(nexus_material_contracts PRIVATE Nexus::Framework Nexus::MaterialLibrary)
nexus_configure_executable(nexus_material_contracts)
foreach(material_device cpu cuda)
    if(material_device STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
        continue()
    endif()
    add_test(NAME nexus_material_contracts_${material_device} COMMAND nexus_material_contracts --device ${material_device})
    set_tests_properties(nexus_material_contracts_${material_device} PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" TIMEOUT 180 RUN_SERIAL TRUE LABELS "material;contracts;cache;lifecycle;${material_device}")
    if(MPIEXEC_EXECUTABLE)
        add_test(NAME nexus_material_contracts_${material_device}_mpi2 COMMAND "${MPIEXEC_EXECUTABLE}" -n 2 $<TARGET_FILE:nexus_material_contracts> --device ${material_device})
        set_tests_properties(nexus_material_contracts_${material_device}_mpi2 PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" TIMEOUT 120 RUN_SERIAL TRUE LABELS "material;contracts;mpi;${material_device}")
    endif()
endforeach()

add_executable(nexus_material_platform framework/tests/material_platform.cpp)
target_link_libraries(nexus_material_platform PRIVATE Nexus::Framework Nexus::MaterialLibrary)
nexus_configure_executable(nexus_material_platform)
add_test(NAME nexus_material_platform COMMAND nexus_material_platform)
set_tests_properties(nexus_material_platform PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")

add_executable(nexus_material_qualification framework/tests/material_qualification.cpp)
target_link_libraries(nexus_material_qualification PRIVATE Nexus::Framework Nexus::MaterialLibrary)
nexus_configure_executable(nexus_material_qualification)
add_test(NAME nexus_material_qualification_cpu
    COMMAND nexus_material_qualification --device cpu)
set_tests_properties(nexus_material_qualification_cpu PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    LABELS "material;qualification;contracts;cache;cpu"
    TIMEOUT 120)

add_executable(nexus_material_diffusion_benchmark framework/tests/material_diffusion_benchmark.cpp)
target_link_libraries(nexus_material_diffusion_benchmark PRIVATE Nexus::Framework Nexus::MaterialLibrary)
nexus_configure_executable(nexus_material_diffusion_benchmark)
add_executable(nexus_material_state_lag framework/tests/material_state_lag.cpp)
target_link_libraries(nexus_material_state_lag PRIVATE Nexus::Framework Nexus::MaterialLibrary)
nexus_configure_executable(nexus_material_state_lag)
add_test(NAME nexus_material_state_lag_cpu
    COMMAND nexus_material_state_lag --device cpu)
set_tests_properties(nexus_material_state_lag_cpu PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    LABELS "material;state;lag;kt;host-staged;cpu"
    TIMEOUT 180 RUN_SERIAL TRUE)
add_test(NAME nexus_material_diffusion_cpu_full
    COMMAND nexus_material_diffusion_benchmark --device cpu --assembly full --repeats 5)
set_tests_properties(nexus_material_diffusion_cpu_full PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    LABELS "material;diffusion;analytic;cpu;full;baseline"
    TIMEOUT 180 RUN_SERIAL TRUE)
add_test(NAME nexus_material_diffusion_cpu_pa
    COMMAND nexus_material_diffusion_benchmark --device cpu --assembly partial --repeats 5)
set_tests_properties(nexus_material_diffusion_cpu_pa PROPERTIES
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    LABELS "material;diffusion;analytic;cpu;pa;baseline"
    TIMEOUT 180 RUN_SERIAL TRUE)
add_executable(nexus_picard_lifecycle framework/tests/picard_lifecycle.cpp)
target_link_libraries(nexus_picard_lifecycle PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_picard_lifecycle)

add_executable(nexus_solve_group framework/tests/solve_group.cpp)
add_executable(nexus_local_ilu framework/tests/local_ilu.cpp)
add_executable(nexus_pseudo_stop_order framework/tests/pseudo_stop_order.cpp)
target_link_libraries(nexus_pseudo_stop_order PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_pseudo_stop_order)
target_link_libraries(nexus_local_ilu PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_local_ilu)
target_link_libraries(nexus_solve_group PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_solve_group)
add_executable(nexus_fixed_step_bdf framework/tests/fixed_step_bdf.cpp)
target_link_libraries(nexus_fixed_step_bdf PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_fixed_step_bdf)
add_executable(nexus_time_snap_restart framework/tests/time_snap_restart.cpp)
target_link_libraries(nexus_time_snap_restart PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_time_snap_restart)

add_executable(nexus_eigen_solver framework/tests/eigen_solver.cpp)
target_link_libraries(nexus_eigen_solver PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_eigen_solver)

add_executable(nexus_compare_fields tools/compare_mfem_fields.cpp)
target_link_libraries(nexus_compare_fields PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_compare_fields)

add_executable(nexus_interface_flux modules/neutronics/tests/interface_flux.cpp)
target_include_directories(nexus_interface_flux PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/include")
target_link_libraries(nexus_interface_flux PRIVATE Nexus::Neutronics)
nexus_configure_executable(nexus_interface_flux)

add_executable(nexus_block_algebra framework/tests/block_algebra.cpp)
target_link_libraries(nexus_block_algebra PRIVATE Nexus::Framework)
if(MFEM_USE_CUDA)
    target_link_libraries(nexus_block_algebra PRIVATE CUDA::cudart)
endif()
nexus_configure_executable(nexus_block_algebra)

add_executable(nexus_block_platform modules/porous_flow/tests/block_platform.cpp)
target_link_libraries(nexus_block_platform PRIVATE Nexus::PorousFlow)
nexus_configure_executable(nexus_block_platform)

if(EXISTS "${NEXUS_MFEM_SOURCE_ROOT}/examples/ex5.cpp")
    add_executable(nexus_mfem_ex5_reference "${NEXUS_MFEM_SOURCE_ROOT}/examples/ex5.cpp")
    target_link_libraries(nexus_mfem_ex5_reference PRIVATE mfem MPI::MPI_CXX)
    if(MFEM_USE_CUDA)
        target_link_libraries(nexus_mfem_ex5_reference PRIVATE CUDA::cudart)
    endif()
    nexus_configure_executable(nexus_mfem_ex5_reference)
else()
    message(STATUS "Skipping optional nexus_mfem_ex5_reference (set NEXUS_MFEM_SOURCE_ROOT to MFEM source tree to enable)")
endif()

# Build the MFEM Navier MMS miniapp as an independent numerical reference. It
# uses the 4.9-compatible solver sources but no NEXUS platform/module library.
add_executable(nexus_mfem_navier_reference
    modules/navier_stokes/tests/reference/mfem_navier_mms.cpp
    "${NEXUS_NAVIER_SOURCE}")
target_include_directories(nexus_mfem_navier_reference PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/include"
    ${MPI_CXX_INCLUDE_DIRS}
    "${NEXUS_MPI_INCLUDE_DIR}")
target_link_libraries(nexus_mfem_navier_reference PRIVATE mfem MPI::MPI_CXX)
if(MFEM_USE_CUDA)
    target_link_libraries(nexus_mfem_navier_reference PRIVATE CUDA::cudart)
endif()
nexus_configure_executable(nexus_mfem_navier_reference)
