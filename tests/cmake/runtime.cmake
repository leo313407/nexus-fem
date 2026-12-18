    add_test(NAME nexus_transfer_nonmatching_cpu
        COMMAND nexus_transfer_nonmatching --device cpu --conservation none)
    set_tests_properties(nexus_transfer_nonmatching_cpu PROPERTIES
        LABELS "coupling;transfer;cpu")

    add_test(NAME nexus_transfer_conservative_cpu
        COMMAND nexus_transfer_nonmatching --device cpu --conservation global_integral)
    set_tests_properties(nexus_transfer_conservative_cpu PROPERTIES
        LABELS "coupling;transfer;conservation;cpu")

    function(nexus_add_case_test name case_file device mode)
        set(case_executable $<TARGET_FILE:nexus>)
        set(case_path "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/${case_file}")
        if(mode STREQUAL "thermal")
            set(case_path "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/${case_file}")
        elseif(mode STREQUAL "navier")
            set(case_executable $<TARGET_FILE:nexus_navier_mms>)
            set(case_path "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/${case_file}")
        elseif(mode STREQUAL "stokes")
            set(case_executable $<TARGET_FILE:nexus_stokes>)
            set(case_path "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/${case_file}")
        elseif(mode STREQUAL "two_mesh")
            set(case_executable $<TARGET_FILE:nexus_flow_thermal>)
            set(case_path "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/${case_file}")
        elseif(mode STREQUAL "three_system")
            set(case_executable $<TARGET_FILE:nexus_three_system>)
        endif()
        add_test(NAME ${name}
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=${case_executable}
                -DCASE=${case_path}
                -DOUTPUT=${TEST_OUTPUT}/${name}
                -DDEVICE=${device} -DMODE=${mode}
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_case.cmake")
        set_tests_properties(${name} PROPERTIES LABELS "transient;${device};${mode}" TIMEOUT 60)
    endfunction()

    nexus_add_case_test(nexus_transient_thermal_mms_cpu
        transient-thermal-mms.yaml cpu thermal)
    nexus_add_case_test(nexus_navier_mms_cpu
        navier-mms.yaml cpu navier)
    nexus_add_case_test(nexus_stokes_block_cpu
        stokes-block.yaml cpu stokes)
    nexus_add_case_test(nexus_navier_thermal_two_mesh_cpu
        navier-thermal-two-mesh.yaml cpu two_mesh)
    set_tests_properties(nexus_navier_thermal_two_mesh_cpu PROPERTIES RUN_SERIAL TRUE)
    nexus_add_case_test(nexus_three_system_cpu
        neutronics-navier-thermal-three-system.yaml cpu three_system)

    add_test(NAME nexus_bdf3_checkpoint_restart
        COMMAND "${CMAKE_COMMAND}"
            -DNEXUS=$<TARGET_FILE:nexus>
            -DSEED_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-two-mesh.yaml
            -DCONTINUOUS_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-continuous.yaml
            -DRESTART_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-restart.yaml
            -DOUTPUT=${TEST_OUTPUT}/bdf3-checkpoint-restart
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_checkpoint_restart.cmake")
    set_tests_properties(nexus_bdf3_checkpoint_restart PROPERTIES
        LABELS "transient;time;checkpoint;restart;bdf3" TIMEOUT 120 RUN_SERIAL TRUE)

    add_test(NAME nexus_cfl_step_rejection
        COMMAND "${CMAKE_COMMAND}"
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-cfl-reject.yaml
            -DOUTPUT=${TEST_OUTPUT}/cfl-step-rejection
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_step_rejection.cmake")
    set_tests_properties(nexus_cfl_step_rejection PROPERTIES
        LABELS "transient;time;rejection;cfl" TIMEOUT 60)

    add_test(NAME nexus_invalid_transient_time
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/invalid-transient-time.yaml")
    set_tests_properties(nexus_invalid_transient_time PROPERTIES
         LABELS "transient;time;validation")
    add_test(NAME nexus_invalid_transient_unreachable
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/invalid-transient-unreachable.yaml")
    set_tests_properties(nexus_invalid_transient_unreachable PROPERTIES
         LABELS "qualification;time;validation")
    add_test(NAME nexus_invalid_transient_restart
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/invalid-transient-restart.yaml")
    set_tests_properties(nexus_invalid_transient_restart PROPERTIES
         LABELS "transient;time;restart;validation")

    add_test(NAME nexus_framework_module_boundary
        COMMAND "${CMAKE_COMMAND}"
            -DNAVIER_APP=$<TARGET_FILE:nexus_navier_mms>
            -DNAVIER_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-mms.yaml
            -DTHERMAL_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/transient-thermal-mms.yaml
            -DPLATFORM_ARCHIVE=$<TARGET_FILE:nexus_framework>
            -DNM=${CMAKE_NM}
            -DOUTPUT=${TEST_OUTPUT}/platform-module-boundary
            -DSOURCE_ROOT=${CMAKE_CURRENT_SOURCE_DIR}
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_architecture_boundary.cmake")
    set_tests_properties(nexus_framework_module_boundary PROPERTIES
        LABELS "transient;architecture;modules;application" TIMEOUT 60)

    add_test(NAME nexus_qualification_mpi_identity
        COMMAND "${CMAKE_COMMAND}"
            -DMPIEXEC=${MPIEXEC_EXECUTABLE}
            -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/transient-thermal-mms.yaml
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_mpi_identity.cmake")
    set_tests_properties(nexus_qualification_mpi_identity PROPERTIES
        LABELS "qualification;mpi;runtime" TIMEOUT 30)

    add_test(NAME nexus_qualification_glvis_parallel_mpi2
        COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_glvis_parallel.py"
            --mpiexec "${MPIEXEC_EXECUTABLE}"
            --numproc-flag=${MPIEXEC_NUMPROC_FLAG}
            --nexus $<TARGET_FILE:nexus>
            --case "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/glvis-parallel-smoke.yaml"
            --output "${TEST_OUTPUT}/glvis-parallel-mpi2"
            --port 19917)
    set_tests_properties(nexus_qualification_glvis_parallel_mpi2 PROPERTIES
        LABELS "qualification;mpi;visualization" TIMEOUT 60 RUN_SERIAL TRUE)

    add_test(NAME nexus_qualification_vtk_output
        COMMAND "${CMAKE_COMMAND}"
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/vtk-output-smoke.yaml
            -DOUTPUT=${TEST_OUTPUT}/vtk-output
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_vtk_output.cmake")
    set_tests_properties(nexus_qualification_vtk_output PROPERTIES
        LABELS "qualification;visualization;vtk;transient" TIMEOUT 60)

    add_test(NAME nexus_qualification_vtk_parallel_mpi2
        COMMAND "${CMAKE_COMMAND}"
            -DMPIEXEC=${MPIEXEC_EXECUTABLE}
            -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/vtk-output-smoke.yaml
            -DOUTPUT=${TEST_OUTPUT}/vtk-output-mpi2
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_vtk_parallel.cmake")
    set_tests_properties(nexus_qualification_vtk_parallel_mpi2 PROPERTIES
        LABELS "qualification;mpi;visualization;vtk;transient" TIMEOUT 60 RUN_SERIAL TRUE)

    if(EXISTS "${NEXUS_MFEM_SOURCE_ROOT}/data/inline-quad.mesh")
        add_test(NAME nexus_qualification_command_line
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/transient-thermal-mms.yaml
                -DMFEM_MESH=${NEXUS_MFEM_SOURCE_ROOT}/data/inline-quad.mesh
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_command_line.cmake")
        set_tests_properties(nexus_qualification_command_line PROPERTIES
            LABELS "qualification;platform;cli" TIMEOUT 30)
    endif()

    add_test(NAME nexus_qualification_checkpoint_restart_mpi2
        COMMAND "${CMAKE_COMMAND}"
            -DNEXUS=$<TARGET_FILE:nexus>
            -DSEED_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-two-mesh.yaml
            -DCONTINUOUS_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-continuous.yaml
            -DRESTART_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-restart.yaml
            -DOUTPUT=${TEST_OUTPUT}/qualification-checkpoint-restart-mpi2
            -DMPIEXEC=${MPIEXEC_EXECUTABLE}
            -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
            -DNPROCS=2
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_checkpoint_restart.cmake")
    set_tests_properties(nexus_qualification_checkpoint_restart_mpi2 PROPERTIES
        LABELS "qualification;mpi;time;checkpoint;restart" TIMEOUT 180 RUN_SERIAL TRUE)

    add_test(NAME nexus_state_integrity_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
                "$<TARGET_FILE:nexus_state_integrity>"
                "${TEST_OUTPUT}/state-integrity-state-integrity")
    set_tests_properties(nexus_state_integrity_mpi2 PROPERTIES
        LABELS "qualification;state;mpi;checkpoint;field" TIMEOUT 60 RUN_SERIAL TRUE)

    foreach(nprocs 2 4)
        add_test(NAME nexus_picard_lifecycle_mpi${nprocs}
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${nprocs}
                    "$<TARGET_FILE:nexus_picard_lifecycle>"
                    "${TEST_OUTPUT}/picard-lifecycle-picard-lifecycle-mpi${nprocs}")
        set_tests_properties(nexus_picard_lifecycle_mpi${nprocs} PROPERTIES
            LABELS "qualification;picard;mpi;picard;aitken;fault;rollback;restart;metrics"
            TIMEOUT 60 RUN_SERIAL TRUE)
    endforeach()

    add_test(NAME nexus_interface_flux_coupling_data_path
        COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_coupling_data_path.sh"
                "$<TARGET_FILE:nexus_interface_flux>"
                "$<TARGET_FILE:nexus_three_system>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/neutronics-navier-thermal-three-system.yaml"
                "${MPIEXEC_EXECUTABLE}"
                "${TEST_OUTPUT}/interface-flux-coupling-data-path")
    set_tests_properties(nexus_interface_flux_coupling_data_path PROPERTIES
        LABELS "qualification;interface;coupling;interface;flux;quadrature;cpu;cuda;partial"
        TIMEOUT 240 RUN_SERIAL TRUE)

    add_test(NAME nexus_pressure_service_pressure_upgrade
        COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_pressure_service.sh"
                "$<TARGET_FILE:nexus_dependency_smoke>"
                "$<TARGET_FILE:nexus_stokes_schur>"
                "$<TARGET_FILE:nexus_navier_hypre_policy>"
                "$<TARGET_FILE:nexus_stokes>"
                "$<TARGET_FILE:nexus_darcy>"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/stokes-block.yaml"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-small.yaml"
                "${MPIEXEC_EXECUTABLE}"
                "${TEST_OUTPUT}/pressure-service-pressure-upgrade"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/stokes-pressure-sequence.yaml")
    set_tests_properties(nexus_pressure_service_pressure_upgrade PROPERTIES
        LABELS "qualification;pressure;pressure;block;stokes;schur;hypre;compat;cpu;cuda"
        TIMEOUT 180 RUN_SERIAL TRUE
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")

    add_test(NAME nexus_qualification_collective_rejection_mpi2
        COMMAND "${CMAKE_COMMAND}"
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-cfl-reject.yaml
            -DOUTPUT=${TEST_OUTPUT}/qualification-collective-rejection-mpi2
            -DMPIEXEC=${MPIEXEC_EXECUTABLE}
            -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
            -DNPROCS=2
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_step_rejection.cmake")
    set_tests_properties(nexus_qualification_collective_rejection_mpi2 PROPERTIES
        LABELS "qualification;mpi;time;rejection" TIMEOUT 90)

    add_test(NAME nexus_qualification_global_integral_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
                "$<TARGET_FILE:nexus_transfer_global_integral_mpi>" --device cpu)
    set_tests_properties(nexus_qualification_global_integral_mpi2 PROPERTIES
        LABELS "qualification;mpi;transfer;conservation" TIMEOUT 60)

    foreach(nprocs 2 4)
        add_test(NAME nexus_qualification_three_system_cpu_mpi${nprocs}
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus_three_system>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/neutronics-navier-thermal-three-system.yaml
                -DOUTPUT=${TEST_OUTPUT}/qualification-three-system-cpu-mpi${nprocs}
                -DDEVICE=cpu -DMODE=three_system_distributed
                -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                -DNPROCS=${nprocs}
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_case.cmake")
        set_tests_properties(nexus_qualification_three_system_cpu_mpi${nprocs} PROPERTIES
            LABELS "qualification;mpi;three_system;neutron;cpu" TIMEOUT 120)
    endforeach()

    add_test(NAME nexus_qualification_partial_overlap_cpu
        COMMAND nexus_transfer_partial_overlap --device cpu)
    set_tests_properties(nexus_qualification_partial_overlap_cpu PROPERTIES
        LABELS "qualification;transfer;partial-overlap;cpu" TIMEOUT 30)

    add_test(NAME nexus_qualification_boundary_trace_cpu
        COMMAND nexus_transfer_boundary_trace --device cpu)
    set_tests_properties(nexus_qualification_boundary_trace_cpu PROPERTIES
        LABELS "qualification;transfer;boundary;trace;cpu" TIMEOUT 30)

    if(MFEM_USE_CUDA)
        add_test(NAME nexus_qualification_partial_overlap_cuda
            COMMAND nexus_transfer_partial_overlap --device cuda)
        set_tests_properties(nexus_qualification_partial_overlap_cuda PROPERTIES
            LABELS "qualification;transfer;partial-overlap;cuda" TIMEOUT 30)
        add_test(NAME nexus_qualification_boundary_trace_cuda
            COMMAND nexus_transfer_boundary_trace --device cuda)
        set_tests_properties(nexus_qualification_boundary_trace_cuda PROPERTIES
            LABELS "qualification;transfer;boundary;trace;cuda" TIMEOUT 30)
        add_test(NAME nexus_qualification_navier_hypre_policy_cuda
            COMMAND nexus_navier_hypre_policy)
        set_tests_properties(nexus_qualification_navier_hypre_policy_cuda PROPERTIES
            LABELS "qualification;navier;hypre;cuda;policy" TIMEOUT 60 RUN_SERIAL TRUE)
        add_test(NAME nexus_qualification_three_system_cuda_shared_mpi2
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus_three_system>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/neutronics-navier-thermal-three-system.yaml
                -DOUTPUT=${TEST_OUTPUT}/qualification-three-system-cuda-shared-mpi2
                -DDEVICE=cuda -DDEVICE_POLICY=round_robin_shared
                -DMODE=three_system_distributed
                -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                -DNPROCS=2
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_case.cmake")
        set_tests_properties(nexus_qualification_three_system_cuda_shared_mpi2 PROPERTIES
            LABELS "qualification;mpi;three_system;neutron;cuda;shared_gpu" TIMEOUT 120
            RUN_SERIAL TRUE)
        add_test(NAME nexus_cuda_mms
            COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/mms.yaml"
                            --device cuda --output "${TEST_OUTPUT}/mms-cuda")
        set_tests_properties(nexus_cuda_mms PROPERTIES LABELS "solver;cuda;mms")
        add_test(NAME nexus_named_coefficients_cuda
            COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/named-coefficients.yaml"
                            --device cuda --output "${TEST_OUTPUT}/named-coefficients-cuda")
        set_tests_properties(nexus_named_coefficients_cuda PROPERTIES
            LABELS "platform;coefficient;kernel;boundary;cuda" RUN_SERIAL TRUE)
        add_test(NAME nexus_time_coefficients_cuda
            COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/time-coefficients.yaml"
                            --device cuda --output "${TEST_OUTPUT}/time-coefficients-cuda")
        set_tests_properties(nexus_time_coefficients_cuda PROPERTIES
            LABELS "platform;coefficient;kernel;boundary;transient;cuda" RUN_SERIAL TRUE)
        add_test(NAME nexus_cuda_coupled
            COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/examples/multiphysics/coupled-small.yaml"
                            --device cuda --output "${TEST_OUTPUT}/coupled-cuda")
        set_tests_properties(nexus_cuda_coupled PROPERTIES LABELS "solver;coupling;cuda")

        add_test(NAME nexus_mms_convergence_cuda
            COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_mms_convergence.sh"
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests"
                    "${TEST_OUTPUT}/mms-convergence-cuda" cuda)
        set_tests_properties(nexus_mms_convergence_cuda PROPERTIES
            LABELS "solver;cuda;mms;convergence")

        add_test(NAME nexus_transfer_nonmatching_cuda
            COMMAND nexus_transfer_nonmatching --device cuda --conservation none)
        set_tests_properties(nexus_transfer_nonmatching_cuda PROPERTIES
            LABELS "coupling;transfer;cuda")

        add_test(NAME nexus_transfer_conservative_cuda
            COMMAND nexus_transfer_nonmatching --device cuda --conservation global_integral)
        set_tests_properties(nexus_transfer_conservative_cuda PROPERTIES
            LABELS "coupling;transfer;conservation;cuda")

        add_test(NAME nexus_darcy_cuda_partial
            COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-small.yaml"
                            --device cuda --output "${TEST_OUTPUT}/darcy-cuda-partial")
        set_tests_properties(nexus_darcy_cuda_partial PROPERTIES
            LABELS "block;darcy;block;cuda")

        add_test(NAME nexus_darcy_essential_flux_cuda
            COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential.yaml"
                            --device cuda --output "${TEST_OUTPUT}/darcy-essential-cuda")
        set_tests_properties(nexus_darcy_essential_flux_cuda PROPERTIES
            LABELS "block;darcy;boundary;cuda")

        add_test(NAME nexus_darcy_essential_flux_cpu_cuda_consistency
            COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_cpu_cuda.sh"
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential.yaml"
                    "${TEST_OUTPUT}/darcy-essential-cpu-cuda" 1)
        set_tests_properties(nexus_darcy_essential_flux_cpu_cuda_consistency PROPERTIES
            LABELS "block;darcy;boundary;cuda;consistency")

        add_test(NAME nexus_darcy_chebyshev_cuda
            COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-chebyshev.yaml"
                            --device cuda --output "${TEST_OUTPUT}/darcy-chebyshev-cuda")
        set_tests_properties(nexus_darcy_chebyshev_cuda PROPERTIES
            LABELS "block;darcy;cuda;preconditioner")

        add_test(NAME nexus_darcy_essential_flux_parallel_cuda
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 1
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential-parallel.yaml"
                    --device cuda --output "${TEST_OUTPUT}/darcy-essential-parallel-cuda")
        set_tests_properties(nexus_darcy_essential_flux_parallel_cuda PROPERTIES
            LABELS "block;darcy;boundary;mpi;parallel;cuda")

        add_test(NAME nexus_darcy_essential_flux_parallel_cuda_mpi2
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential-parallel.yaml"
                    --device cuda --device-policy round_robin_shared
                    --output "${TEST_OUTPUT}/darcy-essential-parallel-cuda-mpi2")
        set_tests_properties(nexus_darcy_essential_flux_parallel_cuda_mpi2 PROPERTIES
            LABELS "block;darcy;boundary;mpi;parallel;cuda" PROCESSORS 2 RUN_SERIAL TRUE TIMEOUT 60)

        add_test(NAME nexus_darcy_parallel_cuda_large
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 1
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/porous_flow/darcy-parallel-large.yaml"
                    --device cuda --output "${TEST_OUTPUT}/darcy-parallel-large-cuda")
        set_tests_properties(nexus_darcy_parallel_cuda_large PROPERTIES
            LABELS "block;darcy;mpi;parallel;cuda;performance" TIMEOUT 120)

        add_test(NAME nexus_darcy_cpu_cuda_consistency
            COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_cpu_cuda.sh"
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-small.yaml"
                    "${TEST_OUTPUT}/darcy-cpu-cuda")
        set_tests_properties(nexus_darcy_cpu_cuda_consistency PROPERTIES
            LABELS "block;darcy;cuda;consistency")

        add_test(NAME nexus_darcy_parallel_cuda_single_rank
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 1
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-parallel.yaml"
                    --device cuda --output "${TEST_OUTPUT}/darcy-parallel-cuda")
        set_tests_properties(nexus_darcy_parallel_cuda_single_rank PROPERTIES
            LABELS "block;darcy;mpi;parallel;cuda")

        add_test(NAME nexus_darcy_scaled_cpu_cuda_consistency
            COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_cpu_cuda.sh"
                    "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-scaled.yaml"
                    "${TEST_OUTPUT}/darcy-scaled-cpu-cuda" 1)
        set_tests_properties(nexus_darcy_scaled_cpu_cuda_consistency PROPERTIES
            LABELS "block;darcy;configuration;cuda;consistency")

        nexus_add_case_test(nexus_transient_thermal_mms_cuda
            transient-thermal-mms.yaml cuda thermal)
        nexus_add_case_test(nexus_navier_mms_cuda
            navier-mms.yaml cuda navier)
        nexus_add_case_test(nexus_stokes_block_cuda
            stokes-block.yaml cuda stokes)
        nexus_add_case_test(nexus_navier_thermal_two_mesh_cuda
            navier-thermal-two-mesh.yaml cuda two_mesh)
        set_tests_properties(nexus_navier_thermal_two_mesh_cuda PROPERTIES RUN_SERIAL TRUE)
        nexus_add_case_test(nexus_three_system_cuda
            neutronics-navier-thermal-three-system.yaml cuda three_system)

        add_test(NAME nexus_navier_cpu_cuda_consistency
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-mms.yaml
                -DOUTPUT=${TEST_OUTPUT}/navier-cpu-cuda-consistency
                -DMODE=navier
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_cpu_cuda.cmake")
        set_tests_properties(nexus_navier_cpu_cuda_consistency PROPERTIES
            LABELS "transient;navier;cpu;cuda;consistency" TIMEOUT 120)

        if(EXISTS "${NEXUS_MFEM_SOURCE_ROOT}/miniapps/fluids/navier")
            add_test(NAME nexus_qualification_navier_long_cpu_cuda
                COMMAND "${CMAKE_COMMAND}"
                    -DNEXUS=$<TARGET_FILE:nexus_navier_mms>
                    -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-mms-long.yaml
                    -DOUTPUT=${TEST_OUTPUT}/qualification-navier-long-cpu-cuda
                    -DMODE=navier_long
                    -DFINAL_TIME=0.1 -DDT=0.001 -DMAX_STEPS=100
                    -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                    -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                    -DREFERENCE=$<TARGET_FILE:nexus_mfem_navier_reference>
                    -DREFERENCE_WORKING_DIRECTORY=${NEXUS_MFEM_SOURCE_ROOT}/miniapps/fluids/navier
                    -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_cpu_cuda.cmake")
            set_tests_properties(nexus_qualification_navier_long_cpu_cuda PROPERTIES
                LABELS "qualification;navier;cpu;cuda;consistency;long;reference" TIMEOUT 240
                RUN_SERIAL TRUE)

            add_test(NAME nexus_qualification_navier_convergence
                COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_navier_convergence.sh"
                    $<TARGET_FILE:nexus_navier_mms>
                    $<TARGET_FILE:nexus_mfem_navier_reference>
                    "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-mms-spatial.yaml"
                    "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-mms-long.yaml"
                    "${MPIEXEC_EXECUTABLE}"
                    "${NEXUS_MFEM_SOURCE_ROOT}/miniapps/fluids/navier"
                    "${TEST_OUTPUT}/qualification-navier-convergence")
            set_tests_properties(nexus_qualification_navier_convergence PROPERTIES
                LABELS "qualification;navier;cpu;cuda;convergence;spatial;temporal;reference"
                TIMEOUT 900 RUN_SERIAL TRUE)
        endif()

        add_test(NAME nexus_qualification_navier_cpu_rank_consistency
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus_navier_mms>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-mms-long.yaml
                -DOUTPUT=${TEST_OUTPUT}/qualification-navier-cpu-ranks
                -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_navier_ranks.cmake")
        set_tests_properties(nexus_qualification_navier_cpu_rank_consistency PROPERTIES
            LABELS "qualification;navier;cpu;mpi;consistency" TIMEOUT 240 RUN_SERIAL TRUE)

        add_test(NAME nexus_qualification_navier_bdf_restart_sequence
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus_flow_thermal>
                -DSEED_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-two-mesh.yaml
                -DCONTINUOUS_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-continuous.yaml
                -DRESTART_CASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-restart.yaml
                -DOUTPUT=${TEST_OUTPUT}/qualification-navier-bdf-restart-sequence
                -DRESTART_SCRIPT=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_checkpoint_restart.cmake
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_navier_restart_orders.cmake")
        set_tests_properties(nexus_qualification_navier_bdf_restart_sequence PROPERTIES
            LABELS "qualification;navier;cpu;checkpoint;restart;bdf1;bdf2;bdf3"
            TIMEOUT 240 RUN_SERIAL TRUE)

        add_test(NAME nexus_qualification_thermal_qualification
            COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_thermal_qualification.sh"
                $<TARGET_FILE:nexus>
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/transient-thermal-mms.yaml"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/thermal-high-peclet-mms.yaml"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/thermal-high-peclet-loose.yaml"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/thermal-energy-boundary.yaml"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/thermal-high-peclet-unstabilized-error.yaml"
                "${MPIEXEC_EXECUTABLE}"
                "${TEST_OUTPUT}/qualification-thermal-qualification")
        set_tests_properties(nexus_qualification_thermal_qualification PROPERTIES
            LABELS "qualification;thermal;cpu;cuda;full;partial;supg;peclet;energy"
            TIMEOUT 600 RUN_SERIAL TRUE)

        add_test(NAME nexus_two_mesh_cpu_cuda_consistency
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-thermal-two-mesh.yaml
                -DOUTPUT=${TEST_OUTPUT}/two-mesh-cpu-cuda-consistency
                -DCHECKPOINT_DIRECTORY=/tmp/nexus-flow-thermal-checkpoint
                -DMODE=two_mesh
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_cpu_cuda.cmake")
        set_tests_properties(nexus_two_mesh_cpu_cuda_consistency PROPERTIES
            LABELS "transient;coupling;cpu;cuda;consistency" TIMEOUT 120 RUN_SERIAL TRUE)
    endif()
