    add_test(NAME nexus_version COMMAND nexus --version)
    set_tests_properties(nexus_version PROPERTIES LABELS "platform")

    add_test(NAME nexus_scalar_coefficient COMMAND nexus_scalar_coefficient)
    set_tests_properties(nexus_scalar_coefficient PROPERTIES
        LABELS "platform;coefficient;unit")
    foreach(backend cpu debug cuda)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        add_test(NAME nexus_regional_time_coefficient_${backend}
            COMMAND nexus_regional_time_coefficient ${backend})
        set_tests_properties(nexus_regional_time_coefficient_${backend} PROPERTIES
            LABELS "platform;coefficient;unit;${backend}" TIMEOUT 60 RUN_SERIAL TRUE)
    endforeach()
    add_test(NAME nexus_solve_group COMMAND nexus_solve_group)
    set_tests_properties(nexus_solve_group PROPERTIES LABELS "platform;solver;newton;unit")
    add_test(NAME nexus_local_ilu_config
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_local_ilu_config.py
            --binary $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/local-ilu-config)
    set_tests_properties(nexus_local_ilu_config PROPERTIES LABELS "platform;solver;local_ilu;validation" TIMEOUT 60)
    foreach(device IN LISTS NEXUS_TEST_BACKENDS)
        if(device STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        add_test(NAME nexus_newton_p2_controls_${device}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_newton_p2_controls.py
                --nexus $<TARGET_FILE:nexus>
                --case ${CMAKE_CURRENT_SOURCE_DIR}/examples/heat_transfer/nonlinear-conduction-mms.yaml
                --device ${device} --output ${TEST_OUTPUT}/newton-p2-${device})
        set_tests_properties(nexus_newton_p2_controls_${device} PROPERTIES
            LABELS "platform;solver;newton;validation;${device}" TIMEOUT 120 RUN_SERIAL TRUE)
    endforeach()
    foreach(device cpu cuda)
        if(device STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        add_test(NAME nexus_local_ilu_${device} COMMAND nexus_local_ilu ${device})
        add_test(NAME nexus_pseudo_stop_order_${device}_mpi2
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2 $<TARGET_FILE:nexus_pseudo_stop_order> ${device})
        set_tests_properties(nexus_pseudo_stop_order_${device}_mpi2 PROPERTIES
            LABELS "platform;time;pseudo;mpi;${device}" TIMEOUT 60 RUN_SERIAL TRUE)
        add_test(NAME nexus_local_ilu_${device}_mpi2
            COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2 $<TARGET_FILE:nexus_local_ilu> ${device})
        set_tests_properties(nexus_local_ilu_${device} nexus_local_ilu_${device}_mpi2 PROPERTIES
            LABELS "platform;solver;local_ilu;${device}" ENVIRONMENT "NEXUS_PROFILE=1" TIMEOUT 60 RUN_SERIAL TRUE)
    endforeach()
    set(nonlinear_conduction_devices cpu)
    if(MFEM_USE_CUDA)
        list(APPEND nonlinear_conduction_devices cuda)
    endif()
    foreach(device IN LISTS nonlinear_conduction_devices)
        add_test(NAME nexus_nonlinear_conduction_${device}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_nonlinear_conduction.py
                --nexus $<TARGET_FILE:nexus>
                --case ${CMAKE_CURRENT_SOURCE_DIR}/examples/heat_transfer/nonlinear-conduction-mms.yaml
                --device ${device} --output ${TEST_OUTPUT}/nonlinear-conduction-${device})
        set_tests_properties(nexus_nonlinear_conduction_${device} PROPERTIES
            LABELS "thermal;newton;solver;${device}" TIMEOUT 180)
        add_test(NAME nexus_coupled_conduction_${device}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_coupled_conduction.py
                --nexus $<TARGET_FILE:nexus>
                --case ${CMAKE_CURRENT_SOURCE_DIR}/examples/heat_transfer/coupled-conduction-mms.yaml
                --device ${device} --output ${TEST_OUTPUT}/coupled-conduction-${device})
        set_tests_properties(nexus_coupled_conduction_${device} PROPERTIES
            LABELS "thermal;newton;picard;solver;${device}" TIMEOUT 75)
    endforeach()
    add_test(NAME nexus_fixed_step_bdf COMMAND nexus_fixed_step_bdf)
    set_tests_properties(nexus_fixed_step_bdf PROPERTIES
        LABELS "platform;time;unit")
    add_test(NAME nexus_time_snap_restart
        COMMAND nexus_time_snap_restart $<TARGET_FILE:nexus> ${TEST_OUTPUT}/time-snap-restart)
    set_tests_properties(nexus_time_snap_restart PROPERTIES
        LABELS "platform;time;unit;restart" TIMEOUT 60)
    add_test(NAME nexus_eigen_solver COMMAND nexus_eigen_solver)
    set_tests_properties(nexus_eigen_solver PROPERTIES
        LABELS "platform;eigenvalue;unit")
    add_test(NAME nexus_navier_free_slip_unit COMMAND nexus_navier_free_slip)
    set_tests_properties(nexus_navier_free_slip_unit PROPERTIES
        LABELS "platform;boundary;navier;free_slip;unit;cpu" TIMEOUT 60)
    add_test(NAME nexus_navier_free_slip_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
            $<TARGET_FILE:nexus_navier_free_slip>)
    set_tests_properties(nexus_navier_free_slip_mpi2 PROPERTIES
        LABELS "platform;boundary;navier;free_slip;mpi;cpu" TIMEOUT 60 PROCESSORS 2)
    add_test(NAME nexus_navier_free_slip_config
        COMMAND nexus
            "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-free-slip.yaml"
            --device cpu --output "${TEST_OUTPUT}/navier-free-slip")
    set_tests_properties(nexus_navier_free_slip_config PROPERTIES
        LABELS "boundary;navier;free_slip;integration;cpu" TIMEOUT 60)
    if(MFEM_USE_CUDA)
        add_test(NAME nexus_scalar_coefficient_cuda
            COMMAND nexus_scalar_coefficient cuda)
        set_tests_properties(nexus_scalar_coefficient_cuda PROPERTIES
            LABELS "platform;coefficient;unit;cuda" RUN_SERIAL TRUE)
        add_test(NAME nexus_navier_free_slip_config_cuda
            COMMAND nexus
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/navier_stokes/tests/navier-free-slip.yaml"
                --device cuda --output "${TEST_OUTPUT}/navier-free-slip-cuda")
        set_tests_properties(nexus_navier_free_slip_config_cuda PROPERTIES
            LABELS "boundary;navier;free_slip;integration;cuda;partial"
            TIMEOUT 60 RUN_SERIAL TRUE)
    endif()

    add_test(NAME nexus_cpu_mms
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/mms.yaml"
                        --device cpu --output "${TEST_OUTPUT}/mms-cpu")
    set_tests_properties(nexus_cpu_mms PROPERTIES LABELS "platform;solver;cpu;mms")

    add_test(NAME nexus_mms_convergence
        COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_mms_convergence.sh"
                "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests"
                "${TEST_OUTPUT}/mms-convergence" cpu)
    set_tests_properties(nexus_mms_convergence PROPERTIES
        LABELS "solver;cpu;mms;convergence")
