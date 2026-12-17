    add_test(NAME nexus_cpu_neutron
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/neutron.yaml"
                        --device cpu --output "${TEST_OUTPUT}/neutron-cpu")
    set_tests_properties(nexus_cpu_neutron PROPERTIES LABELS "platform;solver;regression")

    add_test(NAME nexus_two_group_steady_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/two-group-steady.yaml
            -DOUTPUT=${TEST_OUTPUT}/two-group-steady-cpu
            -DMODE=steady
            -DDEVICE=cpu
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group.cmake)
    set_tests_properties(nexus_two_group_steady_cpu PROPERTIES
        LABELS "neutronics;two_group;steady;cpu")

    add_test(NAME nexus_two_group_critical_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/two-group-critical.yaml
            -DOUTPUT=${TEST_OUTPUT}/two-group-critical-cpu
            -DDEVICE=cpu
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_critical_two_group.cmake)
    set_tests_properties(nexus_two_group_critical_cpu PROPERTIES
        LABELS "neutronics;two_group;eigenvalue;critical;cpu")

    add_test(NAME nexus_multigroup_4_steady_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-steady.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-4-steady-cpu
            -DDEVICE=cpu
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_4_steady_cpu PROPERTIES
        LABELS "neutronics;multigroup;steady;cpu")

    add_test(NAME nexus_multigroup_8_steady_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-8-steady.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-8-steady-cpu
            -DDEVICE=cpu -DEXPECTED_GROUPS=8
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_8_steady_cpu PROPERTIES
        LABELS "neutronics;multigroup;steady;cpu")

    add_test(NAME nexus_multigroup_pattern_file_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-pattern.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-pattern-file-cpu
            -DDEVICE=cpu -DEXPECTED_GROUPS=4
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_pattern_file_cpu PROPERTIES
        LABELS "neutronics;multigroup;steady;file;cpu")

    add_test(NAME nexus_multigroup_two_table_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-two-table.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-two-table-cpu
            -DDEVICE=cpu -DEXPECTED_GROUPS=4
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_two_table_cpu PROPERTIES
        LABELS "neutronics;multigroup;steady;file;cpu")

    add_test(NAME nexus_multigroup_69_steady_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-69-steady.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-69-steady-cpu
            -DDEVICE=cpu -DEXPECTED_GROUPS=69
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_69_steady_cpu PROPERTIES
        LABELS "neutronics;multigroup;steady;large;cpu")

    add_test(NAME nexus_multigroup_172_steady_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-172-steady.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-172-steady-cpu
            -DDEVICE=cpu -DEXPECTED_GROUPS=172
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_172_steady_cpu PROPERTIES
        LABELS "neutronics;multigroup;steady;large;cpu")

    add_test(NAME nexus_multigroup_4_critical_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-critical.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-4-critical-cpu
            -DDEVICE=cpu -DSYSTEM_NAME=critical -DEIGEN=ON
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_4_critical_cpu PROPERTIES
        LABELS "neutronics;multigroup;eigenvalue;critical;cpu")

    add_test(NAME nexus_multigroup_69_wims_critical_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/multigroup-69-wims-critical.yaml
            -DOUTPUT=${TEST_OUTPUT}/multigroup-69-wims-critical-cpu
            -DDEVICE=cpu -DEXPECTED_GROUPS=69 -DSYSTEM_NAME=critical -DEIGEN=ON
            -DEXPECTED_EIGENVALUE=1.222098718 -DEIGENVALUE_TOLERANCE=1e-7
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
    set_tests_properties(nexus_multigroup_69_wims_critical_cpu PROPERTIES
        LABELS "neutronics;multigroup;eigenvalue;critical;wims;strong_coupling;cpu")

    add_test(NAME nexus_two_group_transient_bdf3_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/two-group-transient.yaml
            -DOUTPUT=${TEST_OUTPUT}/two-group-transient-cpu
            -DMODE=transient
            -DDEVICE=cpu
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group.cmake)
    set_tests_properties(nexus_two_group_transient_bdf3_cpu PROPERTIES
        LABELS "neutronics;two_group;transient;bdf;cpu")

    add_test(NAME nexus_two_group_mixed_boundary_feedback_cpu
        COMMAND nexus
            "${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/two-group-mixed-boundary.yaml"
            --device cpu --output "${TEST_OUTPUT}/two-group-mixed-boundary-cpu")
    set_tests_properties(nexus_two_group_mixed_boundary_feedback_cpu PROPERTIES
        LABELS "neutronics;two_group;boundary;temperature_feedback;cpu")

    add_test(NAME nexus_two_group_full_cache_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/two-group-pa-cache.yaml
            -DOUTPUT=${TEST_OUTPUT}/two-group-full-cache
            -DDEVICE=cpu
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group_cache.cmake)
    set_tests_properties(nexus_two_group_full_cache_cpu PROPERTIES
        LABELS "neutronics;two_group;transient;bdf;cpu;full;cache")

    if(MFEM_USE_CUDA)
        add_test(NAME nexus_multigroup_4_steady_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-steady.yaml
                -DOUTPUT=${TEST_OUTPUT}/multigroup-4-steady-cuda
                -DDEVICE=cuda
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
        set_tests_properties(nexus_multigroup_4_steady_cuda_pa PROPERTIES
            LABELS "neutronics;multigroup;steady;cuda;partial" RUN_SERIAL TRUE)

        add_test(NAME nexus_multigroup_8_steady_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-8-steady.yaml
                -DOUTPUT=${TEST_OUTPUT}/multigroup-8-steady-cuda
                -DDEVICE=cuda -DEXPECTED_GROUPS=8
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
        set_tests_properties(nexus_multigroup_8_steady_cuda_pa PROPERTIES
            LABELS "neutronics;multigroup;steady;cuda;partial" RUN_SERIAL TRUE)

        add_test(NAME nexus_multigroup_69_steady_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-69-steady.yaml
                -DOUTPUT=${TEST_OUTPUT}/multigroup-69-steady-cuda
                -DDEVICE=cuda -DEXPECTED_GROUPS=69
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
        set_tests_properties(nexus_multigroup_69_steady_cuda_pa PROPERTIES
            LABELS "neutronics;multigroup;steady;large;cuda;partial" RUN_SERIAL TRUE)

        add_test(NAME nexus_multigroup_4_critical_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-critical.yaml
                -DOUTPUT=${TEST_OUTPUT}/multigroup-4-critical-cuda
                -DDEVICE=cuda -DSYSTEM_NAME=critical -DEIGEN=ON
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
        set_tests_properties(nexus_multigroup_4_critical_cuda_pa PROPERTIES
            LABELS "neutronics;multigroup;eigenvalue;critical;cuda;partial" RUN_SERIAL TRUE)

        add_test(NAME nexus_multigroup_69_wims_critical_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/multigroup-69-wims-critical.yaml
                -DOUTPUT=${TEST_OUTPUT}/multigroup-69-wims-critical-cuda
                -DDEVICE=cuda -DEXPECTED_GROUPS=69 -DSYSTEM_NAME=critical -DEIGEN=ON
                -DEXPECTED_EIGENVALUE=1.222098718 -DEIGENVALUE_TOLERANCE=1e-7
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
        set_tests_properties(nexus_multigroup_69_wims_critical_cuda_pa PROPERTIES
            LABELS "neutronics;multigroup;eigenvalue;critical;wims;strong_coupling;cuda;partial"
            RUN_SERIAL TRUE)

        add_test(NAME nexus_two_group_steady_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/two-group-steady.yaml
                -DOUTPUT=${TEST_OUTPUT}/two-group-steady-cuda
                -DMODE=steady
                -DDEVICE=cuda
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group.cmake)
        set_tests_properties(nexus_two_group_steady_cuda_pa PROPERTIES
            LABELS "neutronics;two_group;steady;cuda;partial" RUN_SERIAL TRUE)

        add_test(NAME nexus_two_group_critical_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/two-group-critical.yaml
                -DOUTPUT=${TEST_OUTPUT}/two-group-critical-cuda
                -DDEVICE=cuda
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_critical_two_group.cmake)
        set_tests_properties(nexus_two_group_critical_cuda_pa PROPERTIES
            LABELS "neutronics;two_group;eigenvalue;critical;cuda;partial"
            RUN_SERIAL TRUE)

        add_test(NAME nexus_two_group_transient_bdf3_cuda_pa
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/two-group-transient.yaml
                -DOUTPUT=${TEST_OUTPUT}/two-group-transient-cuda
                -DMODE=transient
                -DDEVICE=cuda
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group.cmake)
        set_tests_properties(nexus_two_group_transient_bdf3_cuda_pa PROPERTIES
            LABELS "neutronics;two_group;transient;bdf;cuda;partial" RUN_SERIAL TRUE)

        add_test(NAME nexus_two_group_pa_cache_cuda
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/two-group-pa-cache.yaml
                -DOUTPUT=${TEST_OUTPUT}/two-group-pa-cache
                -DDEVICE=cuda
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group_cache.cmake)
        set_tests_properties(nexus_two_group_pa_cache_cuda PROPERTIES
            LABELS "neutronics;two_group;transient;bdf;cuda;partial;cache"
            RUN_SERIAL TRUE)

        add_test(NAME nexus_two_group_mixed_boundary_cpu_cuda_consistency
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/two-group-mixed-boundary.yaml
                -DOUTPUT=${TEST_OUTPUT}/two-group-mixed-boundary-consistency
                -DMODE=two_group
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_cpu_cuda.cmake)
        set_tests_properties(nexus_two_group_mixed_boundary_cpu_cuda_consistency PROPERTIES
            LABELS "neutronics;two_group;boundary;cpu;cuda;partial;consistency"
            RUN_SERIAL TRUE)
    endif()

    if(MPIEXEC_EXECUTABLE)
        add_test(NAME nexus_multigroup_4_parallel_cpu_mpi2
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-parallel.yaml
                -DOUTPUT=${TEST_OUTPUT}/multigroup-4-parallel-cpu-mpi2
                -DDEVICE=cpu -DNPROCS=2
                -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
        set_tests_properties(nexus_multigroup_4_parallel_cpu_mpi2 PROPERTIES
            LABELS "neutronics;multigroup;parallel;mpi;cpu" PROCESSORS 2)

        add_test(NAME nexus_multigroup_4_critical_cpu_mpi2
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-critical-parallel.yaml
                -DOUTPUT=${TEST_OUTPUT}/multigroup-4-critical-cpu-mpi2
                -DDEVICE=cpu -DNPROCS=2 -DSYSTEM_NAME=critical -DEIGEN=ON
                -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
        set_tests_properties(nexus_multigroup_4_critical_cpu_mpi2 PROPERTIES
            LABELS "neutronics;multigroup;eigenvalue;critical;parallel;mpi;cpu"
            PROCESSORS 2)

        if(MFEM_USE_CUDA)
            add_test(NAME nexus_multigroup_4_parallel_cuda_pa_mpi2
                COMMAND ${CMAKE_COMMAND}
                    -DNEXUS=$<TARGET_FILE:nexus>
                    -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-parallel.yaml
                    -DOUTPUT=${TEST_OUTPUT}/multigroup-4-parallel-cuda-pa-mpi2
                    -DDEVICE=cuda -DDEVICE_POLICY=round_robin_shared
                    -DNPROCS=2
                    -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                    -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
            set_tests_properties(nexus_multigroup_4_parallel_cuda_pa_mpi2 PROPERTIES
                LABELS "neutronics;multigroup;parallel;mpi;cuda;partial" PROCESSORS 2
                RUN_SERIAL TRUE)

            add_test(NAME nexus_multigroup_4_critical_cuda_pa_mpi2
                COMMAND ${CMAKE_COMMAND}
                    -DNEXUS=$<TARGET_FILE:nexus>
                    -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/neutronics/multigroup-4-critical-parallel.yaml
                    -DOUTPUT=${TEST_OUTPUT}/multigroup-4-critical-cuda-pa-mpi2
                    -DDEVICE=cuda -DDEVICE_POLICY=round_robin_shared
                    -DNPROCS=2 -DSYSTEM_NAME=critical -DEIGEN=ON
                    -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                    -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_multigroup.cmake)
            set_tests_properties(nexus_multigroup_4_critical_cuda_pa_mpi2 PROPERTIES
                LABELS "neutronics;multigroup;eigenvalue;critical;parallel;mpi;cuda;partial"
                PROCESSORS 2 RUN_SERIAL TRUE)
        endif()

        add_test(NAME nexus_two_group_parallel_cpu_mpi2
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/two-group-parallel.yaml
                -DOUTPUT=${TEST_OUTPUT}/two-group-parallel-cpu-mpi2
                -DMODE=steady
                -DDEVICE=cpu
                -DPARALLEL=ON
                -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                -DNPROCS=2
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group.cmake)
        set_tests_properties(nexus_two_group_parallel_cpu_mpi2 PROPERTIES
            LABELS "neutronics;two_group;parallel;mpi;cpu" PROCESSORS 2)

        if(MFEM_USE_CUDA)
            add_test(NAME nexus_two_group_parallel_cuda_pa_single_rank
                COMMAND ${CMAKE_COMMAND}
                    -DNEXUS=$<TARGET_FILE:nexus>
                    -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/neutronics/tests/two-group-parallel.yaml
                    -DOUTPUT=${TEST_OUTPUT}/two-group-parallel-cuda-pa
                    -DMODE=steady
                    -DDEVICE=cuda
                    -DPARALLEL=ON
                    -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                    -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                    -DNPROCS=1
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_two_group.cmake)
            set_tests_properties(nexus_two_group_parallel_cuda_pa_single_rank PROPERTIES
                LABELS "neutronics;two_group;parallel;mpi;cuda;partial"
                RUN_SERIAL TRUE)
        endif()
    endif()
