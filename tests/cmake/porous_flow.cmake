    add_test(NAME nexus_darcy_cpu_full
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-small.yaml"
                        --device cpu --output "${TEST_OUTPUT}/darcy-cpu-full")
    set_tests_properties(nexus_darcy_cpu_full PROPERTIES
        LABELS "block;darcy;block;cpu")

    add_test(NAME nexus_block_algebra COMMAND nexus_block_algebra)
    set_tests_properties(nexus_block_algebra PROPERTIES
        LABELS "block;block;operator")

    add_test(NAME nexus_block_platform
        COMMAND nexus_block_platform "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-chebyshev.yaml")
    set_tests_properties(nexus_block_platform PROPERTIES
        LABELS "block;block;layout;registry;configuration")

    add_test(NAME nexus_darcy_essential_flux_cpu
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential.yaml"
                        --device cpu --output "${TEST_OUTPUT}/darcy-essential-cpu")
    set_tests_properties(nexus_darcy_essential_flux_cpu PROPERTIES
        LABELS "block;darcy;boundary;cpu")

    add_test(NAME nexus_darcy_invalid_boundary_overlap
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/invalid_darcy_boundary_overlap.yaml" --device cpu)
    set_tests_properties(nexus_darcy_invalid_boundary_overlap PROPERTIES
         LABELS "block;darcy;boundary;validation")

    add_test(NAME nexus_darcy_invalid_chebyshev_order
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/invalid_darcy_chebyshev_order.yaml" --device cuda)
    set_tests_properties(nexus_darcy_invalid_chebyshev_order PROPERTIES
         LABELS "block;darcy;configuration;validation")

    add_test(NAME nexus_darcy_essential_flux_parallel_cpu
        COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 1
                "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential-parallel.yaml"
                --device cpu --output "${TEST_OUTPUT}/darcy-essential-parallel-cpu")
    set_tests_properties(nexus_darcy_essential_flux_parallel_cpu PROPERTIES
        LABELS "block;darcy;boundary;mpi;parallel")

    add_test(NAME nexus_darcy_essential_flux_parallel_cpu_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2
                "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential-parallel.yaml"
                --device cpu --output "${TEST_OUTPUT}/darcy-essential-parallel-cpu-mpi2")
    set_tests_properties(nexus_darcy_essential_flux_parallel_cpu_mpi2 PROPERTIES
        LABELS "block;darcy;boundary;mpi;parallel;cpu" PROCESSORS 2 TIMEOUT 60)

    add_test(NAME nexus_darcy_invalid_cg
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/invalid_darcy_cg.yaml" --device cpu)
    set_tests_properties(nexus_darcy_invalid_cg PROPERTIES
         LABELS "block;darcy;validation")

    add_test(NAME nexus_darcy_invalid_duplicate_instance
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/invalid_darcy_duplicate_kernel.yaml" --device cpu)
    set_tests_properties(nexus_darcy_invalid_duplicate_instance PROPERTIES
         LABELS "block;darcy;validation")

    add_test(NAME nexus_darcy_invalid_components
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_rejection.py"
                --expected "Equation plan requires components=1" -- "$<TARGET_FILE:nexus>"
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/invalid_darcy_components.yaml" --device cpu)
    set_tests_properties(nexus_darcy_invalid_components PROPERTIES
        LABELS "block;darcy;validation")

    add_test(NAME nexus_darcy_convergence_cpu
        COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_convergence.sh"
                "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests"
                "${TEST_OUTPUT}/darcy-convergence-cpu" cpu)
    set_tests_properties(nexus_darcy_convergence_cpu PROPERTIES
        LABELS "block;darcy;cpu;convergence")

    add_test(NAME nexus_darcy_scaled_coefficients
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-scaled.yaml"
                        --device cpu --output "${TEST_OUTPUT}/darcy-scaled")
    set_tests_properties(nexus_darcy_scaled_coefficients PROPERTIES
        LABELS "block;darcy;configuration;mms")

    add_test(NAME nexus_darcy_gmres
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-gmres.yaml"
                        --output "${TEST_OUTPUT}/darcy-gmres")
    set_tests_properties(nexus_darcy_gmres PROPERTIES
        LABELS "block;darcy;krylov")

    add_test(NAME nexus_darcy_fgmres
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-fgmres.yaml"
                        --output "${TEST_OUTPUT}/darcy-fgmres")
    set_tests_properties(nexus_darcy_fgmres PROPERTIES
        LABELS "block;darcy;krylov")

    if(TARGET nexus_mfem_ex5_reference AND EXISTS "${NEXUS_MFEM_SOURCE_ROOT}/data/fichera-amr.mesh")
        add_test(NAME nexus_darcy_mfem_ex5_reference
            COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_ex5_reference.sh"
                    "$<TARGET_FILE:nexus>" "$<TARGET_FILE:nexus_mfem_ex5_reference>"
                    "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-ex5-reference.yaml"
                    "${NEXUS_MFEM_SOURCE_ROOT}/data/fichera-amr.mesh"
                    "${TEST_OUTPUT}/darcy-ex5-reference")
        set_tests_properties(nexus_darcy_mfem_ex5_reference PROPERTIES
            LABELS "block;darcy;reference;cpu")
    endif()

    add_test(NAME nexus_darcy_parallel_single_rank
        COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 1
                "$<TARGET_FILE:nexus>" "${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-parallel.yaml"
                --device cpu --output "${TEST_OUTPUT}/darcy-parallel")
    set_tests_properties(nexus_darcy_parallel_single_rank PROPERTIES
        LABELS "block;darcy;mpi;parallel")
