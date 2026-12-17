    add_test(NAME nexus_cpu_thermal
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/examples/heat_transfer/thermal.yaml"
                        --device cpu --output "${TEST_OUTPUT}/thermal-cpu")
    set_tests_properties(nexus_cpu_thermal PROPERTIES LABELS "platform;solver;regression")

    add_test(NAME nexus_cpu_coupled
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/examples/multiphysics/coupled-small.yaml"
                        --device cpu --output "${TEST_OUTPUT}/coupled-cpu")
    set_tests_properties(nexus_cpu_coupled PROPERTIES LABELS "coupling;coupling")

    add_test(NAME nexus_nonmatching_transfer
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/nonmatching.yaml"
                        --device cpu --output "${TEST_OUTPUT}/nonmatching")
    set_tests_properties(nexus_nonmatching_transfer PROPERTIES LABELS "coupling;transfer")

    add_test(NAME nexus_field_families
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/field_families.yaml" --inspect)
    set_tests_properties(nexus_field_families PROPERTIES LABELS "platform;field")

    add_test(NAME nexus_invalid_unknown_kernel
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/invalid-unknown-kernel.yaml" --device cpu)
    set_tests_properties(nexus_invalid_unknown_kernel PROPERTIES
         LABELS "platform;validation;kernel")

    add_test(NAME nexus_invalid_unknown_kernel_coefficient
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus>
          "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/invalid-unknown-kernel-coefficient.yaml"
          --device cpu)
    set_tests_properties(nexus_invalid_unknown_kernel_coefficient PROPERTIES
         LABELS "platform;validation;kernel;coefficient")

    add_test(NAME nexus_invalid_legacy_system_schema
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/invalid-legacy-system-schema.yaml"
                      --device cpu)
    set_tests_properties(nexus_invalid_legacy_system_schema PROPERTIES

        LABELS "platform;validation;configuration")

    add_test(NAME nexus_natural_boundaries
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/natural_boundaries.yaml"
                        --device cpu --output "${TEST_OUTPUT}/natural-boundaries")
    set_tests_properties(nexus_natural_boundaries PROPERTIES
        LABELS "platform;solver;boundary")

    add_test(NAME nexus_named_coefficients_cpu
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/named-coefficients.yaml"
                        --device cpu --output "${TEST_OUTPUT}/named-coefficients-cpu")
    set_tests_properties(nexus_named_coefficients_cpu PROPERTIES
        LABELS "platform;coefficient;kernel;boundary;cpu")

    add_test(NAME nexus_local_constant_input
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/local-constant.yaml"
                        --device cpu --output "${TEST_OUTPUT}/local-constant")
    set_tests_properties(nexus_local_constant_input PROPERTIES
        LABELS "platform;coefficient;kernel;boundary;cpu")

    add_test(NAME nexus_time_coefficients_cpu
        COMMAND nexus "${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/time-coefficients.yaml"
                        --device cpu --output "${TEST_OUTPUT}/time-coefficients-cpu")
    set_tests_properties(nexus_time_coefficients_cpu PROPERTIES
        LABELS "platform;coefficient;kernel;boundary;transient;cpu")

    add_test(NAME nexus_thermal_robin_equilibrium_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/modules/heat_transfer/tests/thermal-robin-equilibrium.yaml
            -DOUTPUT=${TEST_OUTPUT}/thermal-robin-equilibrium-cpu
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_thermal_robin.cmake)
    set_tests_properties(nexus_thermal_robin_equilibrium_cpu PROPERTIES
        LABELS "thermal;boundary;robin;transient;cpu")

    add_test(NAME nexus_solution_reactor_mipr_cpu
        COMMAND ${CMAKE_COMMAND}
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/multiphysics/solution-reactor-mipr-target.yaml
            -DOUTPUT=${TEST_OUTPUT}/solution-reactor-mipr-cpu
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_solution_reactor_mipr.cmake)
    set_tests_properties(nexus_solution_reactor_mipr_cpu PROPERTIES
        LABELS "multiphysics;neutronics;two_group;thermal;navier;coupling;cpu"
        TIMEOUT 120 RUN_SERIAL TRUE)

    if(MFEM_USE_CUDA)
        add_test(NAME nexus_solution_reactor_mipr_cpu_cuda_consistency
            COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/multiphysics/solution-reactor-mipr-target.yaml
                -DOUTPUT=${TEST_OUTPUT}/solution-reactor-mipr-cpu-cuda
                -DMODE=mipr
                -DFINAL_TIME=0.01
                -DMAX_STEPS=1
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_cpu_cuda.cmake)
        set_tests_properties(nexus_solution_reactor_mipr_cpu_cuda_consistency PROPERTIES
            LABELS "multiphysics;neutronics;two_group;thermal;navier;coupling;cpu;cuda;partial;consistency"
            TIMEOUT 120 RUN_SERIAL TRUE)
    endif()

    add_test(NAME nexus_invalid_duplicate_coefficient
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/invalid-duplicate-coefficient.yaml"
                        --device cpu)
    set_tests_properties(nexus_invalid_duplicate_coefficient PROPERTIES
         LABELS "platform;coefficient;validation")

    add_test(NAME nexus_invalid_unknown_bc_coefficient
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/invalid-unknown-bc-coefficient.yaml"
                        --device cpu)
    set_tests_properties(nexus_invalid_unknown_bc_coefficient PROPERTIES
         LABELS "platform;coefficient;boundary;validation")

    add_test(NAME nexus_invalid_expression_dimension
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus> "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/invalid-expression-dimension.yaml"
                        --device cpu)
    set_tests_properties(nexus_invalid_expression_dimension PROPERTIES
         LABELS "platform;coefficient;expression;validation")

    foreach(validation_case IN ITEMS
            value-missing
            value-expression
            expression-missing
            expression-parameter)
        string(REPLACE "-" "_" validation_test "${validation_case}")
        add_test(NAME nexus_invalid_${validation_test}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_rejection.py
            --contracts ${CMAKE_SOURCE_DIR}/tests/system/negative_cases.json -- $<TARGET_FILE:nexus>
                "${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/invalid-${validation_case}.yaml"
                --device cpu)
        set_tests_properties(nexus_invalid_${validation_test} PROPERTIES
             LABELS "platform;coefficient;validation")
    endforeach()


add_test(NAME nexus_input_contract COMMAND ${Python3_EXECUTABLE}
    ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_input_contract.py
    --binary $<TARGET_FILE:nexus>
    --case ${CMAKE_CURRENT_SOURCE_DIR}/modules/diffusion/tests/named-coefficients.yaml
    --output ${TEST_OUTPUT}/input-contract)
set_tests_properties(nexus_input_contract PROPERTIES LABELS "platform;configuration;contract" TIMEOUT 60)
