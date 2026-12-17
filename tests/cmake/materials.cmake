    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    set(TEST_OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/test-results")

    foreach(material_variant cpu_full cpu_pa cuda_pa)
        if(material_variant STREQUAL "cuda_pa" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        set(material_device cpu)
        set(material_assembly partial)
        if(material_variant STREQUAL "cpu_full")
            set(material_assembly full)
        elseif(material_variant STREQUAL "cuda_pa")
            set(material_device cuda)
        endif()
        add_test(NAME nexus_material_acceptance_${material_variant}
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_material_acceptance.py"
                --nexus $<TARGET_FILE:nexus> --mesh "${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer.mesh"
                --device ${material_device} --assembly ${material_assembly}
                --output "${TEST_OUTPUT}/material-acceptance-${material_variant}")
        set_tests_properties(nexus_material_acceptance_${material_variant} PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" TIMEOUT 300 RUN_SERIAL TRUE
            LABELS "material;acceptance;energy;restart;${material_variant}")
    endforeach()

    if(MPIEXEC_EXECUTABLE)
        foreach(material_device cpu cuda)
            if(material_device STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
                continue()
            endif()
            add_test(NAME nexus_material_collective_${material_device}_pa_mpi2
                COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_material_collective.py"
                    --nexus $<TARGET_FILE:nexus> --mpiexec "${MPIEXEC_EXECUTABLE}"
                    --case "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-energy.json"
                    --mesh "${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer.mesh"
                    --device ${material_device} --output "${TEST_OUTPUT}/material-collective-${material_device}")
            set_tests_properties(nexus_material_collective_${material_device}_pa_mpi2 PROPERTIES
                WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" TIMEOUT 300 RUN_SERIAL TRUE
                LABELS "material;transaction;provider-fault;staging-fault;solver-fault;mpi;pa;${material_device}")
        endforeach()
    endif()

    set(NEXUS_MATERIAL_MESH "${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer.mesh")
    add_test(NAME nexus_material_thermal_cpu
        COMMAND "${CMAKE_COMMAND}"
            -DNEXUS=$<TARGET_FILE:nexus>
            -DDEVICE=cpu
            -DK_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-kT.yaml
            -DANALYTIC_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-thermal.yaml
            -DHOST_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-host-staged.yaml
            -DHOST_MULTI_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-host-staged-2step.yaml
            -DSEED_CASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-two-layer-seed.yaml
            -DRESTART_CASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-two-layer-restart.yaml
            -DMESH=${NEXUS_MATERIAL_MESH}
            -DOUTPUT=${TEST_OUTPUT}/material-thermal-cpu
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_material_thermal.cmake")
    set_tests_properties(nexus_material_thermal_cpu PROPERTIES
        LABELS "material;thermal;device-native;host-staged;analytic;energy;restart;cpu"
        TIMEOUT 180 RUN_SERIAL TRUE)
    add_test(NAME nexus_material_fault_mpi2
        COMMAND "${CMAKE_COMMAND}"
            -DNEXUS=$<TARGET_FILE:nexus>
            -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-two-layer-fault.yaml
            -DDEVICE=cpu
            -DMESH=${NEXUS_MATERIAL_MESH}
            -DMPIEXEC=${MPIEXEC_EXECUTABLE}
            -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
            -DOUTPUT=${TEST_OUTPUT}/material-fault-mpi2
            -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_material_fault.cmake")
        set_tests_properties(nexus_material_fault_mpi2 PROPERTIES
        LABELS "material;thermal;mpi;fault;rollback;collective"
        TIMEOUT 120 RUN_SERIAL TRUE PROCESSORS 2)
    if(MFEM_USE_CUDA)
        add_test(NAME nexus_material_fault_cuda_pa_mpi2
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-two-layer-fault.yaml
                -DDEVICE=cuda
                -DMESH=${NEXUS_MATERIAL_MESH}
                -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
                -DOUTPUT=${TEST_OUTPUT}/material-fault-cuda-pa-mpi2
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_material_fault.cmake")
        set_tests_properties(nexus_material_fault_cuda_pa_mpi2 PROPERTIES
            LABELS "material;thermal;mpi;fault;rollback;collective;cuda;pa;shared_gpu"
            TIMEOUT 180 RUN_SERIAL TRUE PROCESSORS 2)
    endif()
    if(MFEM_USE_CUDA)
    add_test(NAME nexus_material_qualification_cuda_pa
            COMMAND nexus_material_qualification --device cuda --device-policy round_robin_shared)
        set_tests_properties(nexus_material_qualification_cuda_pa PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            LABELS "material;qualification;contracts;cache;cuda;pa"
            TIMEOUT 180)
        add_test(NAME nexus_material_diffusion_cuda_pa
            COMMAND nexus_material_diffusion_benchmark --device cuda --assembly partial --repeats 5)
        set_tests_properties(nexus_material_diffusion_cuda_pa PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            LABELS "material;diffusion;analytic;cuda;pa;baseline"
            TIMEOUT 240 RUN_SERIAL TRUE)
        add_test(NAME nexus_material_state_lag_cuda_pa
            COMMAND nexus_material_state_lag --device cuda)
        set_tests_properties(nexus_material_state_lag_cuda_pa PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            LABELS "material;state;lag;kt;host-staged;cuda;pa"
            TIMEOUT 240 RUN_SERIAL TRUE)
        add_test(NAME nexus_material_thermal_cuda
            COMMAND "${CMAKE_COMMAND}"
                -DNEXUS=$<TARGET_FILE:nexus>
                -DDEVICE=cuda
                -DK_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-kT.yaml
                -DANALYTIC_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-thermal.yaml
                -DHOST_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-host-staged.yaml
                -DHOST_MULTI_CASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/materials/two-layer-host-staged-2step.yaml
                -DSEED_CASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-two-layer-seed.yaml
                -DRESTART_CASE=${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/material-two-layer-restart.yaml
                -DMESH=${NEXUS_MATERIAL_MESH}
                -DOUTPUT=${TEST_OUTPUT}/material-thermal-cuda
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_material_thermal.cmake")
        set_tests_properties(nexus_material_thermal_cuda PROPERTIES
            LABELS "material;thermal;device-native;host-staged;analytic;energy;restart;cuda"
            TIMEOUT 240 RUN_SERIAL TRUE)
    endif()
