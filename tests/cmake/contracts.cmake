add_executable(nexus_rt_l2_pa framework/tests/rt_l2_pa.cpp)
target_link_libraries(nexus_rt_l2_pa PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_rt_l2_pa)
if(BUILD_TESTING)
    add_test(NAME nexus_rt_l2_pa_cpu COMMAND nexus_rt_l2_pa cpu)
    if(MFEM_USE_CUDA)
        add_test(NAME nexus_rt_l2_pa_cuda COMMAND nexus_rt_l2_pa cuda)
        set_tests_properties(nexus_rt_l2_pa_cuda PROPERTIES RUN_SERIAL TRUE LABELS "cuda;partial;darcy")
    endif()
endif()

if(BUILD_TESTING)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        foreach(ranks 1 2)
            set(test_name nexus_darcy_pa_amg_${backend})
            if(ranks EQUAL 2)
                string(APPEND test_name _mpi2)
            endif()
            add_test(NAME ${test_name} COMMAND ${CMAKE_COMMAND}
                -DNEXUS=$<TARGET_FILE:nexus>
                -DCASE=${CMAKE_CURRENT_SOURCE_DIR}/examples/porous_flow/darcy-pa-amg.yaml
                -DESSENTIAL=${CMAKE_CURRENT_SOURCE_DIR}/modules/porous_flow/tests/darcy-essential-parallel.yaml
                -DOUTPUT=${TEST_OUTPUT}/${test_name}
                -DDEVICE=${backend} -DRANKS=${ranks} -DMPIEXEC=${MPIEXEC_EXECUTABLE}
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_pa_amg.cmake)
            set_tests_properties(${test_name} PROPERTIES RUN_SERIAL TRUE TIMEOUT 120
                LABELS "darcy;amg;partial;${backend}")
        endforeach()
    endforeach()
endif()

if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        add_test(NAME nexus_twigl_${backend} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_twigl.py
            --nexus $<TARGET_FILE:nexus> --source ${CMAKE_CURRENT_SOURCE_DIR}
            --output ${TEST_OUTPUT}/twigl-${backend} --device ${backend})
        add_test(NAME nexus_darcy_heat_${backend} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_heat.py
            --nexus $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/darcy-heat-${backend} --device ${backend})
        set_tests_properties(nexus_twigl_${backend} nexus_darcy_heat_${backend} PROPERTIES
            TIMEOUT 600 RUN_SERIAL TRUE LABELS "platform;qualification;${backend}")
        foreach(ranks 1 2)
          foreach(pc local_ilu mass_schur_amg)
            set(ilu_test nexus_darcy_heat_${pc}_${backend}_${ranks})
            add_test(NAME ${ilu_test} COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_heat.py
                --nexus $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/${ilu_test}
                --device ${backend} --ranks ${ranks} --mpiexec ${MPIEXEC_EXECUTABLE}
                --preconditioner ${pc})
            set_tests_properties(${ilu_test} PROPERTIES TIMEOUT 600 RUN_SERIAL TRUE
                PROCESSORS ${ranks} LABELS "platform;qualification;${pc};${backend}")
          endforeach()
        endforeach()
    endforeach()
endif()

if(BUILD_TESTING)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        add_test(NAME nexus_twigl_${backend}_mpi2 COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_twigl.py
            --nexus $<TARGET_FILE:nexus> --source ${CMAKE_CURRENT_SOURCE_DIR}
            --output ${TEST_OUTPUT}/twigl-${backend}-mpi2 --device ${backend}
            --ranks 2 --mpiexec ${MPIEXEC_EXECUTABLE})
        add_test(NAME nexus_darcy_heat_${backend}_mpi2 COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_darcy_heat.py
            --nexus $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/darcy-heat-${backend}-mpi2
            --device ${backend} --ranks 2 --mpiexec ${MPIEXEC_EXECUTABLE})
        set_tests_properties(nexus_twigl_${backend}_mpi2 nexus_darcy_heat_${backend}_mpi2
            PROPERTIES RUN_SERIAL TRUE TIMEOUT 600 PROCESSORS 2 LABELS "platform;qualification;mpi;${backend}")
    endforeach()
endif()

if(BUILD_TESTING)
    foreach(device IN LISTS NEXUS_TEST_BACKENDS)
        if(device STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        foreach(ranks 1 2)
            foreach(contract neutron_material neutron_data_identity)
                add_test(NAME ${contract}_${device}_${ranks}
                    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_${contract}.py
                    --binary $<TARGET_FILE:nexus> --device ${device} --ranks ${ranks}
                    --output ${TEST_OUTPUT}/${contract}-${device}-${ranks})
                set_tests_properties(${contract}_${device}_${ranks} PROPERTIES
                    RUN_SERIAL TRUE TIMEOUT 180 LABELS "neutron;material;${device}")
            endforeach()
        endforeach()
    endforeach()
endif()

# Platform protocol qualification and independent numerical references.
add_executable(nexus_platform_contract framework/tests/platform_contract.cpp)
target_link_libraries(nexus_platform_contract PRIVATE Nexus::Framework)
nexus_configure_library(nexus_platform_contract)
add_executable(nexus_material_contract framework/tests/material_contract.cpp)
target_link_libraries(nexus_material_contract PRIVATE Nexus::Framework)
nexus_configure_library(nexus_material_contract)
if(BUILD_TESTING)
    add_test(NAME nexus_material_contract_cpu COMMAND nexus_material_contract cpu)
    add_test(NAME nexus_material_contract_cpu_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_material_contract> cpu)
    if(MFEM_USE_CUDA)
        add_test(NAME nexus_material_contract_cuda COMMAND nexus_material_contract cuda)
        add_test(NAME nexus_material_contract_cuda_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_material_contract> cuda)
        set_tests_properties(nexus_material_contract_cuda nexus_material_contract_cuda_mpi2 PROPERTIES RUN_SERIAL TRUE)
    endif()
endif()
if(BUILD_TESTING)
    add_test(NAME nexus_platform_contract COMMAND nexus_platform_contract)
    add_test(NAME nexus_profile_contract COMMAND nexus_platform_contract)
    set_tests_properties(nexus_profile_contract PROPERTIES ENVIRONMENT "NEXUS_PROFILE=1")
endif()
if(BUILD_TESTING)
    add_test(NAME nexus_dependency_contract COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_dependency_contract.py
        --nexus $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/dependency-contract)
endif()

# Unified dependency graph qualification, independent scalar source module.
add_executable(nexus_dependency_schedule framework/tests/dependency_schedule.cpp)
target_link_libraries(nexus_dependency_schedule PRIVATE Nexus::Framework)
nexus_configure_library(nexus_dependency_schedule)
if(BUILD_TESTING)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        foreach(ranks 1 2)
            set(name nexus_dependency_schedule_${backend})
            if(ranks EQUAL 2)
                string(APPEND name _mpi2)
            endif()
            add_test(NAME ${name} COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_dependency_schedule.py
                --fixture $<TARGET_FILE:nexus_dependency_schedule> --nexus $<TARGET_FILE:nexus>
                --output ${TEST_OUTPUT}/${name} --device ${backend} --ranks ${ranks})
            set_tests_properties(${name} PROPERTIES RUN_SERIAL TRUE TIMEOUT 240 LABELS "platform;dependency;schedule;${backend}")
        endforeach()
    endforeach()
endif()

# Member views and reversible group state, using only an independent source module.
add_executable(nexus_group_transaction framework/tests/group_transaction.cpp)
target_link_libraries(nexus_group_transaction PRIVATE Nexus::Framework)
nexus_configure_library(nexus_group_transaction)
if(BUILD_TESTING)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        foreach(ranks 1 2)
            set(name nexus_group_transaction_${backend})
            if(ranks EQUAL 2)
                string(APPEND name _mpi2)
                add_test(NAME ${name} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_group_transaction> ${backend} ${TEST_OUTPUT}/${name})
            else()
                add_test(NAME ${name} COMMAND nexus_group_transaction ${backend} ${TEST_OUTPUT}/${name})
            endif()
            set_tests_properties(${name} PROPERTIES RUN_SERIAL TRUE TIMEOUT 240 LABELS "platform;transaction;member;${backend}")
        endforeach()
    endforeach()
endif()
if(BUILD_TESTING)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        foreach(ranks 1 2)
            set(name nexus_lifecycle_thermal_group_${backend})
            if(ranks EQUAL 2)
                string(APPEND name _mpi2)
            endif()
            add_test(NAME ${name} COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_lifecycle_thermal_group.py --nexus $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/${name} --device ${backend} --ranks ${ranks})
            set_tests_properties(${name} PROPERTIES RUN_SERIAL TRUE TIMEOUT 240 LABELS "platform;transaction;thermal;${backend}")
        endforeach()
    endforeach()
endif()
add_executable(nexus_navier_transaction modules/navier_stokes/tests/transaction_restore.cpp)
target_include_directories(nexus_navier_transaction PRIVATE modules/navier_stokes/include)
target_link_libraries(nexus_navier_transaction PRIVATE Nexus::NavierStokes)
nexus_configure_library(nexus_navier_transaction)
if(BUILD_TESTING)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        add_test(NAME nexus_navier_transaction_${backend} COMMAND nexus_navier_transaction ${backend})
        add_test(NAME nexus_navier_transaction_${backend}_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_navier_transaction> ${backend})
        set_tests_properties(nexus_navier_transaction_${backend} nexus_navier_transaction_${backend}_mpi2 PROPERTIES RUN_SERIAL TRUE TIMEOUT 180 LABELS "navier;transaction;${backend}")
    endforeach()
endif()

# Fifth-batch declarative composition and stored material-input qualification.
add_executable(nexus_composition_state framework/tests/composition_state.cpp)
target_link_libraries(nexus_composition_state PRIVATE Nexus::Framework)
nexus_configure_library(nexus_composition_state)
if(BUILD_TESTING)
    foreach(backend IN LISTS NEXUS_TEST_BACKENDS)
        if(backend STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        foreach(ranks 1 2)
            set(name nexus_composition_${backend}_mpi${ranks})
            add_test(NAME ${name} COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_composition.py --binary $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/${name} --device ${backend} --ranks ${ranks})
            set_tests_properties(${name} PROPERTIES RUN_SERIAL TRUE TIMEOUT 240 LABELS "composition;${backend}")
            set(name nexus_composition_state_${backend}_mpi${ranks})
            add_test(NAME ${name} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} $<TARGET_FILE:nexus_composition_state> ${backend})
            set_tests_properties(${name} PROPERTIES RUN_SERIAL TRUE TIMEOUT 120 LABELS "composition;state;${backend}")
        endforeach()
    endforeach()
endif()

# Install a source-independent SDK for the authoring prototype.


add_executable(nexus_compiled_material framework/tests/compiled_material.cpp)
target_link_libraries(nexus_compiled_material PRIVATE Nexus::Framework)
nexus_configure_library(nexus_compiled_material)
if(BUILD_TESTING)
    add_test(NAME nexus_compiled_material_cpu COMMAND nexus_compiled_material cpu)
    if(MFEM_USE_CUDA)
        add_test(NAME nexus_compiled_material_cuda COMMAND nexus_compiled_material cuda)
        set_tests_properties(nexus_compiled_material_cuda PROPERTIES RUN_SERIAL TRUE)
    endif()
endif()

add_executable(nexus_h1_quadrature framework/tests/h1_quadrature.cpp)
add_executable(nexus_cpu_tiled_action framework/tests/cpu_tiled_action.cpp)
target_link_libraries(nexus_cpu_tiled_action PRIVATE Nexus::Framework)
nexus_configure_library(nexus_cpu_tiled_action)
if(BUILD_TESTING)
    add_test(NAME nexus_cpu_tiled_action COMMAND nexus_cpu_tiled_action)
    set_tests_properties(nexus_cpu_tiled_action PROPERTIES LABELS "platform;discretization;tiled;cpu")
endif()
add_executable(nexus_boundary_response framework/tests/boundary_response.cpp)
add_executable(nexus_local_storage framework/tests/local_storage.cpp)
add_executable(nexus_initial_steady framework/tests/initial_steady.cpp)
target_link_libraries(nexus_local_storage PRIVATE Nexus::Framework)
nexus_configure_library(nexus_local_storage)
target_link_libraries(nexus_initial_steady PRIVATE Nexus::Framework)
nexus_configure_library(nexus_initial_steady)
target_link_libraries(nexus_boundary_response PRIVATE Nexus::Framework)
nexus_configure_library(nexus_boundary_response)
foreach(device IN LISTS NEXUS_TEST_BACKENDS)
    add_test(NAME nexus_local_storage_${device} COMMAND nexus_local_storage ${device})
    add_test(NAME nexus_local_storage_${device}_mpi2
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_local_storage> ${device})
    set_tests_properties(nexus_local_storage_${device} nexus_local_storage_${device}_mpi2 PROPERTIES RUN_SERIAL TRUE)
    add_test(NAME nexus_initial_steady_${device} COMMAND nexus_initial_steady ${device})
    add_test(NAME nexus_initial_steady_${device}_mpi2
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_initial_steady> ${device})
    set_tests_properties(nexus_initial_steady_${device} nexus_initial_steady_${device}_mpi2 PROPERTIES RUN_SERIAL TRUE LABELS "platform;time;steady_init;${device}")
    add_test(NAME nexus_boundary_response_${device} COMMAND nexus_boundary_response ${device})
    add_test(NAME nexus_boundary_response_${device}_mpi2
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_boundary_response> ${device})
    set_tests_properties(nexus_boundary_response_${device} nexus_boundary_response_${device}_mpi2 PROPERTIES RUN_SERIAL TRUE)
endforeach()
target_link_libraries(nexus_h1_quadrature PRIVATE Nexus::Framework)
nexus_configure_library(nexus_h1_quadrature)
if(BUILD_TESTING)
    foreach(device IN LISTS NEXUS_TEST_BACKENDS)
        if(device STREQUAL "cuda" AND NOT MFEM_USE_CUDA)
            continue()
        endif()
        add_test(NAME nexus_h1_quadrature_${device} COMMAND nexus_h1_quadrature ${device})
        add_test(NAME nexus_h1_quadrature_${device}_mpi2
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_h1_quadrature> ${device})
        set_tests_properties(nexus_h1_quadrature_${device} nexus_h1_quadrature_${device}_mpi2 PROPERTIES RUN_SERIAL TRUE)
    endforeach()
endif()

if(BUILD_TESTING)
    foreach(device IN LISTS NEXUS_TEST_BACKENDS)
        foreach(ranks 1 2)
            add_test(NAME nexus_selected_resources_${device}_${ranks}
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/check_selected_resources.py
                    --binary $<TARGET_FILE:nexus> --device ${device} --ranks ${ranks}
                    --output ${CMAKE_CURRENT_BINARY_DIR}/test-results/selected-resources-${device}-${ranks})
            set_tests_properties(nexus_selected_resources_${device}_${ranks} PROPERTIES RUN_SERIAL TRUE LABELS "resources;material;${device}")
        endforeach()
    endforeach()
endif()

if(BUILD_TESTING)
    add_executable(nexus_accepted_material_set framework/tests/accepted_material_set.cpp)
    target_link_libraries(nexus_accepted_material_set PRIVATE Nexus::Framework)
    nexus_configure_executable(nexus_accepted_material_set)
    foreach(device IN LISTS NEXUS_TEST_BACKENDS)
        add_test(NAME nexus_accepted_transaction_${device}
            COMMAND nexus_accepted_material_set ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/accepted-material-set.yaml ${device})
        add_test(NAME nexus_accepted_transaction_${device}_mpi2
            COMMAND ${MPIEXEC_EXECUTABLE} -n 2 $<TARGET_FILE:nexus_accepted_material_set> ${CMAKE_CURRENT_SOURCE_DIR}/tests/system/cases/accepted-material-set.yaml ${device})
        set_tests_properties(nexus_accepted_transaction_${device} nexus_accepted_transaction_${device}_mpi2
            PROPERTIES RUN_SERIAL TRUE LABELS "resources;material;transaction;${device}")
    endforeach()
endif()

# Same quadrature and values, including cache invalidation and MPI.
add_executable(nexus_scalar_observation framework/tests/scalar_observation.cpp)
target_link_libraries(nexus_scalar_observation PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_scalar_observation)
foreach(device IN LISTS NEXUS_TEST_BACKENDS)
  add_test(NAME scalar_observation_${device} COMMAND nexus_scalar_observation ${device})
  add_test(NAME scalar_observation_${device}_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 $<TARGET_FILE:nexus_scalar_observation> ${device})
endforeach()

# Error observations: analytic global norms and real input/default-rule paths.
add_executable(nexus_l2_error_observation framework/tests/l2_error_observation.cpp)
target_link_libraries(nexus_l2_error_observation PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_l2_error_observation)
foreach(device IN LISTS NEXUS_TEST_BACKENDS)
  add_test(NAME l2_error_observation_${device} COMMAND nexus_l2_error_observation ${device})
  add_test(NAME l2_error_observation_${device}_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} -n 2 $<TARGET_FILE:nexus_l2_error_observation> ${device})
  foreach(ranks 1 2)
    add_test(NAME l2_error_input_${device}_${ranks}
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_l2_observations.py
      --binary $<TARGET_FILE:nexus> --device ${device} --ranks ${ranks}
      --output ${TEST_OUTPUT}/l2-error-${device}-${ranks})
    set_tests_properties(l2_error_input_${device}_${ranks} PROPERTIES RUN_SERIAL TRUE TIMEOUT 180 LABELS "observation;${device}")
  endforeach()
  set_tests_properties(l2_error_observation_${device} l2_error_observation_${device}_mpi2 PROPERTIES RUN_SERIAL TRUE TIMEOUT 90 LABELS "observation;${device}")
endforeach()

# A test-only author function paired with the production thermal module.
add_library(nexus_thermal_function_fixture STATIC framework/tests/thermal_function_registration.cpp modules/tutorial/src/LinearTemperature.cpp)
target_include_directories(nexus_thermal_function_fixture PRIVATE modules/tutorial/include)
target_link_libraries(nexus_thermal_function_fixture PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_thermal_function_fixture)
nexus_declare_module(ThermalFunctionQualification TARGET nexus_thermal_function_fixture REGISTER registerThermalFunctionQualification)
nexus_add_application(nexus_thermal_function MODULES HeatTransfer ThermalFunctionQualification)
foreach(device IN LISTS NEXUS_TEST_BACKENDS)
  foreach(ranks 1 2)
    add_test(NAME thermal_resources_${device}_${ranks} COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_thermal_resources.py --binary $<TARGET_FILE:nexus_thermal_function> --output ${CMAKE_BINARY_DIR}/test-results/thermal-resources-${device}-${ranks} --device ${device} --ranks ${ranks})
    set_tests_properties(thermal_resources_${device}_${ranks} PROPERTIES RUN_SERIAL TRUE TIMEOUT 240)
  endforeach()
endforeach()

# Selected-provider identity fixture: linked production thermal path.
add_library(nexus_identity_fixture STATIC framework/tests/material_identity_registration.cpp)
target_link_libraries(nexus_identity_fixture PRIVATE Nexus::Framework)
nexus_configure_executable(nexus_identity_fixture)
nexus_declare_module(MaterialIdentityQualification TARGET nexus_identity_fixture REGISTER registerMaterialIdentityQualification)
nexus_add_application(nexus_identity MODULES HeatTransfer MaterialIdentityQualification)

foreach(device IN LISTS NEXUS_TEST_BACKENDS)
  foreach(ranks 1 2)
    add_test(NAME checkpoint_identity_${device}_${ranks} COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_checkpoint_identity.py --binary $<TARGET_FILE:nexus_identity> --output ${CMAKE_BINARY_DIR}/test-results/checkpoint-identity-${device}-${ranks} --device ${device} --ranks ${ranks})
    add_test(NAME neutron_contract_${device}_${ranks} COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_neutron_contract.py --binary $<TARGET_FILE:nexus> --output ${CMAKE_BINARY_DIR}/test-results/neutron-contract-${device}-${ranks} --device ${device} --ranks ${ranks})
    set_tests_properties(checkpoint_identity_${device}_${ranks} neutron_contract_${device}_${ranks} PROPERTIES RUN_SERIAL TRUE TIMEOUT 240)
  endforeach()
endforeach()

# Observer transactions, independent of physical modules.
if(BUILD_TESTING)
  add_executable(nexus_observation_lifecycle framework/tests/observation_lifecycle.cpp)
  target_link_libraries(nexus_observation_lifecycle PRIVATE Nexus::Framework)
  nexus_configure_executable(nexus_observation_lifecycle)
  foreach(device IN LISTS NEXUS_TEST_BACKENDS)
    add_test(NAME observation_lifecycle_${device} COMMAND nexus_observation_lifecycle ${device})
    add_test(NAME observation_lifecycle_${device}_mpi2 COMMAND ${MPIEXEC_EXECUTABLE} -n 2 $<TARGET_FILE:nexus_observation_lifecycle> ${device})
    set_tests_properties(observation_lifecycle_${device} observation_lifecycle_${device}_mpi2 PROPERTIES RUN_SERIAL TRUE TIMEOUT 60)
  endforeach()
endif()

# Actual Accepted material source values, independently controlled by constant laws.
foreach(device IN LISTS NEXUS_TEST_BACKENDS)
  foreach(ranks 1 2)
    add_test(NAME material_source_identity_${device}_${ranks}
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/system/check_material_source_identity.py
      --binary $<TARGET_FILE:nexus> --output ${TEST_OUTPUT}/material-source-${device}-${ranks}
      --device ${device} --ranks ${ranks})
    set_tests_properties(material_source_identity_${device}_${ranks} PROPERTIES
      RUN_SERIAL TRUE TIMEOUT 120 LABELS "material;state;identity;${device}")
  endforeach()
endforeach()
