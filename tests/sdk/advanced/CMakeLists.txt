cmake_minimum_required(VERSION 3.28)
project(NexusExternalPhysics LANGUAGES CXX)
find_package(Nexus CONFIG REQUIRED)
if(NOT NEXUS_SOURCE_DIR)
    message(FATAL_ERROR "Set NEXUS_SOURCE_DIR to locate qualification scripts, not build sources")
endif()
set(NEXUS_EXTERNAL_CUDA "${NEXUS_SDK_CUDA}")
add_executable(my_simulator physics.cpp material.cpp lifecycle.cpp exchange.cpp registration.cpp "${NEXUS_APPLICATION_MAIN}")
target_link_libraries(my_simulator PRIVATE Nexus::Framework)
if(NEXUS_SDK_CUDA)
    set_source_files_properties(physics.cpp material.cpp lifecycle.cpp exchange.cpp registration.cpp "${NEXUS_APPLICATION_MAIN}" PROPERTIES LANGUAGE CUDA)
    target_compile_options(my_simulator PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)
    set_target_properties(my_simulator PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_STANDARD 17)
endif()

option(NEXUS_EXTERNAL_QUALIFICATION "Enable external module qualification" ON)
if(NEXUS_EXTERNAL_QUALIFICATION)
    enable_testing()
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME external_equation_contract COMMAND ${Python3_EXECUTABLE}
        ${NEXUS_SOURCE_DIR}/tests/system/check_equation_contract.py --binary $<TARGET_FILE:my_simulator>
        --case ${CMAKE_CURRENT_SOURCE_DIR}/case.yaml --output ${CMAKE_CURRENT_BINARY_DIR}/qualification)
    add_test(NAME external_material_contract COMMAND ${Python3_EXECUTABLE}
        ${NEXUS_SOURCE_DIR}/tests/system/check_material_response.py --binary $<TARGET_FILE:my_simulator>
        --case ${CMAKE_CURRENT_SOURCE_DIR}/material.yaml --output ${CMAKE_CURRENT_BINARY_DIR}/material-qualification)
endif()
if(NEXUS_EXTERNAL_QUALIFICATION)
    foreach(backend cpu cuda)
        if(backend STREQUAL "cuda" AND NOT NEXUS_EXTERNAL_CUDA)
            continue()
        endif()
        foreach(ranks 1 2)
            add_test(NAME external_exchange_${backend}_mpi${ranks} COMMAND ${Python3_EXECUTABLE}
                ${NEXUS_SOURCE_DIR}/tests/system/check_exchange.py --binary $<TARGET_FILE:my_simulator>
                --output ${CMAKE_CURRENT_BINARY_DIR}/exchange-${backend}-mpi${ranks} --device ${backend} --ranks ${ranks})
            set_tests_properties(external_exchange_${backend}_mpi${ranks} PROPERTIES RUN_SERIAL TRUE TIMEOUT 240)
            add_test(NAME external_composition_${backend}_mpi${ranks} COMMAND ${Python3_EXECUTABLE}
                ${NEXUS_SOURCE_DIR}/tests/system/check_composition.py --binary $<TARGET_FILE:my_simulator>
                --output ${CMAKE_CURRENT_BINARY_DIR}/composition-${backend}-mpi${ranks} --device ${backend} --ranks ${ranks} --external)
            set_tests_properties(external_composition_${backend}_mpi${ranks} PROPERTIES RUN_SERIAL TRUE TIMEOUT 180)
        endforeach()
    endforeach()
endif()
