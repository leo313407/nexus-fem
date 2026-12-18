cmake_minimum_required(VERSION 3.28)
project(SimplifiedPWR LANGUAGES CXX)
find_package(Nexus CONFIG REQUIRED)
set(PWR_PHYSICS_SOURCES
        src/boundaries/MassInlet.cpp
        src/boundaries/ConductiveOutflow.cpp
        src/functions/AffineTemperature.cpp
        src/functions/AffinePressure.cpp
        src/materials/AbsorptionSection.cpp
        src/materials/Conductivity.cpp
        src/materials/Density.cpp
        src/materials/HeatCapacity.cpp
        src/materials/SensibleEnthalpy.cpp
        src/materials/NeutronDiffusivity.cpp
        src/materials/ProductionSection.cpp
        src/kernels/Absorption.cpp
        src/kernels/AxialVelocity.cpp
        src/kernels/Decay.cpp
        src/kernels/EnergyFlux.cpp
        src/kernels/EnthalpyFlux.cpp
        src/kernels/Exchange.cpp
        src/kernels/FissionHeat.cpp
        src/kernels/FluidMass.cpp
        src/kernels/FluidStorage.cpp
        src/kernels/FluidEnthalpyStorage.cpp
        src/kernels/MassFlux.cpp
        src/kernels/Production.cpp
        src/kernels/SolidStorage.cpp
        src/kernels/SolidSensibleStorage.cpp
        src/boundaries/EnergyOutflow.cpp
        src/boundaries/EnthalpyOutflow.cpp
        src/boundaries/MassOutflow.cpp
        src/functions/TopTemperature.cpp
)
add_library(pwr_physics STATIC ${PWR_PHYSICS_SOURCES})
target_include_directories(pwr_physics PUBLIC include)
target_link_libraries(pwr_physics PUBLIC Nexus::Framework)
if(NEXUS_SDK_CUDA)
    enable_language(CUDA)
    set_source_files_properties(${PWR_PHYSICS_SOURCES} PROPERTIES LANGUAGE CUDA)
    target_compile_options(pwr_physics PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)
    set_target_properties(pwr_physics PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_STANDARD 17 CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
endif()
nexus_add_physics_application(nexus_simplified_pwr
    MODULE simplified_pwr REGISTER registerSimplifiedPWR
    SOURCES src/register.cpp)
target_link_libraries(nexus_simplified_pwr PRIVATE pwr_physics)
target_include_directories(nexus_simplified_pwr PRIVATE include)
include(CTest)
if(BUILD_TESTING)
    add_executable(pwr_criticality_test tests/criticality.cpp src/register.cpp)
    target_link_libraries(pwr_criticality_test PRIVATE Nexus::Framework pwr_physics)
    target_include_directories(pwr_criticality_test PRIVATE include)
    add_executable(pwr_linearization_test tests/linearization.cpp src/register.cpp)
    target_link_libraries(pwr_linearization_test PRIVATE Nexus::Framework pwr_physics)
    target_include_directories(pwr_linearization_test PRIVATE include)
    add_executable(pwr_formula_test tests/formulas.cpp)
    target_link_libraries(pwr_formula_test PRIVATE Nexus::Framework pwr_physics)
    target_include_directories(pwr_formula_test PRIVATE include)
    if(NEXUS_SDK_CUDA)
        set_source_files_properties(tests/criticality.cpp PROPERTIES LANGUAGE CUDA)
        target_compile_options(pwr_criticality_test PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)
        set_target_properties(pwr_criticality_test PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_STANDARD 17)
        set_source_files_properties(tests/formulas.cpp tests/linearization.cpp PROPERTIES LANGUAGE CUDA)
        target_compile_options(pwr_linearization_test PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)
        set_target_properties(pwr_linearization_test PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_STANDARD 17)
        target_compile_options(pwr_formula_test PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)
        set_target_properties(pwr_formula_test PROPERTIES CUDA_SEPARABLE_COMPILATION ON CUDA_STANDARD 17)
    endif()
    set(_pwr_example_case "${CMAKE_CURRENT_SOURCE_DIR}/../../examples/simplified-pwr/steady-newton.yaml")
    if(EXISTS "${_pwr_example_case}")
        add_test(NAME pwr_formula_test COMMAND pwr_formula_test "${_pwr_example_case}" cpu)
        add_test(NAME pwr_linearization_test COMMAND pwr_linearization_test "${_pwr_example_case}" uniform cpu)
    endif()
endif()
