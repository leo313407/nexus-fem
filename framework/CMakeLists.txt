# These files retain separate numerical responsibilities and one private owner.
# CMake 3.28 has no CUDA unity support. Generate only this finite compilation
# group; do not combine unrelated framework or physics files. Separate mode is
# retained for a controlled build/registration comparison with identical code.
option(NEXUS_SEPARATE_PLAN_COMPILATION "Compile private plan files separately (attribution control)" OFF)
set(NEXUS_PLAN_IMPLEMENTATION_SOURCES
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_compile.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_native.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_local.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_tiled.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_action.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_stabilization.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_tangent.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/discrete_plan_preconditioner.cpp
)
if(NEXUS_SEPARATE_PLAN_COMPILATION)
    set(NEXUS_PLAN_COMPILATION_SOURCES ${NEXUS_PLAN_IMPLEMENTATION_SOURCES})
else()
    set(NEXUS_PLAN_COMPILATION_UNIT "${CMAKE_CURRENT_BINARY_DIR}/generated/discrete_plan_compilation.cpp")
    set(NEXUS_PLAN_COMPILATION_CONTENT "// Generated private plan compilation group.\n")
    foreach(source IN LISTS NEXUS_PLAN_IMPLEMENTATION_SOURCES)
        string(APPEND NEXUS_PLAN_COMPILATION_CONTENT "#include \"${source}\"\n")
    endforeach()
    file(GENERATE OUTPUT "${NEXUS_PLAN_COMPILATION_UNIT}" CONTENT "${NEXUS_PLAN_COMPILATION_CONTENT}")
    set(NEXUS_PLAN_COMPILATION_SOURCES "${NEXUS_PLAN_COMPILATION_UNIT}")
endif()

set(NEXUS_PLATFORM_SOURCES
    ${PROJECT_SOURCE_DIR}/framework/src/authoring/parameters.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/authoring/components.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/app/application.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/app/command_line.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/config/case_fingerprint.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/config/case_loader.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/config/numeric_data.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/config/numeric_table.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/compat/hypre_compat.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/coupling/coupling_graph.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/coupling/quadrature_coefficient.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/coupling/transfer_operator.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/domain_integral.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/standard_observations.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/observation_set.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/observation_components.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/scalar_l2_observation.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/l2_error.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/scalar_integral.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/diagnostics/observable_components.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/boundary/boundary_marker.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/boundary/directional_boundary_condition.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/field/field_resources.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/contribution_resources.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/field/field_registry.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/mesh/mesh_registry.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/rt_l2_divergence.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/assembly_result.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/volume_quadrature.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/h1_quadrature_data.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/h1_quadrature_view.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/equation_execution.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/equation_composition.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/dependency.cpp
    ${NEXUS_PLAN_COMPILATION_SOURCES}
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/h1_volume_quadrature.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/discretization/block_assembly_factory.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/system/block_linear_system.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/linear_algebra/block_layout.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/linear_algebra/block_operator_graph.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/coefficient/coefficient_registry.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/coefficient/bound_vector_coefficient.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/coefficient/expression_scalar_coefficient.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/coefficient/table_scalar_coefficient.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/krylov_solver_factory.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/local_ilu.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/eigen_solver.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/fixed_point.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/linearization_audit.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/solve_group.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/dependency_schedule.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/stationary_driver.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/steady_driver.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/eigenvalue_driver.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/solver/pressure_solver_service.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/registry/component_registry.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/registry/block_operators.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/registry/component_parameter_schema.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/runtime/mpi_performance.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/runtime/runtime_context.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/time/bdf.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/time/vector_history.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/time/member_step_data.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/time/time_driver.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/visualization/paraview_writer.cpp)
list(APPEND NEXUS_PLATFORM_SOURCES
    ${PROJECT_SOURCE_DIR}/framework/src/material/frozen_response_coefficient.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/bound_scalar_family.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/local_property_batch.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/scalar_material_response.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_key.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_unit.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_descriptor.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/accepted_material_set.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_state_store.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/scalar_material_trials.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_region_map.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_catalog.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/property_provider_registry.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_property_coefficient.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_response_projection.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_property_cache.cpp
    ${PROJECT_SOURCE_DIR}/framework/src/material/material_runtime.cpp)
add_library(nexus_framework STATIC ${NEXUS_PLATFORM_SOURCES})
nexus_configure_library(nexus_framework)
add_library(Nexus::Framework ALIAS nexus_framework)
set_property(TARGET nexus_framework PROPERTY NEXUS_LAYER framework)
