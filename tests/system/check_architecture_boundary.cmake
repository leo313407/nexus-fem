foreach(required NAVIER_APP NAVIER_CASE THERMAL_CASE PLATFORM_ARCHIVE NM OUTPUT SOURCE_ROOT)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()
file(REMOVE_RECURSE "${OUTPUT}")
file(MAKE_DIRECTORY "${OUTPUT}")

execute_process(
  COMMAND "${NAVIER_APP}" "${NAVIER_CASE}" --device cpu --output "${OUTPUT}/navier"
  RESULT_VARIABLE navier_result OUTPUT_VARIABLE navier_stdout ERROR_VARIABLE navier_stderr)
if(NOT navier_result EQUAL 0)
  message(FATAL_ERROR "Independent Navier app failed\n${navier_stdout}\n${navier_stderr}")
endif()

execute_process(
  COMMAND "${NAVIER_APP}" "${THERMAL_CASE}" --device cpu --output "${OUTPUT}/rejected"
  RESULT_VARIABLE reject_result OUTPUT_VARIABLE reject_stdout ERROR_VARIABLE reject_stderr)
if(reject_result EQUAL 0 OR NOT "${reject_stderr}" MATCHES "Unknown module: thermal")
  message(FATAL_ERROR "Navier-only app did not reject an unlinked thermal module\n${reject_stdout}\n${reject_stderr}")
endif()

execute_process(COMMAND "${NM}" -C "${PLATFORM_ARCHIVE}"
  RESULT_VARIABLE nm_result OUTPUT_VARIABLE symbols ERROR_VARIABLE nm_error)
if(NOT nm_result EQUAL 0)
  message(FATAL_ERROR "Cannot inspect platform archive: ${nm_error}")
endif()
if("${symbols}" MATCHES "Nexus::(NavierTransientSystem|TransientThermalSystem|DarcyLinearSystem|StokesLinearSystem)")
  message(FATAL_ERROR "Nexus::Framework contains a concrete physics system")
endif()
if("${symbols}" MATCHES "ScalarCoupledQuadratureCoefficient|updateFeedback|updateFission")
  message(FATAL_ERROR "Nexus::Framework contains a module coefficient law")
endif()

file(READ "${SOURCE_ROOT}/framework/src/app/application.cpp" application_source)
if("${application_source}" MATCHES "coupled_feedback|coupled_fission|fission_source")
  message(FATAL_ERROR "Application orchestration contains scalar physics dispatch")
endif()

file(READ "${SOURCE_ROOT}/framework/src/coupling/quadrature_coefficient.cpp" quadrature_source)
file(READ "${SOURCE_ROOT}/framework/include/nexus/coupling/quadrature_coefficient.hpp" quadrature_header)
set(quadrature_framework_source "${quadrature_source}\n${quadrature_header}")
if("${quadrature_framework_source}" MATCHES "updateFeedback|updateFission|sigma0|Formula::Feedback|Formula::Fission")
  message(FATAL_ERROR "Framework quadrature storage contains a concrete coefficient law")
endif()

file(READ "${SOURCE_ROOT}/framework/include/nexus/config/case_config.hpp" config_source)
if(NOT "${config_source}" MATCHES "map<std::string, std::string> dependencies" OR
   NOT "${config_source}" MATCHES "map<std::string, double> parameters")
  message(FATAL_ERROR "CoefficientConfig must expose only generic dependency and parameter maps")
endif()
if("${config_source}" MATCHES "temperature_system|flux_system|sigma0|viscosity|diffusivity|peclet")
  message(FATAL_ERROR "Framework coefficient schema contains module physics keys")
endif()

# Time integration order is a platform numerical policy, not a physics key.
file(READ "${SOURCE_ROOT}/framework/src/config/case_loader.cpp" loader_source)
file(READ "${SOURCE_ROOT}/framework/src/app/command_line.cpp" command_line_source)
set(framework_frontend_source "${loader_source}\n${command_line_source}")
if("${framework_frontend_source}" MATCHES "coupled_feedback|coupled_fission|viscosity|diffusivity|peclet|neutronics|Navier system")
  message(FATAL_ERROR "Framework loader/CLI contains module-specific configuration dispatch")
endif()

file(GLOB diffusion_sources
  "${SOURCE_ROOT}/modules/diffusion/src/*.cpp"
  "${SOURCE_ROOT}/modules/diffusion/include/*.hpp")
set(diffusion_source "")
foreach(path IN LISTS diffusion_sources)
  file(READ "${path}" content)
  string(APPEND diffusion_source "\n${content}")
endforeach()
if("${diffusion_source}" MATCHES "FormLinearSystem|CGSolver|HypreBoomerAMG|ScalarLinearSystem")
  message(FATAL_ERROR "Diffusion module owns a platform assembly or solve lifecycle")
endif()

foreach(obsolete framework/include/nexus/equation/scalar_equation.hpp
    framework/src/problem/scalar_problem.cpp framework/src/problem/transient_scalar_problem.cpp
    framework/src/system/composable_scalar_system.cpp)
  if(EXISTS "${SOURCE_ROOT}/${obsolete}")
    message(FATAL_ERROR "Duplicate scalar execution path remains: ${obsolete}")
  endif()
endforeach()

file(READ "${SOURCE_ROOT}/modules/heat_transfer/src/thermal_transport_terms.cpp"
  thermal_system_source)
if("${thermal_system_source}" MATCHES "FormSystemMatrix|BilinearForm|LinearForm|CGSolver|GMRESSolver|HypreSmoother|AddDomainIntegrator|AddBoundaryIntegrator")
  message(FATAL_ERROR "TransientThermalSystem owns an MFEM assembly or solve lifecycle")
endif()

message(STATUS "Independent composition, generic schema, and framework archive boundary accepted")
