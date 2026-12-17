foreach(required NEXUS CASE OUTPUT)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

file(REMOVE_RECURSE "${OUTPUT}")
execute_process(
  COMMAND "${NEXUS}" "${CASE}" --device cpu --no-pa --no-vis
          --output "${OUTPUT}" --metrics metrics.json
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "Thermal Robin equilibrium failed (${result})\n${stdout}\n${stderr}")
endif()
file(READ "${OUTPUT}/metrics.json" json)

function(json_get output)
  string(JSON value ERROR_VARIABLE error GET "${json}" ${ARGN})
  if(error)
    message(FATAL_ERROR "Missing metrics path '${ARGN}': ${error}")
  endif()
  set(${output} "${value}" PARENT_SCOPE)
endfunction()

function(require_abs_less label actual limit)
  execute_process(
    COMMAND /bin/bash -c
            "awk 'BEGIN { value=(${actual}); if (value<0) value=-value; exit !(value<(${limit})) }'"
    RESULT_VARIABLE comparison)
  if(NOT comparison EQUAL 0)
    message(FATAL_ERROR "${label}: expected |${actual}| < ${limit}")
  endif()
endfunction()

json_get(minimum systems heat temperature.min)
json_get(maximum systems heat temperature.max)
json_get(boundary systems heat balance.boundary_flux)
json_get(balance systems heat balance.residual)
json_get(steps time accepted_steps)
require_abs_less("minimum-temperature equilibrium error" "${minimum}-300.0" "1e-9")
require_abs_less("maximum-temperature equilibrium error" "${maximum}-300.0" "1e-9")
require_abs_less("net Robin flux" "${boundary}" "1e-9")
require_abs_less("absolute thermal balance" "${balance}" "1e-9")
if(NOT "${steps}" STREQUAL "3")
  message(FATAL_ERROR "Expected 3 accepted Robin steps, got ${steps}")
endif()

message(STATUS "Thermal Robin equilibrium accepted: T=[${minimum}, ${maximum}]")
