foreach(required NEXUS CASE OUTPUT)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

file(REMOVE_RECURSE "${OUTPUT}")
execute_process(
  COMMAND "${NEXUS}" "${CASE}" --device cpu --no-pa --no-vis
          --final-time 0.03 --max-steps 3
          --output "${OUTPUT}" --metrics metrics.json
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "MIPR three-field case failed (${result})\n${stdout}\n${stderr}")
endif()
file(READ "${OUTPUT}/metrics.json" json)

function(json_get output)
  string(JSON value ERROR_VARIABLE error GET "${json}" ${ARGN})
  if(error)
    message(FATAL_ERROR "Missing metrics path '${ARGN}': ${error}")
  endif()
  set(${output} "${value}" PARENT_SCOPE)
endfunction()

function(require_less label actual limit)
  if(NOT "${actual}" LESS "${limit}")
    message(FATAL_ERROR "${label}: expected ${actual} < ${limit}")
  endif()
endfunction()

function(require_greater label actual limit)
  if(NOT "${actual}" GREATER "${limit}")
    message(FATAL_ERROR "${label}: expected ${actual} > ${limit}")
  endif()
endfunction()

json_get(steps time accepted_steps)
json_get(fast systems Neutronics fast_flux_mean)
json_get(thermal systems Neutronics thermal_flux_mean)
json_get(k_inf systems Neutronics material.k_infinity)
json_get(feedback_min systems Neutronics material.temperature_min)
json_get(temperature_min systems Thermal temperature.min)
json_get(temperature_max systems Thermal temperature.max)
json_get(source systems Thermal balance.source)
json_get(balance systems Thermal balance.residual_normalized)
json_get(kinetic_energy systems Flow kinetic_energy)
json_get(cfl systems Flow cfl)
string(JSON coupling_count LENGTH "${json}" coupling)

if(NOT "${steps}" STREQUAL "3")
  message(FATAL_ERROR "Expected 3 accepted MIPR steps, got ${steps}")
endif()
if(NOT "${coupling_count}" STREQUAL "6")
  message(FATAL_ERROR "Expected 6 MIPR coupling edges, got ${coupling_count}")
endif()
require_greater("fast-group fixed-source flux" "${fast}" "0")
require_greater("thermal-group fixed-source flux" "${thermal}" "0")
require_less("subcritical k-infinity" "${k_inf}" "1")
require_greater("neutronics temperature feedback" "${feedback_min}" "300")
require_greater("minimum temperature" "${temperature_min}" "300")
require_greater("maximum temperature" "${temperature_max}" "${temperature_min}")
require_greater("fission heat source" "${source}" "0")
execute_process(
  COMMAND /bin/bash -c
    "awk 'BEGIN { area=6720.0; energy=3.204e-11; s1=4.115e-5; s2=2.0515e-3; beta=-3.0e-4; base=area*energy*(s1*(${fast})+s2*(${thermal})); lower=base*exp(beta*((${temperature_max})-300.0)); upper=base*exp(beta*((${temperature_min})-300.0)); value=(${source}); exit !(value>=lower*(1.0-1e-8) && value<=upper*(1.0+1e-8)) }'"
  RESULT_VARIABLE source_consistency)
if(NOT source_consistency EQUAL 0)
  message(FATAL_ERROR
    "Fission heat is inconsistent with the two-group nuSigma_f/nu values: ${source}")
endif()
require_less("thermal balance residual" "${balance}" "1e-8")
require_greater("natural-convection kinetic energy" "${kinetic_energy}" "0")
require_greater("flow CFL" "${cfl}" "0")

message(STATUS
  "MIPR coupled case accepted: flux=[${fast}, ${thermal}], T=[${temperature_min}, ${temperature_max}], CFL=${cfl}")
