foreach(required NEXUS CASE OUTPUT DEVICE)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

file(REMOVE_RECURSE "${OUTPUT}")
execute_process(
  COMMAND "${NEXUS}" "${CASE}" --device "${DEVICE}" --output "${OUTPUT}"
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 0)
  message(FATAL_ERROR "Critical two-group case failed (${result})\n${stdout}\n${stderr}")
endif()
file(READ "${OUTPUT}/metrics.json" json)
string(JSON solve_mode ERROR_VARIABLE error GET "${json}" solve_mode)
if(error OR NOT solve_mode STREQUAL "eigenvalue")
  message(FATAL_ERROR "Expected eigenvalue workflow, got '${solve_mode}': ${error}")
endif()
string(JSON k ERROR_VARIABLE error GET "${json}" systems critical eigenvalue)
if(error)
  message(FATAL_ERROR "Missing eigenvalue diagnostic: ${error}")
endif()
string(JSON residual ERROR_VARIABLE error GET "${json}" systems critical eigen_residual_norm)
if(error)
  message(FATAL_ERROR "Missing eigen residual diagnostic: ${error}")
endif()
execute_process(
  COMMAND /bin/bash -c
    "awk 'BEGIN { k=${k}; r=${residual}; exit !(k>0 && r<1e-8) }'"
  RESULT_VARIABLE comparison)
if(NOT comparison EQUAL 0)
  message(FATAL_ERROR "Invalid critical result: k=${k}, residual=${residual}")
endif()
message(STATUS "Critical two-group ${DEVICE} accepted: k=${k}, residual=${residual}")
