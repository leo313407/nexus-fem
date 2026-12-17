foreach(required NEXUS CASE OUTPUT)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()
file(REMOVE_RECURSE "${OUTPUT}")
file(MAKE_DIRECTORY "${OUTPUT}")
set(command "${NEXUS}" "${CASE}" --device cpu --output "${OUTPUT}"
            --metrics "${OUTPUT}/metrics.json")
if(DEFINED MPIEXEC AND DEFINED NPROCS AND NPROCS GREATER 1)
  list(PREPEND command "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" "${NPROCS}")
endif()
execute_process(
  COMMAND ${command}
  RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
if(NOT result EQUAL 2)
  message(FATAL_ERROR "Expected CFL rejection exit 2, got ${result}\n${stdout}\n${stderr}")
endif()
file(READ "${OUTPUT}/metrics.json" json)
string(JSON exit_code GET "${json}" exit_code)
string(JSON attempted GET "${json}" time attempted_steps)
string(JSON accepted GET "${json}" time accepted_steps)
string(JSON step GET "${json}" time step)
string(JSON time GET "${json}" time time)
string(JSON cfl GET "${json}" systems flow cfl)
string(JSON max_cfl GET "${json}" systems flow max_cfl)
if(NOT exit_code EQUAL 2 OR NOT attempted EQUAL 1 OR NOT accepted EQUAL 0 OR
   NOT step EQUAL 0 OR NOT time EQUAL 0)
  message(FATAL_ERROR "Rejected step polluted accepted time state: ${json}")
endif()
# Transactional diagnostics describe the restored accepted state. Obtain the
# attempted CFL from a counterfactual step that differs only in the rejection
# limit, keeping dt, physics and all solver tolerances unchanged.
if(NOT cfl EQUAL 0)
  message(FATAL_ERROR "Rejected step did not restore its accepted CFL diagnostic")
endif()
set(control_command "${NEXUS}" "${CASE}" --device cpu
    --parameter flow.max_cfl=1.0e30 --output "${OUTPUT}/threshold-control"
    --metrics "${OUTPUT}/threshold-control/metrics.json")
if(DEFINED MPIEXEC AND DEFINED NPROCS AND NPROCS GREATER 1)
  list(PREPEND control_command "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" "${NPROCS}")
endif()
execute_process(COMMAND ${control_command}
    RESULT_VARIABLE control_result OUTPUT_VARIABLE control_stdout ERROR_VARIABLE control_stderr)
if(NOT control_result EQUAL 0)
  message(FATAL_ERROR "CFL threshold control failed (${control_result})\n${control_stdout}\n${control_stderr}")
endif()
file(READ "${OUTPUT}/threshold-control/metrics.json" control_json)
string(JSON control_cfl GET "${control_json}" systems flow cfl)
string(JSON control_steps GET "${control_json}" time accepted_steps)
if(NOT control_cfl GREATER max_cfl OR NOT control_steps EQUAL 1)
  message(FATAL_ERROR "Same physical step did not exceed the original CFL limit: ${control_cfl} / ${max_cfl}")
endif()
message(STATUS "CFL rejection preserved accepted state; threshold control proves cause: ${control_cfl} > ${max_cfl}")
