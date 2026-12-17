foreach(required MPIEXEC MPIEXEC_NUMPROC_FLAG NEXUS CASE)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

execute_process(
  COMMAND "${MPIEXEC}" --version
  RESULT_VARIABLE launcher_result
  OUTPUT_VARIABLE launcher_stdout
  ERROR_VARIABLE launcher_stderr)
if(NOT launcher_result EQUAL 0)
  message(FATAL_ERROR "Cannot query MPI launcher: ${launcher_stderr}")
endif()
string(REGEX MATCH "Version:[ \t]*([0-9]+\\.[0-9]+\\.[0-9]+)"
       launcher_match "${launcher_stdout}")
if(NOT launcher_match)
  message(FATAL_ERROR "Cannot parse MPI launcher version:\n${launcher_stdout}")
endif()
set(launcher_version "${CMAKE_MATCH_1}")

execute_process(
  COMMAND "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" 1 "${NEXUS}" "${CASE}"
          --device cpu --inspect
  RESULT_VARIABLE runtime_result
  OUTPUT_VARIABLE runtime_stdout
  ERROR_VARIABLE runtime_stderr)
if(NOT runtime_result EQUAL 0)
  message(FATAL_ERROR "MPI runtime probe failed: ${runtime_stderr}\n${runtime_stdout}")
endif()
string(REGEX MATCH "MPI runtime: [^\n]*Version:[ \t]*([0-9]+\\.[0-9]+\\.[0-9]+)"
       runtime_match "${runtime_stdout}")
if(NOT runtime_match)
  message(FATAL_ERROR "Cannot parse linked MPI runtime version:\n${runtime_stdout}")
endif()
set(runtime_version "${CMAKE_MATCH_1}")
if(NOT launcher_version STREQUAL runtime_version)
  message(FATAL_ERROR
    "MPI launcher/runtime mismatch: launcher=${launcher_version}, runtime=${runtime_version}\n"
    "launcher=${MPIEXEC}\n${launcher_stdout}\n${runtime_stdout}")
endif()
message(STATUS "MPI identity accepted: launcher/runtime MPICH ${runtime_version}")
