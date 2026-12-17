foreach(required NEXUS SEED_CASE CONTINUOUS_CASE RESTART_CASE OUTPUT)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

set(checkpoint "/tmp/nexus-flow-thermal-checkpoint")
set(restart_checkpoint "/tmp/nexus-flow-thermal-restart-checkpoint")
file(REMOVE_RECURSE "${checkpoint}" "${restart_checkpoint}" "${OUTPUT}")
file(MAKE_DIRECTORY "${OUTPUT}")

function(run_case case name)
  set(directory "${OUTPUT}/${name}")
  file(MAKE_DIRECTORY "${directory}")
  set(command "${NEXUS}" "${case}" --device cpu --output "${directory}"
              --metrics "${directory}/metrics.json")
  if(DEFINED BDF_ORDER)
    list(APPEND command --execution "flow.bdf_order=${BDF_ORDER}")
  endif()
  if(DEFINED MPIEXEC AND DEFINED NPROCS AND NPROCS GREATER 1)
    list(PREPEND command "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" "${NPROCS}")
  endif()
  execute_process(
    COMMAND ${command}
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} failed (${result})\n${stdout}\n${stderr}")
  endif()
endfunction()

run_case("${SEED_CASE}" seed)
run_case("${CONTINUOUS_CASE}" continuous)
run_case("${RESTART_CASE}" restart)
file(READ "${OUTPUT}/continuous/metrics.json" continuous)
file(READ "${OUTPUT}/restart/metrics.json" restart)

if(DEFINED BDF_ORDER)
  string(JSON continuous_bdf_order GET "${continuous}" systems flow bdf_order)
  string(JSON restart_bdf_order GET "${restart}" systems flow bdf_order)
  if(NOT continuous_bdf_order EQUAL BDF_ORDER OR NOT restart_bdf_order EQUAL BDF_ORDER)
    message(FATAL_ERROR
      "BDF order override mismatch: expected ${BDF_ORDER}, got continuous/restart ${continuous_bdf_order}/${restart_bdf_order}")
  endif()
endif()

function(compare_metric)
  string(JSON left GET "${continuous}" ${ARGN})
  string(JSON right GET "${restart}" ${ARGN})
  if(NOT "${left}" STREQUAL "${right}")
    message(FATAL_ERROR "Restart mismatch at '${ARGN}': ${left} vs ${right}")
  endif()
endfunction()

compare_metric(systems flow field_discrete_l2_norm)
compare_metric(systems flow cfl)
compare_metric(systems flow divergence_l2)
compare_metric(systems flow net_boundary_mass_flux)
compare_metric(systems flow kinetic_energy)
compare_metric(systems heat field_discrete_l2_norm)
compare_metric(systems heat energy)
string(JSON continuous_steps GET "${continuous}" time accepted_steps)
string(JSON restart_steps GET "${restart}" time accepted_steps)
if(NOT continuous_steps EQUAL 10 OR NOT restart_steps EQUAL 10)
  message(FATAL_ERROR "Restart did not finish at accepted step 10")
endif()

set(wrong_case_directory "${OUTPUT}/wrong-fingerprint")
file(MAKE_DIRECTORY "${wrong_case_directory}")
set(wrong_case_command "${NEXUS}" "${RESTART_CASE}" --device cpu
                       --dt 0.002 --output "${wrong_case_directory}")
if(DEFINED BDF_ORDER)
  list(APPEND wrong_case_command --execution "flow.bdf_order=${BDF_ORDER}")
endif()
if(DEFINED MPIEXEC AND DEFINED NPROCS AND NPROCS GREATER 1)
  list(PREPEND wrong_case_command "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" "${NPROCS}")
endif()
execute_process(COMMAND ${wrong_case_command}
  RESULT_VARIABLE wrong_case_result OUTPUT_VARIABLE wrong_case_stdout ERROR_VARIABLE wrong_case_stderr)
if(wrong_case_result EQUAL 0 OR
   NOT wrong_case_stderr MATCHES "Checkpoint case fingerprint mismatch")
  message(FATAL_ERROR
    "Restart with a different physics fingerprint was not rejected\n${wrong_case_stdout}\n${wrong_case_stderr}")
endif()

file(APPEND "${checkpoint}/step-00000005/systems/flow/rank-00000000/partition.txt"
            "corrupt partition metadata\n")
set(wrong_partition_directory "${OUTPUT}/wrong-partition")
file(MAKE_DIRECTORY "${wrong_partition_directory}")
set(wrong_partition_command "${NEXUS}" "${RESTART_CASE}" --device cpu
                            --output "${wrong_partition_directory}")
if(DEFINED BDF_ORDER)
  list(APPEND wrong_partition_command --execution "flow.bdf_order=${BDF_ORDER}")
endif()
if(DEFINED MPIEXEC AND DEFINED NPROCS AND NPROCS GREATER 1)
  list(PREPEND wrong_partition_command "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" "${NPROCS}")
endif()
execute_process(COMMAND ${wrong_partition_command}
  RESULT_VARIABLE wrong_partition_result OUTPUT_VARIABLE wrong_partition_stdout
  ERROR_VARIABLE wrong_partition_stderr)
if(wrong_partition_result EQUAL 0 OR
   NOT wrong_partition_stderr MATCHES "checkpoint validation failed")
  message(FATAL_ERROR
    "Restart with corrupted rank metadata was not rejected collectively\n${wrong_partition_stdout}\n${wrong_partition_stderr}")
endif()

message(STATUS
  "BDF3 continuous/restart identity and fingerprint/partition rejection checks passed")
