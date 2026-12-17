foreach(required NEXUS SEED_CASE CONTINUOUS_CASE RESTART_CASE OUTPUT RESTART_SCRIPT)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

file(REMOVE_RECURSE "${OUTPUT}")
file(MAKE_DIRECTORY "${OUTPUT}")
foreach(order 1 2 3)
  set(order_output "${OUTPUT}/bdf${order}")
  execute_process(
    COMMAND "${CMAKE_COMMAND}"
      -DNEXUS=${NEXUS}
      -DSEED_CASE=${SEED_CASE}
      -DCONTINUOUS_CASE=${CONTINUOUS_CASE}
      -DRESTART_CASE=${RESTART_CASE}
      -DOUTPUT=${order_output}
      -DBDF_ORDER=${order}
      -P "${RESTART_SCRIPT}"
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  file(WRITE "${OUTPUT}/bdf${order}.stdout.log" "${stdout}")
  file(WRITE "${OUTPUT}/bdf${order}.stderr.log" "${stderr}")
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "BDF${order} restart sequence failed (${result})\n${stdout}\n${stderr}")
  endif()
endforeach()

message(STATUS "BDF1/2/3 continuous/restart sequences and rejection checks passed")
