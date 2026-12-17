foreach(required NEXUS CASE OUTPUT MPIEXEC MPIEXEC_NUMPROC_FLAG)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

file(REMOVE_RECURSE "${OUTPUT}")
file(MAKE_DIRECTORY "${OUTPUT}")
foreach(ranks 1 2 4)
  set(directory "${OUTPUT}/mpi${ranks}")
  file(MAKE_DIRECTORY "${directory}")
  execute_process(
    COMMAND "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" "${ranks}" "${NEXUS}" "${CASE}"
            --device cpu --pa --no-vis --final-time 0.01 --dt 0.001 --max-steps 10
            --output "${directory}" --metrics "${directory}/metrics.json"
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  file(WRITE "${directory}/stdout.log" "${stdout}")
  file(WRITE "${directory}/stderr.log" "${stderr}")
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "Navier CPU ${ranks}-rank run failed (${result})\n${stdout}\n${stderr}")
  endif()
  file(READ "${directory}/metrics.json" rank${ranks}_json)
  string(JSON mpi_size GET "${rank${ranks}_json}" runtime mpi_size)
  if(NOT mpi_size EQUAL ranks)
    message(FATAL_ERROR "Expected MPI size ${ranks}, got ${mpi_size}")
  endif()
endforeach()

function(compare_rank metric_relative metric_absolute ranks)
  string(JSON baseline GET "${rank1_json}" ${ARGN})
  string(JSON candidate GET "${rank${ranks}_json}" ${ARGN})
  execute_process(
    COMMAND awk -v left=${baseline} -v right=${candidate}
            -v rtol=${metric_relative} -v atol=${metric_absolute}
            "BEGIN { scale=(left<0?-left:left); r=(right<0?-right:right); if (r>scale) scale=r; d=left-right; if (d<0) d=-d; exit(d>atol+rtol*scale) }"
    RESULT_VARIABLE comparison)
  if(NOT comparison EQUAL 0)
    message(FATAL_ERROR
      "1/${ranks}-rank mismatch at '${ARGN}': ${baseline} vs ${candidate} (rtol=${metric_relative}, atol=${metric_absolute})")
  endif()
endfunction()

foreach(ranks 2 4)
  compare_rank(1e-6 1e-12 ${ranks} systems flow velocity_l2_error)
  compare_rank(1e-4 1e-11 ${ranks} systems flow pressure_l2_error)
  compare_rank(1e-5 1e-11 ${ranks} systems flow divergence_l2)
  compare_rank(1e-6 1e-12 ${ranks} systems flow kinetic_energy)
  compare_rank(0 1e-10 ${ranks} systems flow net_boundary_mass_flux)
  compare_rank(0 0 ${ranks} systems flow global_true_dofs)
endforeach()

message(STATUS "Navier CPU 1/2/4-rank errors and global diagnostics agree")
