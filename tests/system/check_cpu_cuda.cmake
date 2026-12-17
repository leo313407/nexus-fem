foreach(required NEXUS CASE OUTPUT MODE)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()
file(REMOVE_RECURSE "${OUTPUT}")
file(MAKE_DIRECTORY "${OUTPUT}/cpu" "${OUTPUT}/cuda")

foreach(device cpu cuda)
  if(DEFINED CHECKPOINT_DIRECTORY)
    file(REMOVE_RECURSE "${CHECKPOINT_DIRECTORY}")
  endif()
  set(run_command "${NEXUS}" "${CASE}" --device "${device}"
      --no-vis --output "${OUTPUT}/${device}"
      --metrics "${OUTPUT}/${device}/metrics.json")
  if(DEFINED FINAL_TIME)
    list(APPEND run_command --final-time "${FINAL_TIME}")
  endif()
  if(DEFINED DT)
    list(APPEND run_command --dt "${DT}")
  endif()
  if(DEFINED MAX_STEPS)
    list(APPEND run_command --max-steps "${MAX_STEPS}")
  endif()
  if(DEFINED MPIEXEC)
    set(run_command "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" 1 ${run_command})
  endif()
  execute_process(
    COMMAND ${run_command}
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${MODE}/${device} failed (${result})\n${stdout}\n${stderr}")
  endif()
  file(READ "${OUTPUT}/${device}/metrics.json" ${device}_json)
endforeach()

function(compare_relative tolerance)
  string(JSON cpu_value GET "${cpu_json}" ${ARGN})
  string(JSON cuda_value GET "${cuda_json}" ${ARGN})
  execute_process(
    COMMAND awk -v left=${cpu_value} -v right=${cuda_value} -v tolerance=${tolerance}
            "BEGIN { scale=(left<0?-left:left); r=(right<0?-right:right); if (r>scale) scale=r; if (scale<1e-30) scale=1; d=left-right; if (d<0) d=-d; exit(d/scale>tolerance) }"
    RESULT_VARIABLE comparison)
  if(NOT comparison EQUAL 0)
    message(FATAL_ERROR "CPU/CUDA mismatch at '${ARGN}': ${cpu_value} vs ${cuda_value}, tolerance=${tolerance}")
  endif()
endfunction()

function(compare_close relative_tolerance absolute_tolerance)
  string(JSON cpu_value GET "${cpu_json}" ${ARGN})
  string(JSON cuda_value GET "${cuda_json}" ${ARGN})
  execute_process(
    COMMAND awk -v left=${cpu_value} -v right=${cuda_value}
            -v rtol=${relative_tolerance} -v atol=${absolute_tolerance}
            "BEGIN { scale=(left<0?-left:left); r=(right<0?-right:right); if (r>scale) scale=r; d=left-right; if (d<0) d=-d; exit(d>atol+rtol*scale) }"
    RESULT_VARIABLE comparison)
  if(NOT comparison EQUAL 0)
    message(FATAL_ERROR
      "CPU/CUDA mismatch at '${ARGN}': ${cpu_value} vs ${cuda_value}, relative tolerance=${relative_tolerance}, absolute tolerance=${absolute_tolerance}")
  endif()
endfunction()

function(require_less_both limit)
  string(JSON cpu_value GET "${cpu_json}" ${ARGN})
  string(JSON cuda_value GET "${cuda_json}" ${ARGN})
  if(NOT cpu_value LESS limit OR NOT cuda_value LESS limit)
    message(FATAL_ERROR
      "Expected CPU/CUDA '${ARGN}' below ${limit}, got ${cpu_value}/${cuda_value}")
  endif()
endfunction()

function(compare_values label left right tolerance)
  execute_process(
    COMMAND awk -v left=${left} -v right=${right} -v tolerance=${tolerance}
            "BEGIN { scale=(left<0?-left:left); r=(right<0?-right:right); if (r>scale) scale=r; if (scale<1e-30) scale=1; d=left-right; if (d<0) d=-d; exit(d/scale>tolerance) }"
    RESULT_VARIABLE comparison)
  if(NOT comparison EQUAL 0)
    message(FATAL_ERROR
      "${label} mismatch: ${left} vs ${right}, relative tolerance=${tolerance}")
  endif()
endfunction()

function(run_mfem_reference device bdf_order output_prefix)
  if(NOT DEFINED REFERENCE OR NOT DEFINED MPIEXEC)
    message(FATAL_ERROR "REFERENCE and MPIEXEC are required for MFEM comparison")
  endif()
  execute_process(
    COMMAND "${MPIEXEC}" "${MPIEXEC_NUMPROC_FLAG}" 1 "${REFERENCE}"
            -d "${device}" -us -rs 3 -o 3 -dt "${DT}" -tf "${FINAL_TIME}"
            -bo "${bdf_order}" -no-vis
    WORKING_DIRECTORY "${REFERENCE_WORKING_DIRECTORY}"
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  file(WRITE "${OUTPUT}/${output_prefix}.stdout.log" "${stdout}")
  file(WRITE "${OUTPUT}/${output_prefix}.stderr.log" "${stderr}")
  if(NOT result EQUAL 0)
    message(FATAL_ERROR
      "MFEM reference ${device}/BDF${bdf_order} failed (${result})\n${stdout}\n${stderr}")
  endif()
  string(REGEX MATCH
    "NAVIER_MMS_FINAL time=([^ ]+) velocity_l2_error=([^ ]+) pressure_l2_error=([^ ]+) bdf_order=([123])"
    final_line "${stdout}")
  if(NOT final_line)
    message(FATAL_ERROR
      "MFEM reference ${device}/BDF${bdf_order} did not report NAVIER_MMS_FINAL")
  endif()
  set(${output_prefix}_time "${CMAKE_MATCH_1}" PARENT_SCOPE)
  set(${output_prefix}_velocity "${CMAKE_MATCH_2}" PARENT_SCOPE)
  set(${output_prefix}_pressure "${CMAKE_MATCH_3}" PARENT_SCOPE)
endfunction()

if(MODE STREQUAL "navier")
  compare_relative(0.001 systems flow field_discrete_l2_norm)
  compare_relative(0.001 systems flow cfl)
  compare_close(0.001 1e-9 systems flow final_norm)
  require_less_both(5e-5 systems flow divergence_l2)
  compare_close(0.001 1e-10 systems flow net_boundary_mass_flux)
  compare_relative(0.001 systems flow kinetic_energy)
elseif(MODE STREQUAL "navier_long")
  compare_relative(1e-9 systems flow field_discrete_l2_norm)
  compare_relative(1e-9 systems flow cfl)
  compare_relative(1e-6 systems flow velocity_l2_error)
  compare_relative(1e-6 systems flow pressure_l2_error)
  compare_close(1e-6 1e-10 systems flow divergence_l2)
  compare_close(1e-6 1e-10 systems flow net_boundary_mass_flux)
  compare_relative(1e-6 systems flow kinetic_energy)
  require_less_both(5e-5 systems flow velocity_l2_error)
  require_less_both(1e-3 systems flow pressure_l2_error)
  string(JSON cpu_steps GET "${cpu_json}" time accepted_steps)
  string(JSON cuda_steps GET "${cuda_json}" time accepted_steps)
  if(NOT cpu_steps EQUAL 100 OR NOT cuda_steps EQUAL 100)
    message(FATAL_ERROR "Expected 100 accepted steps, got CPU/CUDA ${cpu_steps}/${cuda_steps}")
  endif()
  if(DEFINED REFERENCE)
    run_mfem_reference(cpu 1 reference_cpu_bdf1)
    run_mfem_reference(cuda 1 reference_cuda_bdf1)
    run_mfem_reference(cpu 3 reference_cpu_bdf3)
    run_mfem_reference(cuda 3 reference_cuda_bdf3)

    string(JSON nexus_cpu_velocity GET "${cpu_json}" systems flow velocity_l2_error)
    string(JSON nexus_cuda_velocity GET "${cuda_json}" systems flow velocity_l2_error)
    string(JSON nexus_cpu_pressure GET "${cpu_json}" systems flow pressure_l2_error)
    string(JSON nexus_cuda_pressure GET "${cuda_json}" systems flow pressure_l2_error)
    compare_values("NEXUS/MFEM CPU BDF1 velocity"
      "${nexus_cpu_velocity}" "${reference_cpu_bdf1_velocity}" 1e-8)
    compare_values("NEXUS/MFEM CUDA BDF1 velocity"
      "${nexus_cuda_velocity}" "${reference_cuda_bdf1_velocity}" 1e-8)
    compare_values("NEXUS/MFEM CPU BDF1 pressure"
      "${nexus_cpu_pressure}" "${reference_cpu_bdf1_pressure}" 1e-8)
    compare_values("NEXUS/MFEM CUDA BDF1 pressure"
      "${nexus_cuda_pressure}" "${reference_cuda_bdf1_pressure}" 1e-8)
    compare_values("MFEM BDF3 CPU/CUDA velocity"
      "${reference_cpu_bdf3_velocity}" "${reference_cuda_bdf3_velocity}" 1e-7)
    compare_values("MFEM BDF3 CPU/CUDA pressure"
      "${reference_cpu_bdf3_pressure}" "${reference_cuda_bdf3_pressure}" 2e-4)
  endif()
elseif(MODE STREQUAL "two_mesh")
  compare_relative(0.005 systems flow field_discrete_l2_norm)
  compare_relative(0.005 systems heat field_discrete_l2_norm)
  compare_relative(0.005 systems heat transport.velocity_norm)
  compare_relative(0.005 systems heat energy)
elseif(MODE STREQUAL "two_group")
  compare_relative(1e-10 systems two_group fast_flux_mean)
  compare_relative(1e-10 systems two_group thermal_flux_mean)
  compare_relative(1e-12 systems two_group material.k_infinity)
  require_less_both(1e-8 systems two_group block_residual_norm)
  string(JSON cpu_assembly GET "${cpu_json}" systems two_group assembly)
  string(JSON cuda_assembly GET "${cuda_json}" systems two_group assembly)
  if(NOT cpu_assembly STREQUAL "full" OR NOT cuda_assembly STREQUAL "partial")
    message(FATAL_ERROR
      "Two-group auto assembly must resolve to CPU/full and CUDA/partial, got ${cpu_assembly}/${cuda_assembly}")
  endif()
elseif(MODE STREQUAL "mipr")
  compare_relative(1e-8 systems Neutronics fast_flux_mean)
  compare_relative(1e-8 systems Neutronics thermal_flux_mean)
  compare_relative(1e-10 systems Neutronics material.k_infinity)
  compare_close(1e-10 1e-9 systems Neutronics material.temperature_min)
  compare_close(1e-10 1e-9 systems Neutronics material.temperature_max)
  compare_relative(1e-6 systems Flow field_discrete_l2_norm)
  compare_relative(1e-6 systems Flow cfl)
  compare_relative(1e-6 systems Flow kinetic_energy)
  compare_relative(5e-5 systems Flow divergence_l2)
  compare_close(1e-10 1e-9 systems Flow buoyancy_temperature_min)
  compare_close(1e-10 1e-9 systems Flow buoyancy_temperature_max)
  compare_close(1e-10 1e-9 systems Thermal temperature.min)
  compare_close(1e-10 1e-9 systems Thermal temperature.max)
  compare_relative(1e-8 systems Thermal balance.source)
  compare_relative(1e-10 systems Thermal energy)
  require_less_both(1e-8 systems Thermal balance.residual_normalized)

  string(JSON cpu_neutronics_assembly GET "${cpu_json}" systems Neutronics assembly)
  string(JSON cuda_neutronics_assembly GET "${cuda_json}" systems Neutronics assembly)
  string(JSON cpu_flow_assembly GET "${cpu_json}" systems Flow assembly)
  string(JSON cuda_flow_assembly GET "${cuda_json}" systems Flow assembly)
  string(JSON cpu_thermal_assembly GET "${cpu_json}" systems Thermal assembly)
  string(JSON cuda_thermal_assembly GET "${cuda_json}" systems Thermal assembly)
  if(NOT cpu_neutronics_assembly STREQUAL "full" OR
     NOT cuda_neutronics_assembly STREQUAL "partial" OR
     NOT cpu_flow_assembly STREQUAL "partial" OR
     NOT cuda_flow_assembly STREQUAL "partial" OR
     NOT cpu_thermal_assembly STREQUAL "full" OR
     NOT cuda_thermal_assembly STREQUAL "partial")
    message(FATAL_ERROR
      "Unexpected MIPR CPU/CUDA assembly modes: Neutronics=${cpu_neutronics_assembly}/${cuda_neutronics_assembly}, Flow=${cpu_flow_assembly}/${cuda_flow_assembly}, Thermal=${cpu_thermal_assembly}/${cuda_thermal_assembly}")
  endif()

  string(JSON cpu_steps GET "${cpu_json}" time accepted_steps)
  string(JSON cuda_steps GET "${cuda_json}" time accepted_steps)
  if(NOT cpu_steps EQUAL cuda_steps OR NOT cpu_steps EQUAL MAX_STEPS)
    message(FATAL_ERROR
      "Expected ${MAX_STEPS} accepted MIPR steps, got CPU/CUDA ${cpu_steps}/${cuda_steps}")
  endif()

  string(JSON cuda_material_projections GET
    "${cuda_json}" systems Neutronics material.material_temperature_projections)
  string(JSON cuda_neutronics_solves GET
    "${cuda_json}" systems Neutronics solve_calls)
  math(EXPR cuda_material_projection_limit "${cuda_neutronics_solves} * 2")
  if(cuda_material_projections GREATER cuda_material_projection_limit)
    message(FATAL_ERROR
      "Two-group PA projected temperature ${cuda_material_projections} times for ${cuda_neutronics_solves} solves; expected at most two integration spaces per solve")
  endif()
else()
  message(FATAL_ERROR "Unknown MODE=${MODE}")
endif()
message(STATUS "${MODE} CPU/CUDA metrics agree within configured relative tolerances")
