foreach(required NEXUS CASE MFEM_MESH)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

execute_process(COMMAND "${NEXUS}" --help
  RESULT_VARIABLE help_result OUTPUT_VARIABLE help ERROR_VARIABLE help_error)
if(NOT help_result EQUAL 0)
  message(FATAL_ERROR "--help failed: ${help_error}")
endif()
foreach(flag "--pa" "--no-pa" "--vis" "--no-vis" "--mesh" "--order"
             "--refine" "--dt" "--final-time" "--max-steps" "--execution"
             "--device-policy")
  string(FIND "${help}" "${flag}" found)
  if(found EQUAL -1)
    message(FATAL_ERROR "--help does not document ${flag}: ${help}")
  endif()
endforeach()

execute_process(
  COMMAND "${NEXUS}" "${CASE}" --device cpu --pa --no-vis
          --order temperature=1 --refine thermal_mesh=0
          --execution heat.bdf_order=1
          --dt 0.002 --final-time 0.004 --max-steps 2 --inspect
  RESULT_VARIABLE override_result OUTPUT_VARIABLE override_stdout
  ERROR_VARIABLE override_stderr)
if(NOT override_result EQUAL 0 OR
   NOT override_stdout MATCHES "field temperature: family=H1, order=1")
  message(FATAL_ERROR "CLI scalar override failed:\n${override_stdout}\n${override_stderr}")
endif()

execute_process(
  COMMAND "${NEXUS}" "${CASE}" --device cpu
          --execution missing.value=1 --inspect
  RESULT_VARIABLE setting_result OUTPUT_VARIABLE setting_stdout
  ERROR_VARIABLE setting_stderr)
if(setting_result EQUAL 0 OR
   NOT setting_stderr MATCHES "references unknown resource")
  message(FATAL_ERROR
    "CLI accepted an unknown system-setting selector:\n${setting_stdout}\n${setting_stderr}")
endif()

execute_process(
  COMMAND "${NEXUS}" "${CASE}" --device cpu
          --mesh "thermal_mesh=${MFEM_MESH}" --refine thermal_mesh=0 --inspect
  RESULT_VARIABLE mesh_result OUTPUT_VARIABLE mesh_stdout ERROR_VARIABLE mesh_stderr)
if(NOT mesh_result EQUAL 0)
  message(FATAL_ERROR "CLI mesh override failed:\n${mesh_stdout}\n${mesh_stderr}")
endif()

execute_process(
  COMMAND "${NEXUS}" "${CASE}" --device cpu
          --dt 0.001 --final-time 5.0 --max-steps 100 --inspect
  RESULT_VARIABLE unreachable_result OUTPUT_VARIABLE unreachable_stdout
  ERROR_VARIABLE unreachable_stderr)
if(unreachable_result EQUAL 0 OR
   NOT unreachable_stderr MATCHES "cannot reach final time")
  message(FATAL_ERROR
    "CLI accepted unreachable time controls:\n${unreachable_stdout}\n${unreachable_stderr}")
endif()
message(STATUS "Platform command-line overrides accepted")
