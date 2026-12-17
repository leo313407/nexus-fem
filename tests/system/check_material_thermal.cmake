foreach(required NEXUS K_CASE ANALYTIC_CASE HOST_CASE HOST_MULTI_CASE SEED_CASE RESTART_CASE OUTPUT MESH DEVICE)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

set(assembly_args)
if("${DEVICE}" STREQUAL "cuda")
  list(APPEND assembly_args --pa)
endif()

string(RANDOM LENGTH 20 ALPHABET 0123456789abcdef invocation_id)
set(OUTPUT "${OUTPUT}/${invocation_id}")
message(STATUS "Material evidence directory: ${OUTPUT}")
file(MAKE_DIRECTORY "${OUTPUT}")

# Keep every invocation isolated. CPU and CUDA checks can be launched by
# separate CTest instances or an external monitor at the same time. Sharing a
# process-global checkpoint directory makes restart read another run's
# manifest and produces misleading JSON/restart mismatches.
set(checkpoint_root "${OUTPUT}/checkpoint")
file(MAKE_DIRECTORY "${checkpoint_root}")

function(make_local_checkpoint_case source destination)
  file(READ "${source}" case_text)
  string(REPLACE "/tmp/nexus-material-platform-ctest/checkpoint"
                 "${checkpoint_root}" case_text "${case_text}")
  file(WRITE "${destination}" "${case_text}")
endfunction()

set(local_seed_case "${OUTPUT}/material-two-layer-seed.yaml")
set(local_restart_case "${OUTPUT}/material-two-layer-restart.yaml")
make_local_checkpoint_case("${SEED_CASE}" "${local_seed_case}")
make_local_checkpoint_case("${RESTART_CASE}" "${local_restart_case}")

function(run_case case name)
  set(directory "${OUTPUT}/${name}")
  file(MAKE_DIRECTORY "${directory}")
  set(command "${NEXUS}" "${case}" --device "${DEVICE}" ${assembly_args} --mesh "core=${MESH}"
              --output "${directory}" --metrics "${directory}/metrics.json")
  execute_process(COMMAND ${command} RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  file(WRITE "${directory}/command.txt" "${command}
")
  file(WRITE "${directory}/stdout.log" "${stdout}")
  file(WRITE "${directory}/stderr.log" "${stderr}")
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "${name} failed (${result})\n${stdout}\n${stderr}")
  endif()
endfunction()

run_case("${K_CASE}" kT)
file(READ "${OUTPUT}/kT/metrics.json" kt)
string(JSON actual_assembly GET "${kt}" systems heat assembly)
if("${DEVICE}" STREQUAL "cuda" AND NOT "${actual_assembly}" STREQUAL "partial")
  message(FATAL_ERROR "CUDA thermal did not execute PA: ${actual_assembly}")
endif()
string(JSON execution GET "${kt}" systems heat material.material_conductivity_execution)
string(JSON staging GET "${kt}" systems heat material.material_conductivity.host_staging_count)
string(JSON residual GET "${kt}" systems heat balance.residual_normalized)
if(NOT execution EQUAL 0 OR NOT staging EQUAL 0)
  message(FATAL_ERROR "DeviceNative material path was not selected: execution=${execution}, staging=${staging}")
endif()
if(NOT residual LESS_EQUAL 1.0e-8)
  message(FATAL_ERROR "Transient thermal energy balance exceeded tolerance: ${residual}")
endif()

# Two-layer analytic reference: L1=.4, L2=.6, k1=3, k2=.6, Tleft=400, Tright=300.
# q=(Tleft-Tright)/(L1/k1+L2/k2)=88.2352941176471 W/m2,
# and Tinterface=Tleft-q*L1/k1=388.2352941176471 K.  Use a very large
# implicit step so the transient mass term is below the comparison tolerance,
# then check the actual interface nodal values written by the solver.
set(analytic_dir "${OUTPUT}/analytic")
file(MAKE_DIRECTORY "${analytic_dir}")
execute_process(COMMAND "${NEXUS}" "${ANALYTIC_CASE}" --device "${DEVICE}" ${assembly_args} --mesh "core=${MESH}"
                --dt 1.0e20 --final-time 1.0e20 --max-steps 1
                --output "${analytic_dir}" --metrics "${analytic_dir}/metrics.json"
                RESULT_VARIABLE analytic_result OUTPUT_VARIABLE analytic_stdout ERROR_VARIABLE analytic_stderr)
if(NOT analytic_result EQUAL 0)
  message(FATAL_ERROR "analytic two-layer run failed (${analytic_result})\n${analytic_stdout}\n${analytic_stderr}")
endif()
set(analytic_field "${analytic_dir}/temperature.rank000000.gf")
if(NOT EXISTS "${analytic_field}")
  message(FATAL_ERROR "analytic two-layer field output was not written: ${analytic_field}")
endif()
execute_process(COMMAND python3 "${CMAKE_CURRENT_LIST_DIR}/verify_material_analytic.py" "${analytic_field}"
  RESULT_VARIABLE analytic_check OUTPUT_VARIABLE analytic_report ERROR_VARIABLE analytic_error)
if(NOT analytic_check EQUAL 0)
  message(FATAL_ERROR "Analytic temperature/flux/interface check failed: ${analytic_report} ${analytic_error}")
endif()
file(WRITE "${OUTPUT}/analytic-report.json" "${analytic_report}")
string(JSON accumulation_value ERROR_VARIABLE accumulation_error GET "${kt}" systems heat balance.accumulation)
string(JSON source_value ERROR_VARIABLE source_error GET "${kt}" systems heat balance.source)
string(JSON boundary_value ERROR_VARIABLE boundary_error GET "${kt}" systems heat balance.boundary_flux)
if(NOT "${accumulation_error}" STREQUAL "NOTFOUND" OR
   NOT "${source_error}" STREQUAL "NOTFOUND" OR
   NOT "${boundary_error}" STREQUAL "NOTFOUND")
  message(FATAL_ERROR "Thermal balance diagnostics are incomplete")
endif()

run_case("${HOST_CASE}" host-staged)
file(READ "${OUTPUT}/host-staged/metrics.json" host)
string(JSON execution GET "${host}" systems heat material.material_conductivity_execution)
string(JSON staging GET "${host}" systems heat material.material_conductivity.host_staging_count)
string(JSON host_steps GET "${host}" time accepted_steps)
if(NOT execution EQUAL 1 OR NOT staging GREATER_EQUAL 1 OR NOT host_steps EQUAL 1)
  message(FATAL_ERROR "HostStaged material path was not executed: execution=${execution}, staging=${staging}")
endif()

run_case("${HOST_MULTI_CASE}" host-staged-2step)
file(READ "${OUTPUT}/host-staged-2step/metrics.json" host_multi)
string(JSON host_multi_steps GET "${host_multi}" time accepted_steps)
string(JSON host_multi_staging GET "${host_multi}" systems heat material.material_conductivity.host_staging_count)
string(JSON host_multi_execution GET "${host_multi}" systems heat material.material_conductivity_execution)
string(JSON host_multi_uploads GET "${host_multi}" systems heat material.material_conductivity.device_parameter_uploads)
if(NOT host_multi_steps EQUAL 2 OR NOT host_multi_execution EQUAL 1 OR
   NOT host_multi_staging GREATER_EQUAL 2 OR NOT host_multi_uploads EQUAL 1)
  message(FATAL_ERROR "Two-step HostStaged lag contract failed: steps=${host_multi_steps}, execution=${host_multi_execution}, staging=${host_multi_staging}, parameter_uploads=${host_multi_uploads}")
endif()

run_case("${local_seed_case}" seed)
set(continuous_dir "${OUTPUT}/continuous")
file(MAKE_DIRECTORY "${continuous_dir}")
execute_process(COMMAND "${NEXUS}" "${K_CASE}" --device "${DEVICE}" ${assembly_args} --mesh "core=${MESH}"
                --final-time 0.2 --max-steps 2 --output "${continuous_dir}"
                --metrics "${continuous_dir}/metrics.json"
                RESULT_VARIABLE continuous_result OUTPUT_VARIABLE continuous_stdout ERROR_VARIABLE continuous_stderr)
if(NOT continuous_result EQUAL 0)
  message(FATAL_ERROR "continuous run failed (${continuous_result})\n${continuous_stdout}\n${continuous_stderr}")
endif()
run_case("${local_restart_case}" restart)
file(READ "${OUTPUT}/continuous/metrics.json" continuous)
file(READ "${OUTPUT}/restart/metrics.json" restart)
string(JSON continuous_steps GET "${continuous}" time accepted_steps)
string(JSON restart_steps GET "${restart}" time accepted_steps)
if(NOT continuous_steps EQUAL 2 OR NOT restart_steps EQUAL 2)
  message(FATAL_ERROR "Continuous/restart accepted step count mismatch: ${continuous_steps}/${restart_steps}")
endif()
string(JSON continuous_l2 GET "${continuous}" systems heat field_discrete_l2_norm)
string(JSON restart_l2 GET "${restart}" systems heat field_discrete_l2_norm)
string(JSON continuous_energy GET "${continuous}" systems heat energy)
string(JSON restart_energy GET "${restart}" systems heat energy)
execute_process(COMMAND python3 -c
  "import sys, math; a,b,c,d=map(float,sys.argv[1:]);\nassert all(map(math.isfinite,(a,b,c,d)));\nassert abs(a-b) <= 1e-12*max(1.0,abs(a),abs(b));\nassert abs(c-d) <= 1e-12*max(1.0,abs(c),abs(d))"
  "${continuous_l2}" "${restart_l2}" "${continuous_energy}" "${restart_energy}"
  RESULT_VARIABLE restart_numeric_result)
if(NOT restart_numeric_result EQUAL 0)
  message(FATAL_ERROR "Restart field/energy mismatch beyond relative 1e-12: field=${continuous_l2}/${restart_l2}, energy=${continuous_energy}/${restart_energy}")
endif()

set(continuous_field "${OUTPUT}/continuous/temperature.rank000000.gf")
set(restart_field "${OUTPUT}/restart/temperature.rank000000.gf")
execute_process(COMMAND python3 -c
  "import sys, math;\ndef vals(p):\n s=open(p).read().split('Ordering: 0',1)[-1].split(); return [float(x) for x in s]\na,b=vals(sys.argv[1]),vals(sys.argv[2]); assert len(a)==len(b) and a; d=[x-y for x,y in zip(a,b)]; n=max(abs(x) for x in d); r=(sum(x*x for x in d)**0.5)/max(1.0,(sum(x*x for x in a)**0.5)); assert math.isfinite(n) and math.isfinite(r) and n <= 1e-10 and r <= 1e-12"
  "${continuous_field}" "${restart_field}" RESULT_VARIABLE restart_field_result)
if(NOT restart_field_result EQUAL 0)
  message(FATAL_ERROR "Restart field values mismatch beyond absolute 1e-10 / relative 1e-12")
endif()

set(manifest "${checkpoint_root}/latest")
if(NOT EXISTS "${manifest}")
  message(FATAL_ERROR "Checkpoint latest pointer was not written")
endif()
file(READ "${manifest}" generation)
string(STRIP "${generation}" generation)
set(manifest_file "${checkpoint_root}/${generation}/manifest.txt")
if(NOT EXISTS "${manifest_file}")
  message(FATAL_ERROR "Checkpoint manifest was not written: ${manifest_file}")
endif()
file(READ "${manifest_file}" manifest_text)
foreach(required_manifest
    NEXUS_CHECKPOINT_V6
    property.thermal_conductivity@1
    bindings
    state_generation
    state_source.temperature
    state_unit.temperature
    state_time_level.temperature
    property.thermal_conductivity@1.execution
    property.thermal_conductivity@1.staging)
  if(NOT manifest_text MATCHES "${required_manifest}")
    message(FATAL_ERROR "Checkpoint manifest missing ${required_manifest}")
  endif()
endforeach()

function(expect_restart_rejected tag)
  set(case_path "${OUTPUT}/restart-invalid-${tag}.json")
  execute_process(COMMAND python3 "${CMAKE_CURRENT_LIST_DIR}/mutate_material_restart.py"
                  "${local_restart_case}" "${case_path}" "${tag}"
                  RESULT_VARIABLE changed)
  if(NOT changed EQUAL 0)
    message(FATAL_ERROR "Cannot construct restart negative: ${tag}")
  endif()
  execute_process(COMMAND "${NEXUS}" "${case_path}" --device "${DEVICE}"
                  --mesh "core=${MESH}" --output "${OUTPUT}/restart-invalid-${tag}"
                  --metrics "${OUTPUT}/restart-invalid-${tag}/metrics.json"
                  RESULT_VARIABLE invalid_result OUTPUT_VARIABLE invalid_stdout ERROR_VARIABLE invalid_stderr)
  if(invalid_result EQUAL 0)
    message(FATAL_ERROR "Invalid restart ${tag} was accepted\n${invalid_stdout}\n${invalid_stderr}")
  endif()
endfunction()
foreach(tag parameter provider_data staging time_level)
  expect_restart_rejected(${tag})
endforeach()
message(STATUS "DeviceNative, HostStaged, analytic two-layer reference, energy balance, and restart identity passed")
