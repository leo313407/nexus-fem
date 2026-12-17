foreach(required NEXUS CASE OUTPUT DEVICE)
  if(NOT DEFINED ${required})
    message(FATAL_ERROR "Missing -D${required}=...")
  endif()
endforeach()

file(REMOVE_RECURSE "${OUTPUT}")
set(device_args --device "${DEVICE}")
if(DEVICE STREQUAL "cuda")
  list(APPEND device_args --pa)
endif()
foreach(mode cached rebuild)
  if(mode STREQUAL "cached")
    set(rebuild false)
  else()
    set(rebuild true)
  endif()
  execute_process(
    COMMAND "${NEXUS}" "${CASE}" ${device_args}
            --execution "two_group.rebuild_preconditioner_each_step=${rebuild}"
            --output "${OUTPUT}/${mode}" --metrics metrics.json
    RESULT_VARIABLE result OUTPUT_VARIABLE stdout ERROR_VARIABLE stderr)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR
      "Two-group ${DEVICE} cache ${mode} failed (${result})\n${stdout}\n${stderr}")
  endif()
  file(READ "${OUTPUT}/${mode}/metrics.json" ${mode}_json)
endforeach()

foreach(mode cached rebuild)
  string(JSON ${mode}_builds GET "${${mode}_json}"
         systems two_group operator_cache_builds)
  string(JSON ${mode}_hits GET "${${mode}_json}"
         systems two_group operator_cache_hits)
  string(JSON ${mode}_enabled GET "${${mode}_json}"
         systems two_group operator_cache_enabled)
endforeach()
if(NOT cached_builds EQUAL 3 OR NOT cached_hits EQUAL 1 OR
   NOT cached_enabled EQUAL 1)
  message(FATAL_ERROR
    "Cached BDF startup expected builds/hits/enabled=3/1/1, got ${cached_builds}/${cached_hits}/${cached_enabled}")
endif()
if(NOT rebuild_builds EQUAL 4 OR NOT rebuild_hits EQUAL 0 OR
   NOT rebuild_enabled EQUAL 0)
  message(FATAL_ERROR
    "Rebuild mode expected builds/hits/enabled=4/0/0, got ${rebuild_builds}/${rebuild_hits}/${rebuild_enabled}")
endif()

foreach(field fast_flux_mean thermal_flux_mean)
  string(JSON cached_value GET "${cached_json}" systems two_group ${field})
  string(JSON rebuild_value GET "${rebuild_json}" systems two_group ${field})
  execute_process(
    COMMAND awk -v left=${cached_value} -v right=${rebuild_value}
            "BEGIN { scale=(left<0?-left:left); r=(right<0?-right:right); if (r>scale) scale=r; d=left-right; if (d<0) d=-d; exit(d>1e-9*scale+1e-10) }"
    RESULT_VARIABLE mismatch)
  if(NOT mismatch EQUAL 0)
    message(FATAL_ERROR
      "Cached/rebuild ${field} mismatch: ${cached_value} vs ${rebuild_value}")
  endif()
endforeach()

message(STATUS
  "Two-group ${DEVICE} cache accepted: cached builds/hits=${cached_builds}/${cached_hits}, rebuild=${rebuild_builds}/${rebuild_hits}")
