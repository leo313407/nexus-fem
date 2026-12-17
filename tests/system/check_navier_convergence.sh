#!/usr/bin/env bash
set -euo pipefail

nexus=$1
reference=$2
spatial_case=$3
temporal_case=$4
mpiexec=$5
reference_workdir=$6
output=$7

mkdir -p "$output"
results="$output/results.csv"
orders="$output/observed-orders.csv"
printf '%s\n' \
  'series,curve,resolution,step_size,velocity_l2_error,pressure_l2_error,divergence_l2,net_boundary_mass_flux,kinetic_energy,kinetic_energy_error' \
  > "$results"
printf '%s\n' 'series,curve,quantity,coarse_to_medium,medium_to_fine' > "$orders"

declare -A velocity_error pressure_error divergence_norm boundary_flux kinetic_error

metric()
{
  local file=$1
  local name=$2
  local value
  value=$(sed -n "s/.*\"$name\": \([-0-9.eE+]*\).*/\1/p" "$file" | head -n 1)
  if [[ -z "$value" ]]; then
    echo "Missing metric '$name' in $file" >&2
    return 1
  fi
  printf '%s' "$value"
}

kinetic_energy_error()
{
  awk -v value="$1" -v time="$2" 'BEGIN {
    pi = atan2(0, -1)
    exact = 3.0 * pi * pi * sin(time) * sin(time) / 16.0
    error = value - exact
    if (error < 0) error = -error
    printf "%.17g", error
  }'
}

run_nexus()
{
  local series=$1 curve=$2 label=$3 device=$4 assembly=$5 case_file=$6
  local refinement=$7 dt=$8 final_time=$9 max_steps=${10}
  local directory="$output/$series/$curve/$label"
  local assembly_flag=--pa
  [[ "$assembly" == full ]] && assembly_flag=--no-pa
  mkdir -p "$directory"
  if ! "$mpiexec" -n 1 "$nexus" "$case_file" --device "$device" "$assembly_flag" \
      --no-vis --refine "flow_mesh=$refinement" --dt "$dt" --final-time "$final_time" \
      --max-steps "$max_steps" --output "$directory" --metrics "$directory/metrics.json" \
      > "$directory/stdout.log" 2> "$directory/stderr.log"; then
    echo "NEXUS convergence run failed: $series/$curve/$label" >&2
    tail -80 "$directory/stdout.log" >&2 || true
    tail -80 "$directory/stderr.log" >&2 || true
    return 1
  fi

  local key="$series:$curve:$label"
  local metrics="$directory/metrics.json"
  velocity_error[$key]=$(metric "$metrics" velocity_l2_error)
  pressure_error[$key]=$(metric "$metrics" pressure_l2_error)
  divergence_norm[$key]=$(metric "$metrics" divergence_l2)
  boundary_flux[$key]=$(metric "$metrics" net_boundary_mass_flux)
  local kinetic
  kinetic=$(metric "$metrics" kinetic_energy)
  kinetic_error[$key]=$(kinetic_energy_error "$kinetic" "$final_time")
  printf '%s\n' "$series,$curve,$label,$dt,${velocity_error[$key]},${pressure_error[$key]},${divergence_norm[$key]},${boundary_flux[$key]},$kinetic,${kinetic_error[$key]}" \
    >> "$results"
}

run_reference()
{
  local series=$1 curve=$2 label=$3 device=$4 assembly=$5 refinement=$6
  local dt=$7 final_time=$8 bdf_order=$9
  local directory="$output/$series/$curve/$label"
  local assembly_flag=-pa
  [[ "$assembly" == full ]] && assembly_flag=-no-pa
  mkdir -p "$directory"
  if ! (cd "$reference_workdir" && "$mpiexec" -n 1 "$reference" -d "$device" \
      -us -rs "$refinement" -o 3 -dt "$dt" -tf "$final_time" -bo "$bdf_order" \
      "$assembly_flag" -no-vis) > "$directory/stdout.log" 2> "$directory/stderr.log"; then
    echo "MFEM reference convergence run failed: $series/$curve/$label" >&2
    tail -80 "$directory/stdout.log" >&2 || true
    tail -80 "$directory/stderr.log" >&2 || true
    return 1
  fi

  local values key reference_velocity reference_pressure
  values=$(sed -n 's/.*NAVIER_MMS_FINAL time=[^ ]* velocity_l2_error=\([^ ]*\) pressure_l2_error=\([^ ]*\).*/\1 \2/p' \
    "$directory/stdout.log" | tail -n 1)
  if [[ -z "$values" ]]; then
    echo "Missing NAVIER_MMS_FINAL in $directory/stdout.log" >&2
    return 1
  fi
  key="$series:$curve:$label"
  read -r reference_velocity reference_pressure <<< "$values"
  velocity_error[$key]=$reference_velocity
  pressure_error[$key]=$reference_pressure
  printf '%s\n' "$series,$curve,$label,$dt,${velocity_error[$key]},${pressure_error[$key]},nan,nan,nan,nan" \
    >> "$results"
}

observed_order()
{
  awk -v coarse="$1" -v fine="$2" 'BEGIN {
    if (!(coarse > 0) || !(fine > 0)) exit 2
    printf "%.8f", log(coarse / fine) / log(2.0)
  }'
}

record_orders()
{
  local series=$1 curve=$2 quantity=$3 coarse=$4 medium=$5 fine=$6 minimum=$7
  local first second
  first=$(observed_order "$coarse" "$medium")
  second=$(observed_order "$medium" "$fine")
  printf '%s\n' "$series,$curve,$quantity,$first,$second" >> "$orders"
  awk -v observed="$second" -v minimum="$minimum" 'BEGIN { exit !(observed > minimum) }' || {
    echo "$series/$curve $quantity fine-grid observed order $second <= $minimum" >&2
    return 1
  }
}

require_abs_less()
{
  local label=$1 value=$2 limit=$3
  awk -v value="$value" -v limit="$limit" 'BEGIN {
    if (value < 0) value = -value
    exit !(value < limit)
  }' || {
    echo "$label: |$value| >= $limit" >&2
    return 1
  }
}

require_close()
{
  local label=$1 left=$2 right=$3 relative=$4 absolute=$5
  awk -v left="$left" -v right="$right" -v relative="$relative" -v absolute="$absolute" 'BEGIN {
    scale = left < 0 ? -left : left
    r = right < 0 ? -right : right
    if (r > scale) scale = r
    delta = left - right
    if (delta < 0) delta = -delta
    exit !(delta <= absolute + relative * scale)
  }' || {
    echo "$label mismatch: $left vs $right (rtol=$relative atol=$absolute)" >&2
    return 1
  }
}

curves=(
  'nexus_cpu_full|nexus|cpu|full'
  'nexus_cpu_pa|nexus|cpu|pa'
  'nexus_cuda_pa|nexus|cuda|pa'
  'mfem_cpu_full|mfem|cpu|full'
  'mfem_cpu_pa|mfem|cpu|pa'
  'mfem_cuda_pa|mfem|cuda|pa'
)
spatial_labels=(rs1 rs2 rs3)
spatial_levels=(1 2 3)

for specification in "${curves[@]}"; do
  IFS='|' read -r curve implementation device assembly <<< "$specification"
  for index in 0 1 2; do
    label=${spatial_labels[$index]}
    refinement=${spatial_levels[$index]}
    if [[ "$implementation" == nexus ]]; then
      run_nexus spatial "$curve" "$label" "$device" "$assembly" "$spatial_case" \
        "$refinement" 0.001 0.1 100
    else
      run_reference spatial "$curve" "$label" "$device" "$assembly" \
        "$refinement" 0.001 0.1 3
    fi
  done
done

temporal_labels=(dt4e-3 dt2e-3 dt1e-3)
temporal_steps=(0.004 0.002 0.001)
temporal_max_steps=(25 50 100)
for specification in "${curves[@]}"; do
  IFS='|' read -r curve implementation device assembly <<< "$specification"
  for index in 0 1 2; do
    label=${temporal_labels[$index]}
    dt=${temporal_steps[$index]}
    max_steps=${temporal_max_steps[$index]}
    if [[ "$implementation" == nexus ]]; then
      run_nexus temporal "$curve" "$label" "$device" "$assembly" "$temporal_case" \
        3 "$dt" 0.1 "$max_steps"
    else
      run_reference temporal "$curve" "$label" "$device" "$assembly" 3 "$dt" 0.1 1
    fi
  done
done

for specification in "${curves[@]}"; do
  IFS='|' read -r curve implementation _ _ <<< "$specification"
  record_orders spatial "$curve" velocity_l2_error \
    "${velocity_error[spatial:$curve:rs1]}" "${velocity_error[spatial:$curve:rs2]}" \
    "${velocity_error[spatial:$curve:rs3]}" 3.5
  record_orders spatial "$curve" pressure_l2_error \
    "${pressure_error[spatial:$curve:rs1]}" "${pressure_error[spatial:$curve:rs2]}" \
    "${pressure_error[spatial:$curve:rs3]}" 3.5
  record_orders temporal "$curve" velocity_l2_error \
    "${velocity_error[temporal:$curve:dt4e-3]}" "${velocity_error[temporal:$curve:dt2e-3]}" \
    "${velocity_error[temporal:$curve:dt1e-3]}" 0.8
  record_orders temporal "$curve" pressure_l2_error \
    "${pressure_error[temporal:$curve:dt4e-3]}" "${pressure_error[temporal:$curve:dt2e-3]}" \
    "${pressure_error[temporal:$curve:dt1e-3]}" 0.8
  if [[ "$implementation" == nexus ]]; then
    record_orders spatial "$curve" divergence_l2 \
      "${divergence_norm[spatial:$curve:rs1]}" "${divergence_norm[spatial:$curve:rs2]}" \
      "${divergence_norm[spatial:$curve:rs3]}" 2.5
    record_orders spatial "$curve" kinetic_energy_error \
      "${kinetic_error[spatial:$curve:rs1]}" "${kinetic_error[spatial:$curve:rs2]}" \
      "${kinetic_error[spatial:$curve:rs3]}" 3.0
    record_orders temporal "$curve" kinetic_energy_error \
      "${kinetic_error[temporal:$curve:dt4e-3]}" "${kinetic_error[temporal:$curve:dt2e-3]}" \
      "${kinetic_error[temporal:$curve:dt1e-3]}" 0.8
    for label in "${spatial_labels[@]}" "${temporal_labels[@]}"; do
      series=spatial
      [[ "$label" == dt* ]] && series=temporal
      require_abs_less "$series/$curve/$label net boundary mass flux" \
        "${boundary_flux[$series:$curve:$label]}" 1e-10
    done
  fi
done

for series_and_labels in 'spatial|rs1 rs2 rs3' 'temporal|dt4e-3 dt2e-3 dt1e-3'; do
  IFS='|' read -r series labels <<< "$series_and_labels"
  for label in $labels; do
    require_close "$series CPU full velocity $label" \
      "${velocity_error[$series:nexus_cpu_full:$label]}" \
      "${velocity_error[$series:mfem_cpu_full:$label]}" 1e-7 1e-12
    require_close "$series CPU PA velocity $label" \
      "${velocity_error[$series:nexus_cpu_pa:$label]}" \
      "${velocity_error[$series:mfem_cpu_pa:$label]}" 1e-7 1e-12
    require_close "$series CUDA PA velocity $label" \
      "${velocity_error[$series:nexus_cuda_pa:$label]}" \
      "${velocity_error[$series:mfem_cuda_pa:$label]}" 1e-7 1e-12
    require_close "$series CPU full pressure $label" \
      "${pressure_error[$series:nexus_cpu_full:$label]}" \
      "${pressure_error[$series:mfem_cpu_full:$label]}" 5e-4 1e-11
    require_close "$series CPU PA pressure $label" \
      "${pressure_error[$series:nexus_cpu_pa:$label]}" \
      "${pressure_error[$series:mfem_cpu_pa:$label]}" 5e-4 1e-11
    require_close "$series CUDA PA pressure $label" \
      "${pressure_error[$series:nexus_cuda_pa:$label]}" \
      "${pressure_error[$series:mfem_cuda_pa:$label]}" 5e-4 1e-11
  done
done

echo "qualification Navier spatial/temporal convergence accepted"
sed -n '1,120p' "$orders"
