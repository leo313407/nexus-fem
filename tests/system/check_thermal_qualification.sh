#!/usr/bin/env bash
set -euo pipefail

nexus=$1
diffusion_case=$2
high_peclet_case=$3
loose_case=$4
boundary_case=$5
unstabilized_case=$6
mpiexec=$7
output=$8

mkdir -p "$output"
results="$output/results.csv"
orders="$output/observed-orders.csv"
printf '%s\n' \
  'series,curve,refinement,temperature_l2_error,element_peclet_max,temperature_min,temperature_max,balance_residual_normalized,accumulation,diffusion,advection,source,boundary_flux,dirichlet_reaction,stabilization' \
  > "$results"
printf '%s\n' 'series,curve,quantity,coarse_to_medium,medium_to_fine' > "$orders"

declare -A error peclet lower upper balance
terms=(accumulation diffusion advection source boundary_flux dirichlet_reaction stabilization)
declare -A term

metric()
{
  local file=$1 name=$2 value
  value=$(sed -n "s/.*\"$name\": \([-0-9.eE+]*\).*/\1/p" "$file" | head -n 1)
  if [[ -z "$value" ]]; then
    echo "Missing metric '$name' in $file" >&2
    return 1
  fi
  printf '%s' "$value"
}

run_case()
{
  local series=$1 curve=$2 device=$3 assembly=$4 case_file=$5 refinement=$6
  local directory="$output/$series/$curve/r$refinement"
  local assembly_flag=--pa
  [[ "$assembly" == full ]] && assembly_flag=--no-pa
  mkdir -p "$directory"
  if ! "$mpiexec" -n 1 "$nexus" "$case_file" --device "$device" "$assembly_flag" \
      --no-vis --refine "thermal_mesh=$refinement" --output "$directory" \
      --metrics metrics.json > "$directory/stdout.log" 2> "$directory/stderr.log"; then
    echo "Thermal qualification run failed: $series/$curve/r$refinement" >&2
    tail -80 "$directory/stdout.log" >&2 || true
    tail -80 "$directory/stderr.log" >&2 || true
    return 1
  fi
  local key="$series:$curve:$refinement" metrics="$directory/metrics.json"
  error[$key]=$(metric "$metrics" temperature_l2_error)
  peclet[$key]=$(metric "$metrics" transport.max)
  lower[$key]=$(metric "$metrics" temperature.min)
  upper[$key]=$(metric "$metrics" temperature.max)
  balance[$key]=$(metric "$metrics" balance.residual_normalized)
  local values=()
  for name in "${terms[@]}"; do
    term[$key:$name]=$(metric "$metrics" "balance.$name")
    values+=("${term[$key:$name]}")
  done
  printf '%s\n' "$series,$curve,$refinement,${error[$key]},${peclet[$key]},${lower[$key]},${upper[$key]},${balance[$key]},$(IFS=,; echo "${values[*]}")" \
    >> "$results"
}

observed_order()
{
  awk -v coarse="$1" -v fine="$2" 'BEGIN {
    if (!(coarse > 0) || !(fine > 0)) exit 2
    printf "%.8f", log(coarse / fine) / log(2.0)
  }'
}

require_less()
{
  local label=$1 value=$2 limit=$3
  awk -v value="$value" -v limit="$limit" 'BEGIN { exit !(value < limit) }' || {
    echo "$label: $value >= $limit" >&2
    return 1
  }
}

require_greater()
{
  local label=$1 value=$2 limit=$3
  awk -v value="$value" -v limit="$limit" 'BEGIN { exit !(value > limit) }' || {
    echo "$label: $value <= $limit" >&2
    return 1
  }
}

require_abs_greater()
{
  local label=$1 value=$2 limit=$3
  awk -v value="$value" -v limit="$limit" 'BEGIN {
    if (value < 0) value = -value
    exit !(value > limit)
  }' || {
    echo "$label: |$value| <= $limit" >&2
    return 1
  }
}

require_close()
{
  local label=$1 left=$2 right=$3 relative=$4 absolute=$5
  awk -v left="$left" -v right="$right" -v relative="$relative" -v absolute="$absolute" 'BEGIN {
    scale = left < 0 ? -left : left
    other = right < 0 ? -right : right
    if (other > scale) scale = other
    delta = left - right
    if (delta < 0) delta = -delta
    exit !(delta <= absolute + relative * scale)
  }' || {
    echo "$label mismatch: $left vs $right (rtol=$relative atol=$absolute)" >&2
    return 1
  }
}

curves=(
  'cpu_full|cpu|full'
  'cpu_pa|cpu|pa'
  'cuda_pa|cuda|pa'
)
for specification in "${curves[@]}"; do
  IFS='|' read -r curve device assembly <<< "$specification"
  for refinement in 0 1 2; do
    run_case diffusion "$curve" "$device" "$assembly" "$diffusion_case" "$refinement"
    run_case high_peclet "$curve" "$device" "$assembly" "$high_peclet_case" "$refinement"
  done
done

for series in diffusion high_peclet; do
  for specification in "${curves[@]}"; do
    IFS='|' read -r curve _ _ <<< "$specification"
    first=$(observed_order "${error[$series:$curve:0]}" "${error[$series:$curve:1]}")
    second=$(observed_order "${error[$series:$curve:1]}" "${error[$series:$curve:2]}")
    printf '%s\n' "$series,$curve,temperature_l2_error,$first,$second" >> "$orders"
    minimum=1.5
    [[ "$series" == high_peclet ]] && minimum=2.0
    require_greater "$series/$curve fine-grid observed order" "$second" "$minimum"
    for refinement in 0 1 2; do
      require_less "$series/$curve/r$refinement balance" \
        "${balance[$series:$curve:$refinement]}" 1e-10
    done
  done
done

for curve in cpu_full cpu_pa cuda_pa; do
  require_greater "$curve coarse high-Peclet diagnostic" \
    "${peclet[high_peclet:$curve:0]}" 50
  require_greater "$curve fine high-Peclet diagnostic" \
    "${peclet[high_peclet:$curve:2]}" 10
  for refinement in 0 1 2; do
    require_greater "$curve/r$refinement lower bound" \
      "${lower[high_peclet:$curve:$refinement]}" -1e-10
    require_less "$curve/r$refinement upper bound" \
      "${upper[high_peclet:$curve:$refinement]}" 1.001
  done
done

for series in diffusion high_peclet; do
  for refinement in 0 1 2; do
    for curve in cpu_pa cuda_pa; do
      require_close "$series CPU full/$curve error r$refinement" \
        "${error[$series:cpu_full:$refinement]}" "${error[$series:$curve:$refinement]}" \
        1e-8 1e-12
      for name in "${terms[@]}"; do
        require_close "$series CPU full/$curve $name r$refinement" \
          "${term[$series:cpu_full:$refinement:$name]}" \
          "${term[$series:$curve:$refinement:$name]}" 1e-8 1e-11
      done
    done
  done
done

loose_directory="$output/high_peclet_loose/cpu_pa"
mkdir -p "$loose_directory"
"$mpiexec" -n 1 "$nexus" "$loose_case" --device cpu --pa --no-vis \
  --output "$loose_directory" --metrics metrics.json \
  > "$loose_directory/stdout.log" 2> "$loose_directory/stderr.log"
loose_balance=$(metric "$loose_directory/metrics.json" balance.residual_normalized)
require_greater "loose-tolerance balance residual" "$loose_balance" 1e-9
require_less "tight-tolerance balance residual" "${balance[high_peclet:cpu_pa:0]}" 1e-10

for specification in "${curves[@]}"; do
  IFS='|' read -r curve device assembly <<< "$specification"
  directory="$output/boundary_balance/$curve"
  assembly_flag=--pa
  [[ "$assembly" == full ]] && assembly_flag=--no-pa
  mkdir -p "$directory"
  "$mpiexec" -n 1 "$nexus" "$boundary_case" --device "$device" "$assembly_flag" \
    --no-vis --output "$directory" --metrics metrics.json \
    > "$directory/stdout.log" 2> "$directory/stderr.log"
  metrics="$directory/metrics.json"
  require_greater "$curve source term" "$(metric "$metrics" balance.source)" 0.2
  require_greater "$curve boundary-flux term" \
    "$(metric "$metrics" balance.boundary_flux)" 0.4
  require_abs_greater "$curve Dirichlet reaction" \
    "$(metric "$metrics" balance.dirichlet_reaction)" 1e-3
  require_less "$curve boundary balance residual" \
    "$(metric "$metrics" balance.residual_normalized)" 1e-10
done

reject_directory="$output/unstabilized_rejection"
mkdir -p "$reject_directory"
set +e
"$mpiexec" -n 1 "$nexus" "$unstabilized_case" --device cpu --no-pa --no-vis \
  --output "$reject_directory" --metrics metrics.json \
  > "$reject_directory/stdout.log" 2> "$reject_directory/stderr.log"
reject_result=$?
set -e
if [[ $reject_result -eq 0 ]]; then
  echo "Unstabilized high-Peclet policy unexpectedly accepted the case" >&2
  exit 1
fi
if ! grep -qi 'element Peclet exceeds the configured unstabilized limit' \
    "$reject_directory/stderr.log"; then
  echo "Unstabilized rejection did not report the Peclet policy" >&2
  tail -80 "$reject_directory/stderr.log" >&2 || true
  exit 1
fi

echo "qualification thermal qualification accepted"
sed -n '1,120p' "$orders"
