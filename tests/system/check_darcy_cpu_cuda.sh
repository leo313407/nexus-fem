#!/usr/bin/env bash
set -euo pipefail

exe=$1
case_file=$2
output=$3
allowed_iteration_difference=${4:-0}
mkdir -p "$output"

"$exe" "$case_file" --device cpu --output "$output/cpu"
"$exe" "$case_file" --device cuda --output "$output/cuda"

metric() {
  sed -n "s/.*\"$2\": \([0-9.eE+-]*\).*/\1/p" "$1" | head -n 1
}

cpu="$output/cpu/metrics.json"
cuda="$output/cuda/metrics.json"
rg -q '"assembly": "full"' "$cpu"
rg -q '"assembly": "partial"' "$cuda"
rg -q '"block_count": 2' "$cpu"
rg -q '"block_count": 2' "$cuda"
uc=$(metric "$cpu" velocity_relative_l2_error)
ug=$(metric "$cuda" velocity_relative_l2_error)
pc=$(metric "$cpu" pressure_relative_l2_error)
pg=$(metric "$cuda" pressure_relative_l2_error)
ic=$(metric "$cpu" linear_iterations)
ig=$(metric "$cuda" linear_iterations)
awk -v uc="$uc" -v ug="$ug" -v pc="$pc" -v pg="$pg" -v ic="$ic" -v ig="$ig" \
    -v allowed="$allowed_iteration_difference" 'BEGIN {
  ur = (uc > ug ? uc - ug : ug - uc) / uc
  pr = (pc > pg ? pc - pg : pg - pc) / pc
  id = (ic > ig ? ic - ig : ig - ic)
  printf "Darcy CPU/CUDA: velocity_rel_diff=%.6g pressure_rel_diff=%.6g iterations=%d/%d\n", ur, pr, ic, ig
  exit !(uc < 1e-3 && pc < 1e-3 && ur < 1e-5 && pr < 1e-5 && id <= allowed)
}'
