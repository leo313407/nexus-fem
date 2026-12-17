#!/usr/bin/env bash
set -euo pipefail

exe=$1
case_dir=$2
output=$3
device=${4:-cpu}
mkdir -p "$output"

"$exe" "$case_dir/darcy-coarse.yaml" --device "$device" --output "$output/coarse"
"$exe" "$case_dir/darcy-fine.yaml" --device "$device" --output "$output/fine"

metric() {
  sed -n "s/.*\"$2\": \([0-9.eE+-]*\).*/\1/p" "$1" | head -n 1
}

uc=$(metric "$output/coarse/metrics.json" velocity_relative_l2_error)
uf=$(metric "$output/fine/metrics.json" velocity_relative_l2_error)
pc=$(metric "$output/coarse/metrics.json" pressure_relative_l2_error)
pf=$(metric "$output/fine/metrics.json" pressure_relative_l2_error)
awk -v uc="$uc" -v uf="$uf" -v pc="$pc" -v pf="$pf" 'BEGIN {
  uo = log(uc / uf) / log(2.0)
  po = log(pc / pf) / log(2.0)
  printf "Darcy convergence: velocity_order=%.6f pressure_order=%.6f\n", uo, po
  exit !(uo > 1.8 && po > 1.8)
}'
