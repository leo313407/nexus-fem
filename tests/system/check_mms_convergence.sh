#!/usr/bin/env bash
set -euo pipefail

exe=$1
case_dir=$2
output=$3
device=${4:-cpu}
mkdir -p "$output"

"$exe" "$case_dir/mms-p1-coarse.yaml" --device "$device" --output "$output/coarse"
"$exe" "$case_dir/mms-p1-fine.yaml" --device "$device" --output "$output/fine"

read_error() {
  sed -n 's/.*"exact_l2_error": \([0-9.eE+-]*\).*/\1/p' "$1" | head -n 1
}

coarse=$(read_error "$output/coarse/metrics.json")
fine=$(read_error "$output/fine/metrics.json")
awk -v coarse="$coarse" -v fine="$fine" 'BEGIN {
  order = log(coarse / fine) / log(2.0)
  printf "MMS P1 L2 convergence: coarse=%.12g fine=%.12g order=%.6f\n", coarse, fine, order
  exit !(order > 1.8)
}'
