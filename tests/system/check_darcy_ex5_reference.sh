#!/usr/bin/env bash
set -euo pipefail

nexus=$1
reference=$2
case_file=$3
mesh=$4
output=$5
mkdir -p "$output/nexus" "$output/reference"

"$nexus" "$case_file" --device cpu --output "$output/nexus" >"$output/nexus/stdout.log" 2>"$output/nexus/stderr.log"
(
  cd "$output/reference"
  "$reference" -m "$mesh" -o 1 -no-pa -d cpu -no-vis >stdout.log 2>stderr.log
)
rg -q 'MINRES converged' "$output/reference/stdout.log"

metric() {
  sed -n "s/.*\"$2\": \([0-9.eE+-]*\).*/\1/p" "$1" | head -n 1
}

nu=$(metric "$output/nexus/metrics.json" velocity_relative_l2_error)
np=$(metric "$output/nexus/metrics.json" pressure_relative_l2_error)
ru=$(sed -n 's/.*u_h - u_ex.*= \([0-9.eE+-]*\).*/\1/p' "$output/reference/stdout.log" | head -n 1)
rp=$(sed -n 's/.*p_h - p_ex.*= \([0-9.eE+-]*\).*/\1/p' "$output/reference/stdout.log" | head -n 1)
awk -v nu="$nu" -v np="$np" -v ru="$ru" -v rp="$rp" 'BEGIN {
  ud = (nu > ru ? nu - ru : ru - nu) / ru
  pd = (np > rp ? np - rp : rp - np) / rp
  printf "MFEM ex5 comparison: velocity=%g/%g rel_diff=%.6g pressure=%g/%g rel_diff=%.6g\n", nu, ru, ud, np, rp, pd
  exit !(ud < 2e-5 && pd < 2e-5)
}'
