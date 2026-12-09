#!/usr/bin/env bash
# Pareto sweep time ↔ energy on a case: one optimiser run per α.
#   usage: scripts/run_pareto.sh [case.json] [alphas...]
#   default: cases/02_pareto_time_energy.json  0 0.25 0.5 0.75 1
# Writes results/<case-stem>_a<α>/ and prints a table (tf, E_f, iterations).
# Afterwards:  .venv/bin/python viz/plot_balloon_3d.py --compare results/<stem>_a*
set -euo pipefail
cd "$(dirname "$0")/.."
CASE=${1:-cases/02_pareto_time_energy.json}
shift || true
ALPHAS=("$@"); [ ${#ALPHAS[@]} -eq 0 ] && ALPHAS=(0 0.25 0.5 0.75 1)
BIN=./build/optiballoon
[ -x "$BIN" ] || { echo "build first: cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j" >&2; exit 1; }
STEM=$(basename "$CASE" .json)
printf "%-8s %-22s %6s %12s %12s\n" alpha status iter tf_s E_f_kj
for a in "${ALPHAS[@]}"; do
  OUT="results/${STEM}_a${a}"
  "$BIN" --input_path "$CASE" --output_dir "$OUT" --alpha "$a" > "$OUT.log" 2>&1 || true
  python3 - "$OUT/trajectory.json" "$a" <<'PY'
import json, sys
s = json.load(open(sys.argv[1]))["summary"]
print(f"{sys.argv[2]:<8} {s['status']:<22} {s['iterations']:6d} {s['tf_s']:12.1f} {s['E_f_kj']:12.1f}")
PY
done
