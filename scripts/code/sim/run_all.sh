#!/usr/bin/env bash
# Run every A1 setting in settings_A1.tsv (or a block of it) one after another.
# Usage (from scripts/, in a persistent session such as tmux):
#   bash code/sim/run_all.sh <workers> [block] [reps] [outdir]
# Completed settings are skipped, so the script can be restarted after an interruption.
set -euo pipefail
cd "$(dirname "$0")/../.."
WORKERS=${1:?workers}
BLOCK=${2:-all}
REPS=${3:-1000}
OUTDIR=${4:-results/A1_simulations/runs}
tail -n +2 code/sim/settings_A1.tsv | while IFS=$'\t' read -r block scen mode m n t1 t2 reads missing; do
  [[ "$BLOCK" != all && "$BLOCK" != "$block" ]] && continue
  args=(--mode "$mode" --m "$m" --n "$n" "--theta1=$t1" "--theta2=$t2"
        --reps "$REPS" --workers "$WORKERS" --outdir "$OUTDIR")
  [[ "$reads" != 0 ]] && args+=(--reads "$reads" --missing "$missing")
  echo "[$(date '+%F %T')] block $block scenario $scen: ${args[*]}"
  python code/sim/run_sim.py "${args[@]}"
done
echo "[$(date '+%F %T')] all settings finished"
