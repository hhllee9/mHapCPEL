#!/usr/bin/env bash
# A3: every window size and read layout in sequence (Supplementary S.6).
# Usage (from scripts/, env cpel): bash code/A3/run_all.sh [workers]
set -euo pipefail
cd "$(dirname "$0")/../.."
W=${1:-64}
for N in 6 10; do
  for L in wgbs_se100 wgbs_se150 wgbs_pe150 rrbs_se100; do
    python code/A3/run_a3.py --N $N --layout $L --alphas=-1,-0.5,0,0.5,1 --betas 0,0.5,1 \
       --depths 5,10,20,40 --reps 200 --workers $W
  done
done
echo "all A3 runs finished"
