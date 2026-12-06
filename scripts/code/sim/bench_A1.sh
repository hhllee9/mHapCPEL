#!/usr/bin/env bash
# Benchmark for code/sim/check_bench.py: 8 replicates of 4 settings on 4 workers.
# Replicates 0-7 of the full runs (code/sim/run_all.sh) must equal these exactly.
# Usage (from scripts/): bash code/sim/bench_A1.sh
set -euo pipefail
cd "$(dirname "$0")/../.."
B=results/A1_simulations/bench
python code/sim/run_sim.py --mode unmat --m 5 --n 4 --theta1=-1,1 --theta2=0,-1 --reps 8 --workers 4 --outdir $B --force
python code/sim/run_sim.py --mode unmat --m 8 --n 5,5 --theta1=-1,-0.5,1 --theta2=0,-0.5,-1 --reps 8 --workers 4 --outdir $B --force
python code/sim/run_sim.py --mode mat --m 10 --n 6 --theta1=-1,1 --theta2=0,-1 --reps 8 --workers 4 --outdir $B --force
python code/sim/run_sim.py --mode mat --m 10 --n 4 --theta1=-1,1 --theta2=0,-1 --reads 20 --missing 0,25,50,75 --reps 8 --workers 4 --outdir $B --force
