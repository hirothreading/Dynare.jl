#!/bin/bash
# Runs make_noise.m (noise.csv and noise_replays.csv, the moves of the measured-noise criterion) with MATLAB Dynare 7.2, on the
# machine of the fixtures: the base runs are checked bit for bit against fixtures.csv and traces.csv. A few minutes.
# Usage: run_matlab_noise.sh   (DYNARE_REF, MATLAB, OUT_DIR, ONLY as in run_matlab.sh)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
exec "$HERE/run_matlab.sh" make_noise
