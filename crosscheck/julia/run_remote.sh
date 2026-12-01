#!/usr/bin/env bash
# Run the Arb cross-check on a Linux host.
#
#   RUN=<run folder> JULIA=<path to julia> bash run_remote.sh
#
# Expects this directory (crosscheck/julia) as the working directory and a Julia depot in
# $RUN/depot (JULIA_DEPOT_PATH). Instantiates Project.toml/Manifest.toml, runs the smoke
# file, then the full file, writing all outputs to ./out.
set -eo pipefail
: "${RUN:?set RUN}" "${JULIA:?set JULIA}"
export JULIA_DEPOT_PATH="$RUN/depot"
export TMPDIR="$RUN/tmp"
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p out/smoke "$TMPDIR"
nice -n 10 "$JULIA" --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.status()'
nice -n 10 "$JULIA" --startup-file=no --project=. certify.jl smoke_values.csv out/smoke
nice -n 10 "$JULIA" --startup-file=no --project=. certify.jl python_values.csv out
