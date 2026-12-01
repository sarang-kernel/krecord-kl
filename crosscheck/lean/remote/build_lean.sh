#!/bin/bash
set -o pipefail
RUN="${RUN:?set RUN to a run folder on the build host}"
export ELAN_HOME=$RUN/elan XDG_CACHE_HOME=$RUN/cache MATHLIB_CACHE_DIR=$RUN/cache/mathlib
export HOME=$RUN/home TMPDIR=$RUN/tmp LEAN_NUM_THREADS=16
export PATH=$ELAN_HOME/bin:$PATH
cd "$RUN/lean"
TAG=${1:-run}
nice -n 10 taskset -c 0-15 lake build > "$RUN/build_$TAG.log" 2>&1
echo "BUILD_EXIT $?" >> "$RUN/build_$TAG.log"
