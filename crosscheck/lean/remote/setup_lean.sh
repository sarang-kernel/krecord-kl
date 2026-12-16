#!/bin/bash
# Lean 4 + Mathlib setup and build for crosscheck/lean (run folder only, CPU only).
set -eo pipefail
RUN="${RUN:?set RUN to a run folder on the build host}"
export ELAN_HOME=$RUN/elan
export XDG_CACHE_HOME=$RUN/cache
export MATHLIB_CACHE_DIR=$RUN/cache/mathlib
export HOME=$RUN/home
export TMPDIR=$RUN/tmp
export LEAN_NUM_THREADS=16
mkdir -p "$ELAN_HOME" "$XDG_CACHE_HOME" "$MATHLIB_CACHE_DIR" "$HOME" "$TMPDIR"
export PATH=$ELAN_HOME/bin:$PATH
cd "$RUN"
if [ ! -x "$ELAN_HOME/bin/elan" ]; then
  curl -sSfL -o elan.tar.gz https://github.com/leanprover/elan/releases/download/v4.5.0/elan-x86_64-unknown-linux-gnu.tar.gz
  tar xzf elan.tar.gz
  ./elan-init -y --no-modify-path --default-toolchain none
fi
elan --version
cd "$RUN/lean"
elan toolchain install "$(cat lean-toolchain)" || true
lean --version
lake --version
echo "== lake update"
nice -n 10 taskset -c 0-15 lake update mathlib 2>&1 | tail -20
echo "== cache get"
nice -n 10 taskset -c 0-15 lake exe cache get 2>&1 | tail -20
echo "== setup done"
