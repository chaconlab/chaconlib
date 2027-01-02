#!/bin/bash
# check_warnings.sh [build dir] : builds every component (chaconlib_check and
# chacon_structio) with -O2 -Wall -Wextra -Werror, out of tree, and fails on a warning.
# apps/ is built by the consumers that use each program (IMODFIT, korpm, ...).
#
# The components build without a warning under gcc 13 (2027-01-02). Run this
# before a commit that touches src/ or apps/; the consumers have the same gate
# as an option, <PROJ>_WERROR=ON, which also covers chaconlib under their flags.
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
build=${1:-$(mktemp -d)}
cmake -S "$here" -B "$build" -DCHACONLIB_DEFAULT_OPTIONS='-O2;-Wall;-Wextra;-Werror' > "$build.cfg.log"
if cmake --build "$build" --clean-first --target chaconlib_check chacon_structio -j"$(nproc)" > "$build.log" 2>&1; then
  echo "no warnings ($build)"
else
  grep -E 'error:|warning:' "$build.log" | sort -u | head -40
  echo "FAILED: see $build.log"; exit 1
fi
