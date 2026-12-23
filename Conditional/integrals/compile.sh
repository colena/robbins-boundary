#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
export TMPDIR="$PWD/build"
compile_comparison_kernel() {
    local name=$1
    g++ -O3 -std=c++17 -march=native -Ishared -ffp-contract=off -frounding-math \
        -fsanitize=signed-integer-overflow -fno-sanitize-recover=all "$name.cpp" -o "build/${name#*/}"
}
export -f compile_comparison_kernel
printf "%s\n" accept/{early,time,run,records} reject/{high,solver,extra,option,six,wide} dense/energy arrival/veto | xargs -n1 -P "${JOBS:-2}" bash -c 'compile_comparison_kernel "$1"' _
