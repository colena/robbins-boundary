#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
case "$1" in
    quick)
        python3 check.py
        python3 rectangle.py
        (cd independent_upper/reproduced && python3 ../check.py)
        ;;
    boundary|all)
        bash Lower/run.sh all
        (cd Opening && python3 check_rounding.py && bash run.sh)
        (cd FirstCutoff && g++ -O3 -std=c++17 -march=native Rank.cpp -o Rank && ./Rank > regenerated.log && cmp Rank.log regenerated.log && python3 check_first.py)
        if [[ "$1" == all ]]; then
            bash independent_upper/run.sh
            bash independent_upper/claims.sh
        fi
        python3 check.py
        ;;
    conditional)
        python3 Lower/tail.py
        bash Conditional/integrals/run.sh quick
        python3 Conditional/timing.py
        ;;
    *) echo "Choose quick, boundary, all or conditional." >&2; exit 2 ;;
esac
