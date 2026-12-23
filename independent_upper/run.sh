#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
mkdir -p work
g++ -std=c++17 -march=native -O3 verify.cpp -o work/verify
python3 -B table.py 1140 1450 5 8 29 3,6,10,15,20,24,26,28,30 3 4.1,22 6,15 3,3,2,1,1,1,1,1,1,1 >work/params
cd work
./verify 1.14 7.5e-11 .86 14 ../guide/guide.dat ../guide/fit.bin .92 ../guide/extra.dat 1 <params | tee cost.log
python3 -B ../check.py
