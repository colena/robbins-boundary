#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/work"
python3 -B ../claims.py 1140 1450 5 8 29 3,6,10,15,20,24,26,28,30 3 4.1,22 6,15 3,3,2,1,1,1,1,1,1,1 | tee claims.log
