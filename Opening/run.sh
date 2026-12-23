#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C
g++ -O3 -std=c++17 -Wall -fsanitize=signed-integer-overflow -fno-sanitize-recover=all certified.cpp -o certified
python3 -B price.py | tee price.log
