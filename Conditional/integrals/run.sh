#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mode=${1:-quick}
case "$mode" in
  quick|audit|sample|panels) ;;
  *) echo 'Choose quick, audit, sample or panels' >&2; exit 2 ;;
esac
python3 check.py
if [[ "$mode" == quick ]]; then exit 0; fi
(cd arrival; python3 tprice.py | diff -u tprice.txt -; python3 fee.py)
(cd dense; python3 credit.py)
if [[ "$mode" == audit ]]; then exit 0; fi
bash compile.sh
if [[ "$mode" == panels ]]; then
    (cd build; python3 ../accept/high.py; cmp law.txt ../accept/law.txt
     python3 ../accept/spectral.py; cmp cloud.txt ../accept/cloud.txt
     cp ../dense/{earlycells,latecells}.txt .
     python3 ../dense/energy.py; cmp energy.txt ../dense/energy.txt)
    (cd accept; python3 prices.py)
fi
python3 replay.py "$mode"
