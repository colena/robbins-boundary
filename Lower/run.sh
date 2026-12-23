#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
python3 -c 'import sys;sys.exit(not __debug__)'
case "${1:-all}" in
  audit) python3 assemble.py ;;
  all)
    (cd baseline; python3 check.py; python3 check_singletons.py)
    (cd second; python3 check.py; python3 audit.py)
    (cd baseline; python3 opening.py 1.675 128)
    (cd final; python3 early.py; python3 driven.py)
    python3 assemble.py ;;
  *) echo 'Use bash run.sh all or bash run.sh audit' >&2;exit 2 ;;
esac
