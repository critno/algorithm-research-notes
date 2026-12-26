#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$PWD"
p=${PYTHON:-python3}
work=$(mktemp -d)
trap 'rm -f "$work/out"; rmdir "$work"' EXIT
"$p" model/example.py >"$work/out"
diff -u results/example.txt "$work/out"
for mode in --dyadic --episode; do
    "$p" model/online.py "$mode" <height/sample.in >"$work/out"
    diff -u height/sample.out "$work/out"
done
"$p" model/test_versions.py
if [ "${1:-quick}" = full ]; then
    "$p" model/test_episode.py 1200
    "$p" model/test_sweep.py
    "$p" model/test_normalize.py
    "$p" model/test_grid.py
    "$p" model/test_changes.py
    "$p" model/test_frontier.py --full
    "$p" model/test_dirty.py --full
    "$p" model/test_cross.py --full
    sh check_cpp.sh
else
    "$p" model/test_episode.py 10
    "$p" model/test_frontier.py
    "$p" model/test_dirty.py
    "$p" model/test_cross.py
fi
echo 'PASS requested checks'
