#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/cart" "$work/full" "$work/example"; rmdir "$work"' EXIT
${CXX:-g++} -std=c++17 -O2 cartesian_online.cpp -o "$work/cart"
"$work/cart" < sample.in > "$work/example"
diff -u sample.out "$work/example"
"$work/cart" --test 260
${CXX:-g++} -std=c++17 -O2 -DEVERY_SEAM cartesian_online.cpp -o "$work/full"
"$work/full" --exhaust
if command -v node >/dev/null 2>&1; then node raw_blocker.js; else echo 'Optional Node test skipped (node not found).'; fi

