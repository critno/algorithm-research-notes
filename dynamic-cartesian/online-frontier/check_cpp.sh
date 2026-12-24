#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="$PWD"
sh baseline/replay.sh
work=$(mktemp -d)
trap 'rm -f "$work/height" "$work/full" "$work/example"; rmdir "$work"' EXIT
${CXX:-g++} -std=c++17 -O2 height/cartesian_height.cpp -o "$work/height"
"$work/height" <height/sample.in >"$work/example"
diff -u height/sample.out "$work/example"
"$work/height" --test 260
${CXX:-g++} -std=c++17 -O2 -DEVERY_SEAM height/cartesian_height.cpp -o "$work/full"
"$work/full" --exhaust
