#!/bin/sh
# Runs the exact checks and compares the output with output.txt.
# Needs Python 3.8 or later and a C++17 compiler with 128-bit integers (GCC or Clang).
# About two minutes with four processor cores.
cd "$(dirname "$0")" || exit 1
T=$(mktemp -d); trap 'rm -r "$T"' EXIT
CXX=${CXX:-c++}
for p in orders audit cylinders; do $CXX -std=c++17 -O3 -o "$T/$p" $p.cpp || exit 1; done
for k in 0 1 2 3; do "$T/orders" all $k 4 > "$T/part$k" & done; wait
{
  cat "$T"/part? &&
  awk '{s += $7} END {printf "sum of the parts: %.0f (3^24 = 282429536481)\n", s}' "$T"/part? &&
  "$T/orders" sym && python3 -B symmetric.py && "$T/audit" &&
  python3 -B bodies.py "$T/orders" && python3 -B seven.py && python3 -B slabs.py &&
  python3 -B cylinders.py && "$T/cylinders" < cylinders.txt
} > "$T/out" || { cat "$T/out"; echo FAILED; exit 1; }
cat "$T/out"
cmp "$T/out" output.txt && echo "all checks passed, output as expected"
