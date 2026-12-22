#!/bin/sh
# Reproduce everything (<=2 CPUs). Run from this directory.
set -e
mkdir -p out
gcc -O2 -march=native -o casas_search casas_search.c
gcc -O2 -march=native -o brute brute.c
# CPU 1: normalized accelerated search (D=1 = full Casas-Alvero), p>=13
for p in 13 17 19 23 29 31 37 41 43 47 53 59 61 67 71; do
  /usr/bin/time -p ./casas_search $p 1 > out/search_p$p.txt 2> out/search_p$p.time
done &
# CPU 2: independent brute-force validation (no structural reductions)
for p in 13 17 19 23 29; do ./brute 1 $p 1 > out/brute_tz_p$p.txt; done   # trace-zero multisets, scaling orbits
for p in 2 3 5 7 11 13; do ./brute 0 $p 1 > out/brute_affine_p$p.txt; done # all multisets, affine orbits
wait
# partial-depth cross-check (structure valid for j<=12-D): counts must agree
for D in 4 6; do for p in 13 17; do ./casas_search $p $D | tail -1; ./brute 1 $p $D | tail -1; done; done > out/partial_depth_check.txt
python3 -I analyze.py   # aggregation + sympy verification -> results.json
