#!/bin/zsh
# Exact verification of Conj 2 via mode 3 (cubes + diagonal (d-1)-sets), budget N/d-1.
for d in 5 6 7 8 9 10 11 12; do
  for ((N=2*d; N<=126; N+=d)); do
    b=$((N/d-1))
    r=$( (timeout 400 ./cubes $N $d 3 $b 1 2>/dev/null || echo "TIMEOUT") | tail -1)
    echo "d=$d N=$N : $r"
  done
done
