#!/bin/zsh
# sweep: Conj2 (mode 0) and Conj3 (mode 1) for d | N
for d in 4 5 6 7 8 9 10; do
  for ((N=2*d; N<=72 && N<=128; N+=d)); do
    b=$((N/d-1))
    r3=$(./cubes $N $d 1 $b 1 2>/dev/null | tail -1 | sed 's/.*found=\([0-9]*\).*/\1/')
    r2=$( (timeout 120 ./cubes $N $d 0 $b 1 2>/dev/null || echo "TIMEOUT") | tail -1)
    echo "d=$d N=$N conj3_counterexample=$r3 conj2: $r2"
  done
done
