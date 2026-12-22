#!/bin/zsh
# For each (d, m): is there a d-cube-free subset of Z_m with density > 1-1/d ?  (budget = ceil(m/d)-1 for complement incl. 0)
for d in 6 7 8; do
  for m in $(seq $((d+1)) 60); do
    b=$(( (m + d - 1)/d - 1 ))
    [ $b -lt 1 ] && continue
    r=$( (timeout 25 ./cubes $m $d 0 $b 1 2>/dev/null || echo "TIMEOUT") | tr '\n' ' ')
    case "$r" in *HIT*) echo "d=$d m=$m: $r";; *TIMEOUT*) echo "d=$d m=$m: TIMEOUT";; esac
  done
done
echo DONE
