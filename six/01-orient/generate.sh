#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
geng=${GENG:-/tmp/five-deps-20261219/nauty2_9_3/geng}
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
cc -O3 -std=c11 -o "$temp/orient" agy/orient_solver.c
mkdir -p certificates
for n in ${ORDERS:-7 8 9 10 11 12}; do
    for d in 3 4; do
        if [[ "$d" = 4 && "$n" -gt "${D4_END:-10}" ]]; then continue; fi
        m=$(( (n-d)*(n-d+1)/2 + d+1 ))
        out="certificates/n${n}d${d}.txt.gz"
        printf 'n=%s d=%s m=%s\n' "$n" "$d" "$m"
        "$geng" -cq -d2 "$n" "${m}:${m}" | "$temp/orient" --target "$d" | gzip -n > "$temp/data.gz"
        if gzip -dc "$temp/data.gz" | awk '$1!=1 {print; bad=1} END{print NR" records"; exit bad}'; then
            mv "$temp/data.gz" "$out"
        else exit 1; fi
    done
done
