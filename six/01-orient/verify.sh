#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
geng=${GENG:-/tmp/five-deps-20261219/nauty2_9_3/geng}
temp=$(mktemp -d)
trap 'rm -rf "$temp"' EXIT
c++ -std=c++17 -O3 -Wall -Wextra -Werror verify.cpp -o "$temp/verify"
for n in ${ORDERS:-7 8 9 10 11 12}; do
    for d in 3 4; do
        if [[ "$d" = 4 && "$n" -gt "${D4_END:-10}" ]]; then continue; fi
        m=$(( (n-d)*(n-d+1)/2 + d+1 ))
        f="certificates/n${n}d${d}.txt.gz"
        gzip -t "$f"
        "$geng" -cq -d2 "$n" "${m}:${m}" | "$temp/verify" "$n" "$d" <(gzip -dc "$f")
    done
done
