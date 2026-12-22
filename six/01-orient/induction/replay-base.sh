#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
geng=${GENG:-/tmp/five-deps-20261219/nauty2_9_3/geng}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
c++ -O3 -std=c++17 -Wall -Wextra -Werror base12.cpp -o "$work/base"
"$geng" -D9 12 0:17 | "$work/base"
