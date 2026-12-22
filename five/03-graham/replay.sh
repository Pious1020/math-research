#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
c++ -std=c++20 -O3 -pthread verify.cpp -o "$tmp/verify"
gzip -dc prime-cover.bin.gz >"$tmp/data"
"$tmp/verify" "${1:-6}" <"$tmp/data" >"$tmp/verified.log"
cmp verified.log "$tmp/verified.log"
python3 holes.py
