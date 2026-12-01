#!/usr/bin/env bash
# run.sh k l MODE "p1,p2,..." outfile -- one Magma run of trivial_points.m for D_{k,l}, output
# appended to outfile. MODE in {D, s, t, st}. MAGMA (default "magma -b") is the Magma command.
set -e
cd "$(dirname "$0")"
MAGMA=${MAGMA:-magma -b}
tmp=$(mktemp)
sed -e "s/KK/$1/; s/LL/$2/; s/PRIMES/[$4]/; s/MODE/\"$3\"/" trivial_points.m > "$tmp"
$MAGMA "$tmp" >> "$5"
rm -f "$tmp"
