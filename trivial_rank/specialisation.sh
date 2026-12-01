#!/usr/bin/env bash
# specialisation.sh k l c "p1,p2,..." outfile -- as run.sh with MODE D, but on the pencil member
# prod(y-i) = c * prod(x-i) (c replaces l!/k!), zero points only: specialisation test for the
# generic Mordell-Weil rank (k-1)(l-1) of the pencil f(x) - c g(y) (Paper, Section 9.2).
set -e
cd "$(dirname "$0")"
MAGMA=${MAGMA:-magma -b}
tmp=$(mktemp)
sed -e "s/KK/$1/; s/LL/$2/; s/PRIMES/[$4]/; s/MODE/\"D\"/; s/pts := Z cat T;/pts := Z;/; s/(Factorial(l) div Factorial(k))/($3)/" trivial_points.m > "$tmp"
$MAGMA "$tmp" >> "$5"
rm -f "$tmp"
