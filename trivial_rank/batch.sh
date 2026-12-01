#!/usr/bin/env bash
# batch.sh MODE "k l p" ...  -- one Magma run per (k,l,p), 4 in parallel; output outputs/<kl>_<MODE>_<p>.txt
cd "$(dirname "$0")"; mode=$1; shift
printf '%s\n' "$@" | xargs -P 4 -L 1 sh -c './run.sh $0 $1 '"$mode"' $2 outputs/$0$1_'"$mode"'_$2.txt'
