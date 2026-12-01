#!/usr/bin/env bash
# Rerun the checks of the paper and compare each result with the value the paper states.
#   ./verify.sh          about 2 minutes (PARI/GP; the Rust build and Stage B rerun need cargo)
#   ./verify.sh --full   about 1 hour on 10 cores: adds the Stage A rerun, all 243 Stage-B steps in
#                        both gp checkers, and the PARI saturation check at all odd l <= 200
# Magma scripts are not run here; their outputs are stored next to them (*.out).
set -u
cd "$(dirname "$0")"
ROOT=$(pwd)
FULL=0; [ "${1:-}" = "--full" ] && FULL=1
GP="gp -q -s 2000000000"
pass=0; fail=0

# check <label> <dir> <command> <expected> ...
# Each <expected> must occur in the output: "=text" must be a whole output line, otherwise
# "text" must be a substring of one line.
check() {
  local label=$1 dir=$2 cmd=$3; shift 3
  local out; out=$(cd "$ROOT/$dir" && eval "$cmd" 2>&1)
  local ok=1 s
  for s in "$@"; do
    case $s in
      *$'\n'*) echo "    bad expectation (multi-line): $s"; ok=0 ;;
      =*) grep -qxF -- "${s#=}" <<<"$out" || { ok=0; echo "    missing line: ${s#=}"; } ;;
      *) grep -qF -- "$s" <<<"$out" || { ok=0; echo "    missing: $s"; } ;;
    esac
  done
  if [ $ok = 1 ]; then echo "PASS  $label"; pass=$((pass+1)); else echo "FAIL  $label"; fail=$((fail+1)); fi
}

echo "== Section 2: the curves"
check "map D -> C is the identity of Prop. 2.1; Gal(F) = S5" curve "$GP reduction_map.gp" \
  "=0" '=[120, -1, 5, "S5"]'
check "rational points of the quotient (scaled model, disc 5^8*29^2*1009)" curve "$GP rational_points.gp" \
  "disc: [5, 8; 29, 2; 1009, 1]"
check "field K: disc F = 5^20*29^2*1009, class number 1" curve "$GP number_field.gp" \
  "disc [5, 20; 29, 2; 1009, 1]" "clgp []" "index [O_K:Z[T]] Mat([5, 10])"

echo "== Section 3: the Mordell-Weil group"
check "torsion is trivial" mordell_weil "$GP torsion.gp" "torsion bound gcd #J(F_p) = 1"
check "Sel^2 has dimension 4, spanned by X = -10,-5,0,5; bnfcertify" mordell_weil \
  "$GP selmer_rank.gp" "bnfcertify: 1" "rank of 4 points X=-10,-5,0,5 in Sel: 4  all five: 4"
check "sanity check: rank >= 3 from reductions at p < 400" mordell_weil "$GP rank_lower_bound_small_primes.gp" "rank lower bound: 3"
check "Jacobian arithmetic self-test (orders)" mordell_weil "$GP jacobian_selftest_orders.gp" \
  "failures: 0"
check "Jacobian arithmetic self-test (group law)" mordell_weil \
  "$GP jacobian_selftest_group_law.gp" "failures: 0"
check "rank >= 4 at p = 7703 without descent" independent/python_cantor \
  "python3 rank_lower_bound_split_prime.py 7703:58641216" "|H_2|=64, |H_2[2]|=16"
check "rank >= 4: joint rank of the 9 known points is 4 (Python Cantor arithmetic)" \
  independent/python_cantor "python3 descent_map_joint_rank.py 200" "joint rank of all 9 points: 4"
if [ $FULL = 1 ]; then
  check "saturation at all odd l <= 200 (PARI)" mordell_weil "$GP saturation.gp" \
    "all odd l <= 200: <D1..D4> is l-saturated"
else
  check "saturation at odd l <= 13 (PARI; --full: l <= 200)" mordell_weil \
    "sed 's/^LMAX = 200;/LMAX = 13;/' saturation.gp | $GP" "all odd l <= 13: <D1..D4> is l-saturated"
fi

echo "== Section 4: local restrictions"
check "exactly 5 cosets survive" local \
  "$GP local_restriction.gp | sed -n '/surviving cosets/,\$p' | tail -n +2 | tr -d ' ' | paste -sd ' ' -" \
  "=[0,0,0,1] [0,0,1,0] [0,1,0,0] [1,0,0,0] [1,1,1,1]"

echo "== Section 5: the Baker bound"
check "log|X| <= 7.9855e532" baker "$GP baker_bound.gp" "overall: log|X| <= 7.9855 e532"
check "without the reduction of kappa the bound is 6.9e737 (Section 5)" baker \
  "(echo 'NOREDUCE=1;'; cat baker_bound.gp) | $GP" "overall: log|X| <= 6.8666 e737"

echo "== Sections 6-7: the sieve and the lattice minimum"
check "certificate checksums (Appendix A)" sieve \
  "shasum -a 256 certificates/final_lattice.txt certificates/B.txt certificates/stage_a_residues.txt certificates/stage_b_trace.txt" \
  "=1de001affee603be6822afd280fa30678d286ec2f10f29b9d2ba25663b835080  certificates/final_lattice.txt" \
  "=18a6e3bb357bee766e90994e5f8558608fe0369b0d1d21362988597c63cfa78c  certificates/B.txt" \
  "=1813e140d20170de0b015055de41652a67ceaf41d7855273b810de68ce17203b  certificates/stage_a_residues.txt" \
  "=9587824436f1d2031bdacb718ba3f64bc9bfe455d5e5eb63c4ebcff200985e1e  certificates/stage_b_trace.txt"
check "gp reference values for the Rust validation" sieve \
  "$GP validate_against_gp.gp | diff - validation/gp_output.txt && sed 's/ | bad=.*//' validation/rust_output.txt | diff - validation/gp_output.txt && echo identical" \
  "=identical"
if command -v cargo >/dev/null; then
  check "Rust sieve builds" sieve "cargo build --release -q && echo built" "=built"
  tmp=$(mktemp -d)
  check "Stage B rerun from the Stage-A residues reproduces the trace" sieve \
    "target/release/mwsieve stageb --afile certificates/stage_a_residues.txt --qmin 200 --qmax 3000000 --batch 1000 --target 1085 --log $tmp/b.log --ckpt $tmp/b.ckpt >/dev/null && cmp $tmp/b.log.trace certificates/stage_b_trace.txt && echo identical" \
    "=identical"
  if [ $FULL = 1 ]; then
    check "Stage A rerun reproduces the residues" sieve \
      "target/release/mwsieve stagea --B \"\$(cat certificates/B_exponents.txt)\" --qmax 100000 --minratio 5 --log $tmp/a.log --out $tmp/a.out >/dev/null && cmp $tmp/a.out certificates/stage_a_residues.txt && echo identical" \
      "=identical"
  fi
  rm -rf "$tmp"
else
  echo "SKIP  Rust sieve (cargo not found)"
fi
check "lattice minimum exceeds the bound: contradiction" sieve "$GP stage_c.gp" \
  "lower bound > 1.0033e267 : 1" "contradiction: 1"

echo "== Section 8: independent checks"
if [ $FULL = 1 ]; then
  check "all 243 Stage-B steps in gp" sieve \
    "gp -q -s 4000000000 verify_stage_b.gp | awk '/ ok\$/{n++} END{print \"steps ok: \" n \" of 243\"}'" \
    "=steps ok: 243 of 243"
else
  check "Stage-B steps 1-5 in gp (--full: all 243)" sieve \
    "(echo 'STEPS=[1,5];'; cat verify_stage_b.gp) | gp -q -s 4000000000 | awk '/ ok\$/{n++} END{print \"steps ok: \" n \" of 5\"}'" \
    "=steps ok: 5 of 5"
fi
check "33 Stage-A rejections in gp" sieve \
  "$GP verify_stage_a.gp | awk '/rejection verified/{n++} END{print \"verified: \" n \" of 33\"}'" "=verified: 33 of 33"
check "second implementation: lattice minimum" independent/sieve_recheck/stage_c \
  "$GP recheck_stage_c.gp" "min > 1.0033e267 (exact): 1"
NB=3; [ $FULL = 1 ] && NB=243
check "second implementation: Stage-B steps 1-$NB" independent/sieve_recheck/stage_b \
  "(echo 'STEPS=[1..$NB]; HCP=0;'; cat recheck_stage_b.gp) | $GP | awk '/lattice_match=1/{n++} END{print \"steps ok: \" n \" of $NB\"}'" \
  "=steps ok: $NB of $NB"
check "second implementation: the Stage-B test fails at unused primes (not vacuous)" \
  independent/sieve_recheck/stage_b "(echo 'UNUSED=[223,227,257];'; cat recheck_stage_b.gp) | $GP" \
  "unused q=223  #H=293  bad=15" "unused q=227  #H=461  bad=9" "unused q=257  #H=79  bad=3"
check "second implementation: Stage-A tables at q = 3, 823, 1733 equal the main sieve's" \
  independent/sieve_recheck/stage_a_tables \
  "(echo 'QS=[3,823,1733];'; cat recheck_stage_a_tables.gp) | $GP | awk '/sets equal=1/{n++} END{print \"primes equal: \" n \" of 3\"}'" "=primes equal: 3 of 3"
check "second implementation: the 33 logged Stage-A rejections" \
  independent/sieve_recheck/stage_a_tables "$GP recheck_stage_a_rejections.gp | awk '/rejection valid/{n++} END{print \"valid: \" n \" of 33\"}'" "=valid: 33 of 33"
check "direct search |y| <= 10^6 finds exactly the 24 solutions" curve \
  "$GP integral_points_search.gp" "24 [[-6, 9], [-1, 5], [0, 0]" "[4, 5], [9, 9]]"

echo "== Section 9: remarks"
check "Prym part: joint F2-rank 5" prym "python3 prym_rank.py prym_images_l2.out" "joint F2 rank: 5"

echo
echo "$pass passed, $fail failed"
[ $fail = 0 ]
