# Independent checks

Programs written separately from the main pipeline, sharing no code with it. They recheck the
rank lower bound (§3 of the paper) and the Mordell–Weil sieve (§6–§8) from the stored
certificates in `sieve/certificates/` and logs in `sieve/logs/`.

- `python_cantor/`: own Cantor arithmetic in Python; rank `≥ 4` without the descent, torsion.
- `sieve_recheck/`: second GP implementation of Stages A–C, a separate Rust Stage-A program,
  Magma group checks, known points, direct search.

Each directory has a README with details. Run each command in the directory of the script
(path in the first column). Expected results are in the first lines of every script.

| Claim in paper | Command | Stored output |
|---|---|---|
| §3 Torsion: `#J(F_7) = 107`, `#J(F_11) = 178` | `python_cantor/`: `python3 jacobian_cantor.py 7 11 13 17 19 23` | `jacobian_cantor.out` |
| §3 `rank J(Q) ≥ 4` without descent, `p = 7703`: `\|H_2\| = 64`, `\|H_2[2]\| = 16` | `python_cantor/`: `python3 rank_lower_bound_split_prime.py 7703:58641216` | `rank_lower_bound_split_prime.out` |
| same, GP code, `p = 7703, 14699` | `python_cantor/`: `gp -q -s 2000000000 rank_lower_bound_split_prime.gp` | `rank_lower_bound_split_prime_gp.out` |
| §3 `rank J(Q) ≥ 4` from `x − T` images mod `p` | `python_cantor/`: `python3 descent_map_single_prime.py 7 11 13 7703`; `python3 descent_map_joint_rank.py 200` | `descent_map_single_prime.out`, `descent_map_joint_rank.out` |
| §3 coordinates of the known points, the set `W` | `sieve_recheck/known_points/`: `gp -q rational_point_coordinates.gp`; `gp -q known_residues_square_condition.gp` | `rational_point_coordinates.out`, `known_residues_square_condition.out` |
| §8 Stage A: complete tables at `q = 3, 563, 599, 823, 1733` equal the main sieve's | `sieve_recheck/stage_a_tables/`: `(echo 'QS=[3,823,1733];'; cat recheck_stage_a_tables.gp) \| gp -q -s 2000000000`, and with `QS=[563,599]; DUMP="main_sieve_tables_q563_599.txt";` | `recheck_stage_a_tables_q3_823_1733.out`, `recheck_stage_a_tables_q563_599.out` |
| §8 Stage A: the 33 logged rejections | `sieve_recheck/stage_a_tables/`: `gp -q -s 2000000000 recheck_stage_a_rejections.gp` | `recheck_stage_a_rejections.out` |
| §8 Stage A: the first six lifts, own implementation (`#S = 64, 213, 327, 796, 15, 12`) | `sieve_recheck/stage_a_tables/`: `python3 recheck_first_six_lifts.py` (numpy) | `recheck_first_six_lifts.out` |
| §8 Stage A: separate Rust program, 817 primes, `S_i = W mod B_i` from lift 6 to 67, same `B` | `sieve_recheck/stage_a_rust/`: `cargo build --release && target/release/stage_a_sieve 5 rerun.log` | `run_five_start_cosets.log` |
| §8 Stage A: from all 16 cosets, 148, 444, 563, 1292, 16 residues, then `W mod B_i` | same, with `START16=1` | `run_sixteen_start_cosets.log` |
| §8 Consistency tests: Stage A on `C` keeps exactly the 18 known points | same, with `CONTROL=1` | `control_curve_c_no_square_condition.log` |
| §8 Stage A: Rust arithmetic agrees with GP | `sieve_recheck/stage_a_rust/`: `gp -q -s 2000000000 check_arithmetic.gp`; `target/release/stage_a_sieve val $(cat validation_primes.txt)` | `arithmetic_gp.out`, `arithmetic_rust.out` |
| §8 Stage A: Magma group orders for the 9588 good `q ≤ 10⁵` | `sieve_recheck/magma_group_checks/group_orders_part*.m` in Magma | `group_orders_part*.out` |
| §8 Stage B: all 243 steps from `BZ⁴`, lattices equal the logged ones | `sieve_recheck/stage_b/`: `(echo 'STEPS=[1..243]; HCP=0;'; cat recheck_stage_b.gp) \| gp -q -s 2000000000` | `recheck_stage_b_all_steps.out` |
| §8 Stage B: the test is not vacuous (fails at unused `q = 223, 227, 257`) | `sieve_recheck/stage_b/`: `(echo 'UNUSED=[223,227,257];'; cat recheck_stage_b.gp) \| gp -q -s 2000000000` | `recheck_stage_b_unused_primes.out` |
| §8 Stage B: 10 steps with Magma's `AbelianGroup` | `sieve_recheck/magma_group_checks/stage_b_step_*.m` in Magma | `stage_b_step_*.out` |
| §7, §8 lattice minimum `m(L) = 3.549…E271 > 1.0033E267` | `sieve_recheck/stage_c/`: `gp -q -s 2000000000 recheck_stage_c.gp` | `recheck_stage_c.out` |
| §8 Direct search: exactly 24 solutions with `\|y\| ≤ 10⁶` | `sieve_recheck/direct_search/`: `gp -q -s 2000000000 direct_search.gp` | `direct_search.out` |

Software: PARI/GP 2.19, Python 3, Rust (stable), Magma 2.29 (online calculator suffices).
