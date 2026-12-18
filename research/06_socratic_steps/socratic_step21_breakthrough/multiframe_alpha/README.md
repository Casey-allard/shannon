# Step 21 task-7 — α(U_lowe_K6–8) primal probe (seat: multiframe-alpha)

Date: 2026-12-16 (ET). Host: wick. Repo `/home/callard/shannon` (HEAD bb2c058, clean).
Seat dir: `/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha/`.
CPU only (CUDA_VISIBLE_DEVICES empty), at most 8 threads for this seat. No commits.

## Pre-registered question and criteria
- Question: is α(U_lowe_K6) > 367? (then α(C7^5) >= 368 => rate >= 368^(1/5) = 3.2599... > C23 = 3.2588407547...)
- Data: `research/06_socratic_steps/socratic_step19_blackboard/track_m/frames/U_lowe_K{6,7,8}.txt` (1946 / 2266 / 2583 vertices in Z7^5),
  witness `external/c7_proof_bundle/certificates/witness_k5_367.json`; graph x~y iff every coordinate has cyclic distance <=1 (x != y).
- SUCCESS: a verified 368 independent set in some U_lowe_K>=6 (message lead immediately).
- KILL: CP-SAT proves α(U_lowe_K6)=367 (or any valid upper bound <=367). A heuristic plateau is NOT a kill.

## TL;DR (status at wrap-up ~15:35 ET)
- **No 368-set was found; α(U_lowe_K6) is NOT settled by an exact proof in this seat.**
- [Numerical] Local search (~5.7e9 ILS iterations / 4.0e8 accepted plateau moves at KMAX=3; 1.36e8 at KMAX=8),
  a targeted V6 force-insert repair (764 runs), 1-for-2 swap checks: all stay at 367. No improvement.
- [Numerical] Clique LP bound 377.5474; adding 11 valid alpha<=367 induced-subgraph cuts leaves it unchanged;
  the LP optimum satisfies all odd-cycle inequalities (min odd closed-walk weight 0.999999999999997).
- [Numerical] CP-SAT (7 workers, prefix cuts, objective max, hinted 367) was still RUNNING at wrap-up;
  dual bound stuck at 379 (from 11 s) and primal 367; no proof yet. It has a 7200 s limit ending ~17:11 ET
  and will write `results/alpha_K6_cut.json` if it finishes (OPTIMAL, ub=367 => α=367).
- [Numerical] CP-SAT t=1 sub-problem (at most one vertex from V6=U6 minus U5, total >=368) launched 15:29 ET,
  1 worker, 900 s; no answer by wrap-up. UNSAT would only rule out |S ∩ V6|=1 (not the full question).
- [Numerical] HiGHS MILP (1 thread) was killed at 476 s: dual bound 376.963, incumbent 364 — not competitive.
- [Proved-fact] witness_k5_367.json is independent in C7^5 (0 bad pairs) but **only 79/367 of its words lie in
  U_lowe_K6** (288 missing) => it cannot seed U6 local search. It intersects I_tandon, X_tandon and the K5 optimum
  in 32 points each. Usable in-graph 367-sets: I_tandon, X_tandon and `track_m/m2/alpha_U_lowe_K5_mis.txt`
  (all verified independent in U6, 0 bad pairs each).
- [Proved-fact] α(U_lowe_K2)=367 re-verified independently: 702 vertices, 32 isolated, remaining 670 bipartite
  335+335 with a perfect matching => α = 702 - 335 = 367 (validates the U2 prefix cut).

## Data / structural facts (all exact)
| graph | n | m | deg mean | deg min | deg max |
|---|---|---|---|---|---|
| U_lowe_K6 | 1946 | 19922 | 20.47 | 7 | 37 |
| U_lowe_K7 | 2266 | 27850 | 24.58 | 7 | 44 |
| U_lowe_K8 | 2583 | 36980 | 28.63 | 11 | 51 |
- U6 is connected (1 component). U6 = U5 ∪ F6, |U5|=1642, F6 is an Aut-image of X_tandon with |F6 ∩ U5|=63,
  so V6 = U6 minus U5 has 304 vertices and **is independent** (0 internal edges).
- V6 neighbourhoods in U5: 304 distinct, no twins, no dominance (no N(v) subset N(w)); no degree <=2 vertex
  and no closed-neighbourhood domination anywhere in U6 => basic MIS reductions do nothing (kernel = whole graph).
- No non-trivial affine automorphism of U6 (all 13406 degree-consistent candidate translations and all 3840
  signed coordinate permutations tested; only identity) => no symmetry breaking from Aut(C7^5).
- Witness overlap: |witness ∩ I| = |witness ∩ X| = |witness ∩ K5mis| = 32. K5mis ∩ I = 364, K5mis ∩ X = 32.
- Clique LP for U4 / U5 / U6 = 369.000 / 372.4956 / 377.5474 (vs α = 367).

## What was run (scripts in this dir, results in results/)
1. `01_verify.py` — load U_lowe_K6/7/8, exact pairwise verification of the 367 witness, stats, saves
   `results/adj_K6.npy`, `results/verify_witness.json`. Witness is independent in C7^5 but not in U6 (288/367 missing).
2. `02_known_sets.py`, `07_v6_stats.py`, `11_v6_structure.py`, `19_automorphisms.py`, `09_reduce.py` — structure above.
3. `03_one_swap_check.py` — no (1,2)-swap available from the three 367 seeds (cnt-1 groups have no nonadjacent pair;
   largest cnt-2 common-blocker group = 2 for K5mis/I only).
4. `08_targeted_repair.py` — for every v in V6 with cnt(v)<=6: force-insert v, remove its S-neighbours, greedy fill
   + (1,2)-swaps. Tested 235 (K5mis), 235 (I_tandon), 294 (X_tandon) v's; **every** run returned 367.
   (A first buggy version removed non-S neighbours and reported fake 379/389 sets; fixed; every reported >=368 is
   asserted A[S,S].sum()==0 in code and the bogus files were deleted. No credible 368 exists.)
5. `06_ils_base.cpp` (+ compiled `06_ils_base`) — plateau-accepting ARW-style ILS for the m=1 graph: perturb a
   random non-solution vertex of tightness 1..KMAX, remove its S-neighbours, insert, greedy fill, (1,2)-swaps,
   rollback if |S| drops. Seeded from alpha_U_lowe_K5_mis.txt (367). `ils_K6_s1.log` (KMAX=3): it=5.75e9,
   acc=394,630,434, best=367. `ils_K6_s2_k8.log` (KMAX=8): it=1.70e8, acc=135,821,110, best=367. Never improved.
6. `05_greedy_clique_cover.py` — greedy unit-cube clique cover: 470 (K5), 479 (K6) => far above 367, useless.
7. `10_clique_lp.py`, `16_lp_with_cuts.py`, `14_oddcycle_probe.py`, `15_oddcycle_sep.py` — LP and cut analysis:
   clique LP(U6)=377.547378 (12,144 unit-cube cliques) = fractional clique cover; adding prefix cuts U2..U5<=367
   plus 7 induced subgraphs of known α=367 (G710 ∩ U6 = 707, g3frame ∩ U6 = 729, gbridge900 ∩ U6 = 741, part3
   unions ∩ U6 = 729/737/728/727) leaves the LP at 377.547378; doubled-graph Dijkstra over all 1946 sources gives
   shortest odd closed walk weight 0.999999999999997 (a triangle) => LP optimum satisfies every odd-cycle inequality.
8. `13_partition_bound.py` / `18_slice_alpha.py` — partition bound: x0-slice 272 vertices, α=89 OPTIMAL (0.12 s),
   LP 89.5; sum over 7 slices ~623 >> 367 => partition bound useless.
9. `12_highs_milp.py` — HiGHS 1.16.0 MILP (clique+prefix rows, 1 thread): at 476 s dual bound 376.963, best 364
   (gap 3.56%); killed as non-competitive (`results/highs_K6_t1.log`).
10. `04_cpsat_alpha.py` — OR-Tools 9.15 CP-SAT: unit-cube clique constraints + all edges + prefix cuts
    sum_{U_lowe_Kj} x <= 367 (j=2..5) + hint K5mis (367), maximize sum x, 7 workers, 7200 s limit, start 15:11 ET
    (wick PID 482706): `#Bound 11.22s best:367 next:[368,379] max_lp`, no stronger bound by wrap-up.
    Log `results/cpsat_K6_cut.log`; `results/alpha_K6_cut.json` is written only when it finishes.
11. `21_cpsat_t1.py` — CP-SAT feasibility: sum x >=368 AND sum_{V6} x <=1 (=> exactly one new-frame vertex);
    1 worker, 900 s; launched 15:29 ET; log `results/cpsat_K6_t1.log` -> `results/cpsat_K6_t1.json`.
12. `20_verify_U2_alpha.py` — bipartite perfect-matching certificate for α(U2)=367 (see TL;DR).

## Interpretation / what remains
- All heuristic and LP evidence points to **α(U_lowe_K6)=367** (no 368 found; LP optimum odd-cycle tight;
  no structural slack: no symmetry, no reductions, no clique-cover bound).
- The exact decision is still **open**: CP-SAT had not improved its dual bound past 379 after ~18 min
  (K5 took 1465 s with 4 workers on 1642 vertices, so K6 may need hours). The 7-worker max run is left alive
  on wick (ends ~17:11 ET).
- Next exact steps: (a) read `results/alpha_K6_cut.json`; if OPTIMAL with alpha_ub=367, record the kill;
  (b) if it times out, restart CP-SAT with the 11 extra valid α=367 cuts added (they did not move the LP but
  cut off integer 368-sets); (c) try the t=1/t=2/... decomposition (21_cpsat_t1.py pattern); (d) only if a 368
  appears, verify all pairs in exact integer arithmetic and message lead (rate 368^(1/5)=3.2599..., corridor moves).
- K7 (2266) and K8 (2583) were NOT attempted (per task: only after K6=367). Null control U_rand_K6 not needed
  (no positive result).
- CAUTION for re-use: my first targeted-repair version had a neighbour-removal bug and produced fake 379/389 sets;
  all reported sets are asserted independent in code and the bogus files were deleted. Recorded here for audit.

## Files
- scripts: `01_verify.py` ... `21_cpsat_t1.py`, `06_ils_base.cpp` (+ binary `06_ils_base`), `04_cpsat_alpha.py`,
  `12_highs_milp.py`, `10_clique_lp.py`, `15_oddcycle_sep.py`, `16_lp_with_cuts.py`, `18_slice_alpha.py`.
- results: `verify_witness.json`, `targeted_repair.json`, `adj_K6.npy`, logs/JSONs as named above.
