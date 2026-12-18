# ROUND 4 — α(U_lowe_K6) follow-up (seat: multiframe-alpha)

Window: 2026-12-16 17:27–17:45 ET. Host wick; repo clean at bb2c058 (only research/06_socratic_steps/socratic_step21_breakthrough/ untracked).
Seat: `/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha/`.

## Incoming state (from Round 3)
- CP-SAT main (04_cpsat_alpha.py; 7 workers; prefix cuts; hint=K5mis; 7200 s, 15:11→17:11 ET): status FEASIBLE,
  **alpha_lb=367, alpha_ub=377** (`results/alpha_K6_cut.json`). The dual bound never improved past 379
  (`#Bound 11.22s best:367 next:[368,379] max_lp`, final ub=377): **no exact kill**.
- t=1 CP-SAT (21_cpsat_t1.py; sum_{V6} x<=1, sum x>=368; 1 worker, 900 s): status **UNKNOWN** (no solution, no UNSAT).
  **Do not use `results/cpsat_K6_t1_sol.txt`**: `sol_size=1905` in `cpsat_K6_t1.json` is an artefact of calling
  solver.Value() on an UNKNOWN solve; that vector has 19,141 bad edges and 297 V6 vertices. Junk. No t=1 set exists
  in that output. (Same caution for any UNKNOWN solve.)

## Round-4 experiments (all new this round)

### 1. LP(U5 − N(v)) sweep for all 304 v∈V6 [Numerical]
Motivation: if 1+LP(U5−N(v))≤367 for every v, then t=1 (|S∩V6|=1) impossible → α≤367 from the t=1 branch.
Script `23_lp_remove_v_sweep.py`, data `results/lp_remove_v_sweep.json` (154 s on 8 workers; clique LP of U5, 10062 cliques).
- LP(U5) = 372.49555. After removing N(v): **min 367.203 (v=49), max 370.311, mean 368.717**; 1+LP ∈ [368.20, 371.31].
- count with 1+LP ≤ 367: **0 / 304**. ⇒ LP alone excludes no V6 vertex; t=1 not closed by LP.

### 2. Pair-level LP sample [Numerical]
Script `24_lp_pair_sample.py`, data `results/lp_pair_sample.json` (23 random pairs).
- LP(U5 − N(v) − N(w)) ∈ [363.20, 366.39]; **2+LP ≤ 367 for 13/23 pairs**, >367 for 10/23 (max 368.386).
- ⇒ an LP-based branch-and-bound over V6 would prune ~half of pairs but NOT all; no proof by this alone.

### 3. SAT formulation (pysat) [Numerical, no conclusion]
- Built CNF for independent set >=368: 1946 x-vars, 19922 edge clauses, `CardEnc.atleast(bound=368)`.
  Encoding sizes (vars/clauses): kmtotalizer 14295/119539; mtotalizer 14582/131968;
  cardnetwrk=sortnetwrk 118681/175103; totalizer 23250/1913790; seqcounter 582650/1160198.
- 6-solver portfolio (cadical195, glucose42, kissat404, maplechrono, maplecm, mergesat3) on kmtotalizer,
  launched ~17:40:30 ET, 230 s in-process interrupt + 240 s external cap:
  glucose42, maplechrono, maplecm, mergesat3 returned **UNKNOWN** at 230 s (JSONs written:
  `results/sat_<solver>_t240.json`); cadical195 and kissat404 did not respond to the interrupt and were killed
  by the external 240 s timeout (no JSON). -> no SAT, no UNSAT; no conclusion from SAT.
- pysat in-process interrupt from threading.Timer worked for 4 of 6 solvers; cadical195/kissat404 ignored it.
  A 20 s cadical195 smoke test likewise did not return (90 s external cap hit).

### 4. Considered, NOT run
- CP-SAT restart with the 11 valid α≤367 cuts: not launched this round (they leave the clique LP at 377.547 and
  did not look enabling); no new timings.
- t=2,3,... decomposition; LP-based B&B over V6; more affine-image α=367 cuts; affine-image cut generation.

## Verdict
- **α(U_lowe_K6) remains UNRESOLVED**: no 368-set found; no exact upper bound ≤367 obtained.
- All heuristic + LP evidence still says α=367 (from Round 3); the Round-4 LP data adds that single-vertex removal
  is LP-invisible (bound stays ≥367.2) and only about half of V6 pairs get LP-pruned.
- No job is left running after this note (SAT portfolio ended by timeout; earlier CP-SAT runs ended).

## Files added in Round 4
- `22_lp_remove_v.py` (5-v probe), `23_lp_remove_v_sweep.py`, `24_lp_pair_sample.py`, `25_sat_build_probe.py`,
  `26_sat_run.py`; `results/lp_remove_v_sweep.json`, `lp_pair_sample.json`, `lp_sweep.log`, `sat_smoke.log`,
  `sat_<solver>_t240.log`.
- Round-3 files remain: `results/alpha_K6_cut.json` (FEASIBLE 367/377), `results/cpsat_K6_t1.json` (UNKNOWN).
