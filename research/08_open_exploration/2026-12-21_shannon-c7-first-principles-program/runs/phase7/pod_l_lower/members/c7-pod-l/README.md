# c7-pod-l — Phase 7 lead member: size-22 orbit enumeration stalls at 90 orbits; MILPs time out

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-86` (`solve-p7-l`).
**Phase-7 dir:** `runs/phase7/pod_l_lower/`.

## Objective

Continue exact `α(Q²)` orbit enumeration/exact lift UNSAT to decide 21 vs22;
exact certificate required; no finite-only Θ claim.

## Result

**Exact value NOT settled; rigorous interval stays `21 ≤ α(Q²) ≤ 22`
(`α(G′)∈[20,21]`).** No new orbit beyond the **90 distinct `Aut(Q)`-orbits**
was found in Phase 7; all known lifts are UNSAT. **Every MILP attempt ended
in timeout/stop, never HiGHS status2 Infeasible**; no 22-set. Therefore no
proof of `α≤21`; exact open in `{21,22}`.

### Lead actions/results

- Recomputed canonical union of ALL accessible phase5/6 sources:
  **90 distinct size-22 orbits** (`outputs/known_union_all.json`; orbit sizes
  294×73, 147×16, 98×1), matching w4's `known_orbits90`. Sources included
  w3p5, w1p5, w3p6all, w1p6new, w4p6new, lead p6 orbits, w5 extra/orbits.
- Built highspy MILP with 98 binary vars `u,w` (m=u+w, w≤u), 1379 clique
  constraints, sum22, u0=1, and exact-assignment cuts for all images with
  u0=1 of the 90 orbits (10,691 cuts). Random-objective trials (20s each)
  returned kTimeLimit with no incumbent; no new orbit.
- **Symmetry-broken model** (`scripts/p7_sym.py`): added full
  `Stab_Aut(Q)(0)` lex-leader constraints (order6 group, 5 nonidentity
  elements; 245 E binaries +245 d continuous, total588 vars). Verified all
  90 known orbits have an `m0≥1` image satisfying the lex constraints
  (90/90). Run with time_limit300 timed out at the 100s test cap; no
  solution, no status2. Files `outputs/p7_sym_run.txt`.
- **Raw random greedy sampler** (`scripts/sample_m22.cpp`) produced no
  new canonical orbits; **MCMC single-unit transfer walk** (`mcmc_m22.cpp`)
  accepted 0 moves from known patterns (all known patterns locally maximal
  under unit transfers), no new orbits.
- **Random-objective 49-integer-variable MILP sampling without cuts**
  (87 trials, 30 feasible solutions in75s) produced **0 new orbits**
  beyond90 (suggestive only, not a proof).
- C++ raw DFS prototypes not finished; not used. All binaries deleted.

### Worker results (all partial)

- **w1:** loaded all90, built 10,646 cuts; random-objective/zero-objective
  trials all HiGHS status13 kTimeLimit with no x; **LP relaxation with all90
  cuts = 24.1538461538** (not decisive); raw DFS >34.6M nodes no solution;
  no new orbit.
- **w3:** loaded90, all 90 independently lift-tested UNSAT (max153 nodes);
  built10,691 cuts; zero-objective30/600s and random-objective all
  timeouts/no primal; scipy random/int status1 time limit; `completed:false`,
  never status2; no new orbit.
- **w4:** independent highspy seeded90 (rows12120,cuts10691); random25s and
  zero-objective180.9s kTimeLimit no incumbent; 600s restarted killed at
  deadline; completed=false; no new orbit; audited siblings, no false claim.
- **w5:** collected **171 unique feasible size-22 patterns** (90 canonical +
  extra w1 samples +20 fresh random patterns) and exhaustive AC-3+MRV lift
  CSP all UNSAT (335,601 nodes, max45,497,23.7s); exhaustive for171
  patterns, NOT orbit coverage; no22-set.
- **w2:** theta-tightness consolidation; **H3 route rigorously dead**
  (Phase6 exact PSD upper certificates U1=4.0628815876049171,
  U2=4.0122175913084609; with α(Q²)≥21 any H3 constant has
  C≥21/U2²=1.304518790972>θ(Q)/4 and Cρ₂(Q)≥21/U2=5.234013241329>θ(Q),
  so H3⇒F₂(Q)<θ(Q) is dead for every constant; universal finite H3 open).
  No new strict multiplicative upper bound below θ(Q).

### Theta-tightness context

- `θ(Q)=5.216754752740535`; `θ(Q²)=27.214530150240957`;
  `θ(G′)∈[20,27.214530150240957]` unsolved; θ=θ′=Delsarte LP.
- Fractional Haemers `√21≤Θ(Q)≤H_f(Q;F)≤49/8=6.125`; no `d/s<5.21675`.
- H3 route dead as above; universal finite H3 remains open.
- Rates: α=21→√21=4.582575695 (lift1029 words rate3.1773805237,
  α(Q³)≥84, α(Q⁴)≥441, δ₂=0.2283533875); α=22→√22=4.690415760
  (lift1078 words rate3.2021115724, α(Q³)≥88, α(Q⁴)≥484,
  δ₂=0.1916083108). All finite only.
- One-way conditional `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.
  No finite-only Θ claim.

## Files

`scripts/{build_cuts.py,p7_enum.py,p7_sym.py,hom_pattern.cpp,sample_m22.cpp,mcmc_m22.cpp,dfs_count.cpp,dfs_m22.cpp,test22_subsets.cpp,hom_support.cpp}` (sources only; binaries deleted),
`outputs/{known_union_all.json,known_canon.txt,known_orbits75.json,discovered.json,p7_run.txt,p7_sym_run.txt,p7_sym_result.json?,sampled_new_orbits.json,mcmc_log.txt,sample_log2.txt,cliques.txt,perms.txt,dfs_count_log.txt,...}`.
All runs CPU-only (`CUDA_VISIBLE_DEVICES=""`, pinned python); only
`runs/phase7/pod_l_lower/` written.

## Status

Phase 7 complete at lead deadline. **Open:** exact `α(Q²)∈{21,22}`; MILP
never status2, no22-set; finish orbit enumeration or find new method.
Theta-tightness/H3 route closed; universal H3 open; no finite-only Θ claim.
