# Pod L — PHASE 7 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-86` (`solve-p7-l`).
**Phase-7 dir:** `runs/phase7/pod_l_lower/`.
**Full report:** `PHASE7_RESULTS.md`; blockers: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

## Executive verdict

Corridor unchanged (`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`).
**Rigorous `α(Q²)` interval unchanged: `21 ≤ α(Q²) ≤ 22`**
(`α(G′)∈[20,21]`). **Exact `α(Q²)∈{21,22}` is OPEN.**
No 22-set found; **no proof of `α(Q²)≤21`**: **all MILPs timed out**
(HiGHS kTimeLimit/status1 or stopped), never status2 Infeasible; no new
orbit beyond the canonical **90 distinct orbits**; all90 lifts UNSAT.
Theta-tightness/H3 context updated: H3 route rigorously closed for every
constant; universal finite H3 open; no new multiplicative upper<θ(Q).
No finite-only Θ claim.

## What was done

- **Canonical union = 90 distinct `Aut(Q)`-orbits** of size-22 row-fibre
  patterns (all accessible phase5/6 sources; orbit sizes294×73,147×16,
  98×1; 23,912 raw images), matching w4 known_orbits90.
- **All90 known lifts UNSAT** independently confirmed (w3 max153 nodes;
  prior phases); w5 collected **171 unique feasible patterns** and ran
  exhaustive AC-3+MRV lift CSP: all UNSAT (335,601 nodes,max45,497,23.7s);
  exhaustive for171 patterns, not orbit coverage; no22-set.
- **w1:** 10,646 cuts; random/zero-objective MILPs all HiGHS status13
  kTimeLimit with no x; **LP relaxation with all90 cuts =
  24.1538461538** (not decisive); raw DFS >34.6M nodes no solution.
- **w3:** 10,691 cuts; all90 lifts UNSAT; zero30/600s and random trials
  timeouts/no primal; scipy status1; completed=false; never status2.
- **w4:** independent highspy, rows12,120,cuts10,691; random25s and
  zero-objective180.9s kTimeLimit no incumbent; 600s restarted killed at
  deadline; completed=false; no new orbit.
- **Lead:** highspy/random objectives timeouts; **Stab_Aut(Q)(0)
  lex-leader symmetry-broken model** valid (all90 orbits have lex-valid
  m0≥1 image; 588 vars,10,691 cuts) timed out at100s test cap; random
  49-integer-var sampling87 trials/30 feasible →0 new orbits; raw greedy
  and MCMC (0 accepted single-unit moves) no new; C++ DFS unfinished/not
  used. All binaries deleted.
- **No new orbit, no status2, no22-set; enumeration remains incomplete.**

## Theta-tightness / H3 (Phase-6 exact results, w2 consolidated)

- `θ(Q)=5.216754752740535`; `θ(Q²)=27.214530150240957`;
  `θ(G′)∈[20,27.214530150240957]` unsolved; θ=θ′=Delsarte LP;
  `θ(complement Q)=9.392812643580513`.
- **H3 route rigorously closed:** exact PSD upper certificates
  `ρ₂(Q)≤U1=4.0628815876049171`, `≤U2=4.0122175913084609`. With
  `α(Q²)≥21`, any H3 constant satisfies
  `C≥21/U2²=1.304518790972>θ(Q)/4=1.304188688185` and
  `Cρ₂(Q)≥21/U2=5.234013241329>θ(Q)`; hence `H3⇒F₂(Q)<θ(Q)` fails for
  every finite C. Universal finite H3 remains open; this does not prove
  `Θ(Q)<θ(Q)`.
- No new strict multiplicative upper<θ(Q); fractional Haemers
  `√21≤Θ(Q)≤H_f≤49/8=6.125`, no d/s<5.21675; `G_p` best explicit Q6.398402.
- Finite rates: α21→√21=4.582575695,lift1029 words rate3.1773805237,
  α(Q³)≥84,α(Q⁴)≥441,δ₂=0.2283533875; α22→√22=4.690415760,lift1078 words
  rate3.2021115724,α(Q³)≥88,α(Q⁴)≥484,δ₂=0.1916083108. One-way
  `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.

## Deliverables

Root: `PHASE7_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`. Members `members/c7-pod-l`, `c7-l-w1`…`c7-l-w5`:
README, submission, scripts, outputs. No binaries/pycache/scratch.

## Status

Phase 7 complete at lead deadline. **Open:** exact `α(Q²)∈{21,22}` (all
MILPs timeout at90-orbit cuts; no status2; no22-set); theta-tightness
(H3 route closed; fractional Haemers/θ(G′)/new functional); uniform defect.
No finite-only Θ claim; no false completion claim.
