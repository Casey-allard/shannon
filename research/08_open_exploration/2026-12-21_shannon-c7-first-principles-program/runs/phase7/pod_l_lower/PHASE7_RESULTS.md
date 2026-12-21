# Pod L — PHASE 7 RESULTS: size-22 orbit enumeration stalls at 90; all MILPs time out; `21 ≤ α(Q²) ≤ 22` unchanged

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-86` (`solve-p7-l`).
**Phase-7 dir:** `runs/phase7/pod_l_lower/`.
**Inputs:** campaign `PHASE6_SYNTHESIS.md`; phases 5–6 deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
- **Rigorous finite interval unchanged:** **`21 ≤ α(Q²) ≤ 22`**
  (`α(G′)∈[20,21]`). **Exact `α(Q²)∈{21,22}` is OPEN.**
- **No 22-set found; NO proof of `α(Q²)≤21`.** Canonical union of ALL
  accessible phase5/6 orbits = **90 distinct `Aut(Q)`-orbits** of size-22
  row-fibre patterns (orbit sizes 294×73,147×16,98×1). **No new orbit was
  found in Phase 7.**
- **All MILP attempts ended in timeouts/stops, never HiGHS status2
  Infeasible.** After cutting all 90 known orbits, the model (98 binary
  vars, 10,691 cuts) did not yield a new feasible orbit nor an infeasibility
  certificate within any run. LP relaxation with all90 cuts =
  **24.1538461538** (w1; not decisive). Therefore the enumeration remains
  **incomplete**; `α≤21` is **not proved**.
- **Theta-tightness/H3:** no new multiplicative upper bound below
  `θ(Q)=5.216754752740535`. **H3 route rigorously dead** for every constant
  using exact Phase-6 PSD certificates `U1=4.0628815876049171`,
  `U2=4.0122175913084609` and `α(Q²)≥21` (see §3). Universal finite H3
  remains open. No finite-only Θ claim.

---

## 1. Canonical orbit count: 90 distinct orbits

Lead recomputed the canonical union of ALL accessible sources from phases
5–6 (`members/c7-pod-l/outputs/known_union_all.json`):
- phase5 w3 67 orbits; phase5 w1 44; phase6 w3 partial 76; phase6 w1 new
  11; phase6 w4 new 6; phase6 lead discovered patterns; w5 extra/orbits;
- canonical distinct count = **90** (orbit sizes 294×73, 147×16, 98×1;
  23,912 raw images), matching w4's `known_orbits90`.

All 90 known orbits have been lift-tested UNSAT (prior phases; w3 Phase7
independently retested all 90, max153 nodes, no limit hit; w5 tested171
feasible patterns all UNSAT). No 22-set witness exists.

---

## 2. Phase-7 enumeration attempts — all timeouts, no new orbit

### Lead

- Built highspy MILP with 98 binary vars (`u=[m≥1]`, `w=[m≥2]`, `w≤u`,
  `m=u+w`), 1379 maximal-clique rows ≤4, sum22, u0=1, exact-assignment cuts
  for all `u0=1` images of the 90 orbits (10,691 cuts). Random-objective
  trials (20s each) returned **kTimeLimit** with no incumbent; no new orbit.
- **Symmetry-broken model** (`scripts/p7_sym.py`): added full
  `Stab_Aut(Q)(0)` lex-leader constraints (stabilizer order6; 5 nonidentity
  elements; 245 E binaries +245 d continuous; total588 vars). Verified all
  90 known orbits admit an `m0≥1` lex-valid image (90/90). Run timed out at
  the 100s test cap (`kTimeLimit`/killed); no solution, no status2.
  `outputs/p7_sym_run.txt`.
- Random-objective **49-integer-variable MILP sampling without cuts**
  (`scripts/p7_enum` sampling inline): 87 trials, 30 feasible solutions in
  75s → **0 new orbits** beyond 90 (suggestive only).
- Raw random greedy sampler (`sample_m22.cpp`) and MCMC single-unit
  transfer walk (`mcmc_m22.cpp`: 0 accepted moves from known patterns; all
  known patterns locally maximal under unit transfers) found no new orbit.
- C++ raw DFS prototypes not finished; not used. All binaries deleted.

### Workers

- **w1:** loaded90, built10,646 cuts; random-objective and zero-objective
  trials all **HiGHS status13 kTimeLimit** with `res.x is None`; **LP
  relaxation with all90 cuts = 24.1538461538** (fast optimal, not decisive);
  raw DFS >34.6M nodes no solution; no new orbit. Files under
  `members/c7-l-w1/outputs/{lp_with_cuts.*,state_p7.json,log_p7.txt}`.
- **w3:** loaded90, all90 lifts independently UNSAT (max153 nodes); built
  10,691 cuts; zero-objective30/600s and random-objective all timeouts/no
  primal; scipy random/int status1 time limit; `completed:false`; never
  status2; no new orbit. `members/c7-l-w3/outputs/phase7_final.json`.
- **w4:** independent highspy seeded90 (rows12,120, cuts10,691); random
  25s and zero-objective180.9s **kTimeLimit** no incumbent; 600s restarted
  killed at deadline; completed=false; no new orbit; audited siblings; no
  false claim. `members/c7-l-w4/outputs/phase7_enum_final.json`.
- **w5:** collected **171 unique feasible size-22 patterns** (90 canonical +
  extra w1 samples +20 fresh random patterns); exhaustive AC-3+MRV lift
  CSP **all UNSAT** (335,601 nodes, max45,497,23.7s; no node cap). This is
  exhaustive for the171 collected patterns, **not** orbit coverage; no
  22-set. `members/c7-l-w5/outputs/p7_csp.json`.
- **w2:** theta/H3 consolidation (below); no new strict multiplicative
  bound; no new finite-only Θ claim.

### Why still open

The 90-orbit cut model is either infeasible (would prove `α≤21` once
HiGHS returns status2) or has further orbits not found by our heuristics.
HiGHS could not decide it: random objective no incumbent; zero-objective
timeouts; LP relaxation value24.154>22 gives no pruning. Hence **no exact
value**; rigorous interval stays `[21,22]`; no proof of21.

---

## 3. Theta-tightness / H3 context (corrected; Phase-6 synthesis)

- `θ(Q)=θ(C7)³/7=5.216754752740535`; `θ(Q²)=27.214530150240957`;
  `θ(G′)∈[20,27.214530150240957]` unsolved (27-block SDP); θ=θ′=Delsarte LP;
  `θ(complement Q)=9.392812643580513` (product49).
- `G_p` best explicit Q value 6.398402>θ(Q); fractional Haemers
  `√21≤Θ(Q)≤H_f(Q;F)≤49/8=6.125`; no `(s,d)` presentation with
  `d/s<5.21675` found. **No new strict multiplicative functional below θ(Q).**
- **H3 route rigorously closed** (Phase-6 exact rational/interval PSD
  certificates): `ρ₂(Q)≤U1=4.0628815876049171` and `≤U2=4.0122175913084609`.
  With `α(Q²)≥21`, any H3 constant satisfies
  `C ≥ 21/U2² = 1.304518790972 > θ(Q)/4 = 1.304188688185`
  (and `21/U1²=1.272187 > 5/4`). Stronger:
  `C·ρ₂(Q) ≥ 21/U2 = 5.234013241329 > θ(Q)=5.216754752741`. Hence
  `H3 ⇒ F₂(Q)<θ(Q)` is dead **for every finite C**, not just `C≤5/4`.
  Universal finite H3 remains open; H3 alone cannot refute Q theta-tightness.
- **Finite rates:** if `α=21`: `α(G′)=20`, `Θ(Q)≥√21=4.582575695`, lift
  1029 words in `C7⁶` rate3.1773805237, `α(Q³)≥84`, `α(Q⁴)≥441`,
  `δ₂=0.2283533875`. If `α=22`: `α(G′)=21`, `Θ(Q)≥√22=4.690415760`, lift
  1078 words rate3.2021115724, `α(Q³)≥88`, `α(Q⁴)≥484`,
  `δ₂=0.1916083108`; then `θ(G′)≥21`, so a proof `θ(G′)<21` settles21.
  All finite only.
- **One-way conditional only:** `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` via
  `Θ(C7)≥(7Θ(Q))^{1/3}`; contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse
  NOT established.

---

## 4. Claim ledger (Phase 7)

| # | claim | status | evidence |
|---|---|---|---|
| P7-1 | canonical union all accessible phase5/6 sources = exactly90 distinct size-22 orbits (294×73,147×16,98×1) | exact canonicalization | lead `known_union_all.json`; w1/w3/w4 |
| P7-2 | all90 known lifts UNSAT independently confirmed (w3 max153 nodes; w4/w5) | exact verified for known90 | w3 `phase7_final.json`; w5 `p7_csp.json` |
| P7-3 | w1 LP relaxation with all90 cuts =24.1538461538; not decisive | exact LP value | w1 `lp_with_cuts.*` |
| P7-4 | all phase7 MILP attempts (w1,w3,w4,lead; random and zero objective) ended in kTimeLimit/stop; **never status2 Infeasible**; no new orbit; no22-set | honest negative/timeouts | w1/w3/w4/lead logs |
| P7-5 | lead symmetry-broken Stab0 lex-leader model valid (90/90 orbits have lex-valid image),588 vars,10,691 cuts; timed out at100s; no certificate | timeout | lead `p7_sym_run.txt` |
| P7-6 | lead random 49-var sampling:87 trials,30 feasible,0 new orbits (suggestive only); raw greedy/MCMC no new orbits | heuristic negative | lead outputs |
| P7-7 | w5:171 unique feasible patterns, exhaustive lift CSP all UNSAT (335,601 nodes,max45,497,23.7s); not orbit coverage | partial exhaustive | w5 `p7_csp.json` |
| P7-8 | **rigorous 21≤α(Q²)≤22 unchanged; exact open {21,22}; no22-set; no proof α≤21** | honest open | this report |
| P7-9 | H3 route dead for every constant using U1,U2 and α≥21; universal finite H3 open; no new multiplicative upper<θ(Q); θ(G′) unsolved; fractional Haemers bracket √21..6.125 | rigorous closure/open | w2 `phase7_summary.json`; Phase6 synthesis |
| P7-10 | finite α=21/22 rates/lifts; one-way conditional Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); converse not established | exact conditional/proved one-way | w2/w1 |

---

## 5. Remaining blockers / next steps

1. **Decide `α(Q²)∈{21,22}`:** after90 orbit cuts the MILP is hard; need a
   stronger exact method (better symmetry-breaking/cutting planes, different
   solver, custom exact search, or a new feasible orbit/22-set). If
   infeasible status2 with all known lifts UNSAT ⇒ `α≤21` exact21; any SAT
   lift ⇒ verified22-set ⇒ exact22. Currently incomplete; no proof21.
2. **Theta-tightness:** H3 route closed; fractional Haemers / `θ(G′)` SDP /
   new multiplicative functional remain open; theta-rate family absent.
3. **Uniform Fourier-defect gap** analytic obligation.

**Bottom line.** Phase 7 canonicalized all accessible orbits to90, confirmed
all known lifts UNSAT, and exhausted its MILP/timeout budget without new
orbits or an infeasibility certificate. Rigorous interval stays
**`21≤α(Q²)≤22`**; exact open; no22-set; no proof21. H3 route closed; theta-
tightness open; no finite-only Θ claim.
