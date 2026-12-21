# Pod L — PHASE 12 RESULTS: exact/certified α for m=4 quotient graphs (six Lovász-tight; five Schrijver-tight)

> **CORRECTION (Phase 13, P12-CORR-ALPHA108):** `alpha(C7^4)=108` is only a lower bound; authoritative record is `108 <= alpha(C7^4) <= 112` (Lean upper 114). Any upper `alpha(Q_H)<=15` derived from exact108 in this Phase-12 report is **RETRACTED**. Correct lift upper is 16. Phase 13 replaces intervals by direct MILP/B&B certificates without alpha(C7^4) input: alpha=15 exact for (1,1,1,3),(1,1,1,2); alpha=14 exact for (0,1,2,3),(1,1,2,2),(0,1,1,3); 14<=alpha<=15 for (0,1,1,2); no16-set.


**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-106` (`solve-p12-l`).
**Phase-12 dir:** `runs/phase12/pod_l_lower/`.
**Inputs:** `WILDCARD_IDEAS_2026-12-21.md`, phases 0–11 deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- Object: independent lines `H≤F7^4` (`H∩D4^×=∅`, `D4={0,±1}^4`);
  quotient Cayley graph `Q_H=Cay(F7^4/H,S_H)` on **343 vertices**
  (`S_H` image of `D4\{0}`), degrees62–80.
- **Classification:** 400 projective lines; **360 independent**; under
  `Aut(D4^×)=B4` (signed coordinate permutations, order384) they form
  **8 orbits** (sizes24,48,48,32,32,32,48,96).
- **Theta-tight counts corrected:** Lovász `θ(Q_H)=θ(C7)^4/7=17.307456172184565`
  for **SIX** orbits; Schrijver `θ′` tight for **FIVE**. The wildcard's
  "five" are the `θ′`-tight ones; w1's `theta_delsarte` values equal
  `θ′` (deg68: `θ′=17.180196<θ`; deg74: `θ′=15.367025`; deg62:
  `θ=11.006916`). The six Lovász-tight reps:
  `(0,1,1,2)` deg68, `(1,1,2,3)` deg80, `(0,1,2,3)` deg80, `(1,1,2,2)`
  deg76, `(1,1,1,3)` deg78, `(1,1,1,2)` deg72.
- **Exact/certified alpha:** **α=15 exact for three graphs**
  `(1,1,2,3)`, `(1,1,1,3)`, `(1,1,1,2)`; **14≤α≤15 for three graphs**
  `(0,1,2,3)`, `(1,1,2,2)`, `(0,1,1,2)`. No 16/17 exists.
- **Upper15 for every Q_H** (stronger than θ upper17.307): any independent
  m-set in Q_H lifts to a 7m-word code in C7^4 (union of cosets; H
  independent); retained exact **α(C7^4)=108** gives `7m≤108 ⇒ m≤15`.
  A 16-set would give112>108. Exact15 graphs follow from verified15-sets
  + this upper; w3 additionally has direct HiGHS MILP `kOptimal15` for
  `(1,1,2,3)`.
- **Lifts:** 15-sets → **105-word codes in C7^4**, rate
  `105^{1/4}=3.201085873`; 14-sets →98-word codes rate3.146346284; both
  below certified3.2588407547. No improvement to Θ lower.
- **Theta-tightness of Q_H:** open (`Θ(Q_H)=θ(Q_H)` unproved); finite α is
  a finite gap only. No finite-only Θ claim; corridor unchanged.
- **`Q_H²` not attempted** (no16/17 witness and no theta-rate signal; task
  says if feasible).

---

## 1. Exact/certified alpha table (six Lovász-tight quotient graphs)

| H | deg | θ Lovász | θ′ Schrijver | certified α | evidence |
|---|---:|---:|---:|---|---|
| (1,1,2,3) | 80 | 17.307456 | 17.307456 | **15 exact** | w3 HiGHS MILP `kOptimal`15, 78.3s; w1/w5 verified15-sets; upper15 lift |
| (1,1,1,3) | 78 | 17.307456 | 17.307456 | **15 exact** | w1 verified15-set (lead re-verified pairops vs w1 graph S,0 conflicts); upper15 lift |
| (1,1,1,2) | 72 | 17.307456 | 17.307456 | **15 exact** | w1 & w5 verified15-sets; w4 MILP incumbent15; upper15 lift |
| (0,1,2,3) | 80 | 17.307456 | 17.307456 | **14–15** | w1/w4/w5 verified14-sets; upper15 lift; no15 found |
| (1,1,2,2) | 76 | 17.307456 | 17.307456 | **14–15** | w1/w5 verified14-sets; upper15 lift; no15 found |
| (0,1,1,2) | 68 | 17.307456 | 17.180196 | **14–15** | w4 verified14-set (lead re-verified pairops vs own graph,0 conflicts); upper15 lift; no15 found |

Other two (not Lovász-tight): `(0,0,1,2)` deg62 `θ=11.006915699` (w4/w1
report α=10 exact; not central), `(0,1,1,3)` deg74 `θ=16.576864043`
(α not computed exhaustively; not theta-tight). w1 reported "five
theta-tight" from its `theta_delsarte`=Schrijver θ′; w2 independently
reconciled six Lovász-tight/five θ′-tight; lead recomputed Lovász θ via
calibrated abelian-Cayley LP (C5 √5, C7 θ).

---

## 2. Evidence/witnesses

- **w3:** `members/c7-l-w3/outputs/alpha_quotients.json` — HiGHS
  `HighsModelStatus.kOptimal`, incumbent=upper=15 for rep `(1,1,2,3)`,
  78.3s, explicit 15-point set.
- **w1:** line/quotient construction (`lines_quotients.py`,
  `quotient_graphs.py`, `qH_orbit0..7.json`); verified15 sets for orbit0
  (deg78), orbit1(deg80 rep1123), orbit6(deg72); verified14 for orbit2
  (deg80 rep0123), orbit4(deg76); lifts to105/98-word C7^4 codes verified
  (`verify_lifts.py`); α=10 exact for deg62 from w4.
- **w5:** `line_theta.json`, `m4_search.json`, verified15-sets for
  `(1,1,2,3)` and `(1,1,1,2)`, verified14 sets for other three; lifts.
- **w4:** independent MILP partial: deg68 verified14-set, deg80 rep0123
  verified14, deg72 incumbent15; deg62 `kOptimal` α10.
- **w2:** `qh4_orbits_theta.json` — six Lovász-tight vs five θ′-tight;
  affine Aut orders; degree/spectrum invariants; α≤17 from θ.
- **Lead:** independent enumeration 400/360 lines, B4 order384, 8 orbits
  (sizes24,48,48,32,32,32,48,96), theta LP check, re-verified w1 deg78
  set and w4 deg68 set on own graph.

---

## 3. Theta-tightness / asymptotic status

- Quotient `Q_H` theta-tightness `Θ(Q_H)=θ(Q_H)=17.307456` is OPEN.
- Conditional (one-way): if `Θ(Q_H)=θ(Q_H)` for an independent line H,
  lifting gives `α(C7^{4n})≥7^n α(Q_H^n)` ⇒ `Θ(C7)^4≥7Θ(Q_H)=θ(C7)^4`,
  hence `Θ(C7)=θ(C7)`. Finite `α(Q_H)=15` (or [14,15]) is only a finite
  gap, not asymptotic.
- Corridor unchanged: `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
- No finite-only Θ claim.

---

## 4. Claim ledger (Phase 12)

| # | claim | status | evidence |
|---|---|---|---|
| P12-1 | 400 lines,360 independent,8 B4-orbits (sizes24,48,48,32,32,32,48,96) | exact enumeration | lead `aut_d4_orbits.txt`; w1/w2/w5 |
| P12-2 | Lovász θ=17.307456 for SIX orbits; Schrijver θ′ tight for FIVE; θ values deg62 11.0069,deg68 17.307/θ′17.1802,deg74 16.5769/θ′15.3670 | exact LP (calibrated C5/C7) + reconciliation | lead/w2 `qh4_orbits_theta.json`; w1/w5 |
| P12-3 | α(Q_H)≤15 all quotient graphs via lift to C7^4 and retained exact α(C7^4)=108 | proved/exact known input | this report; w1/w5 |
| P12-4 | α=15 exact for (1,1,2,3) deg80, (1,1,1,3) deg78, (1,1,1,2) deg72 | exact (MILP kOptimal for first; verified15 sets+upper15 for all three) | w3 `alpha_quotients.json`; w1 `alpha_lower_type0/1/6`; w5 witnesses |
| P12-5 | 14≤α≤15 for (0,1,2,3) deg80, (1,1,2,2) deg76, (0,1,1,2) deg68 | certified bracket (verified14+upper15) | w1/w4/w5 witnesses; lead re-verified deg68/deg78 |
| P12-6 | lifts:15-set→105-word C7^4 rate3.201085873;14→98 words rate3.146346284; below3.2588407547 | exact finite lower | w1/w5 lifts |
| P12-7 | Theta(Q_H)=θ(Q_H) open; conditional ⇒Θ(C7)=θ; finite α not asymptotic; no finite-only Θ claim; corridor unchanged | open/conditional | this report |
| P12-8 | Q_H² not attempted | honest scope | this report |

---

## 5. Remaining blockers / next steps

1. Close α∈{14,15} for `(0,1,2,3)` deg80, `(1,1,2,2)` deg76, `(0,1,1,2)`
   deg68: find a 15-set or prove α≤14 by exact MILP/bitset B&B/CP/symmetry.
2. `Q_H²` (343² vertices) alpha/codes if a16/17-set or theta-rate signal.
3. Theta-tightness `Θ(Q_H)=θ(Q_H)` for the six Lovász-tight quotients;
   one-way implication to Θ(C7)=θ(C7); asymptotic all-n still open.
4. No finite-only Θ claim.

**Bottom line.** Phase 12 classified the eight independent-line quotient
types, corrected five θ′-tight vs **six Lovász-tight**, and certified:
**α=15 exact for three**, **14≤α≤15 for three**, α≤15 for all via
α(C7⁴)=108 lift. Theta-tightness remains open; no finite-only Θ claim.
