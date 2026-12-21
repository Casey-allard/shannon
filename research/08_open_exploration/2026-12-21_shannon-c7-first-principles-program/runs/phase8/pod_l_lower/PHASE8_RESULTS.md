# Pod L — PHASE 8 RESULTS: histogram decomposition proves a=1,2,3 cases only; a=0 and a≥4 open; `21 ≤ α(Q²) ≤ 22`

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-90` (`solve-p8-l`).
**Phase-8 dir:** `runs/phase8/pod_l_lower/`.
**Inputs:** campaign `PHASE7_SYNTHESIS.md`, phases 5–7 deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
- **Rigorous finite interval unchanged:** **`21 ≤ α(Q²) ≤ 22`** (`α(G′)∈[20,21]`). **Exact `α(Q²)∈{21,22}` OPEN.**
- **No new orbit, no 22-set, no full exhaustion certificate.**
- **New Phase-8 result (lead, exact histogram decomposition):** writing
  `a=#rows with m_x=2` for size-22 row-fibre patterns, the known 90 orbits
  have `a∈{0:84, 1:3, 2:1, 3:2}` and none with `a≥4`. For `a=1,2,3`, fixing
  the doubled-row support `W` up to `Aut(Q)` and reducing to a 49-binary
  `u=[m≥1]` MILP, **all cases are HiGHS kInfeasible** (a=1:1 W rep,15 cuts;
  a=2:10 W reps; a=3:198 W reps, all infeasible, 10.8s). Hence **no unknown
  size-22 row-fibre orbit has a=1,2,3**.
- **Remaining open:** `a=0` (84 known binary orbits; 49-var binary MILP with
  10,142 sparse cuts timed out55s) and `a≥4` (0 known; max `|W|` with
  `|W∩C|≤2` is10 by MILP; fixed-histogram SA for a=4..11 found no feasible
  penalty0 pattern, bestP≥2, but no proof of infeasibility).
- **Theta-tightness/H3 open:** no new multiplicative upper<θ(Q); H3 route
  dead for all constants via Phase-6 exact PSD certificates; universal
  finite H3 open. No finite-only Θ claim.

---

## 1. New exact result: no unknown orbits with a=1,2,3

Let `m_x=|S_x|∈{0,1,2}` with `Σm=22`, maximal-clique constraints
`Σ_{x∈C}m_x≤4`. Let `W={x:m_x=2}` (`a=|W|`), `U={m≥1}`, `V=U\W` (size
`b=22-2a`). Then `m` is determined by `(W,U)` and for every maximal clique C:
`2|W∩C|+|V∩C|≤4`; in particular `|W∩C|≤2`.

Known90 orbit histogram: **a=0:84, a=1:3, a=2:1, a=3:2**; no known a≥4.

For `a≥1`, translate a doubled row to vertex0 and fix `W` up to
`Stab_Aut(Q)(0)` (order6). For each W-orbit representative, solve 49-binary
MILP (`u_i=1` on W, `Σu=22-a`, clique rows `Σ_{i∈C}u_i≤4-|W∩C|`, exact sparse
no-good cuts `Σ_{i∈S'}u_i≤|S'|-1` for all known same-a image supports with
w-support W):
- **a=1:** 1 W rep `{0}`, 15 cuts → `kInfeasible` (6.2s).
- **a=2:** 10 W reps, cuts0/6 → **all10 `kInfeasible`** (0.0–2.8s each).
- **a=3:** 198 W reps, cuts0/6 → **all198 `kInfeasible`** (10.8s total).
Files: `members/c7-pod-l/outputs/fixedW_a1.json`, `fixedW_a2.json`,
`fixedW_a3.json`, log `fixedW_a3.log`; script `p8_fixedW.py`.

Thus the only possible unknown orbits are **a=0 binary** or **a≥4**.

### Remaining cases

- **a=0:** 84 known binary orbits; `p8_binary.py`: 49 binary vars,1379
  clique rows, sum22,u0=1, cuts `u(S')≤21` for all u0=1 images of84 orbits
  (10,142 cuts). HiGHS **kTimeLimit at55s** (no x, no infeasibility). Open.
- **a≥4:** known0. `|W∩C|≤2` alone allows max |W|=10 (MILP,1.6s). Fixed-
  histogram SA (`sa_hist.cpp`) with swap moves preserving histogram for
  a=4..11 found no penalty0: bestP a4:2,a5:3,a6:3,a7:4,a9:5,a10:5 (a8
  poor mixing). No feasible pattern found; no infeasibility proof. Open.

---

## 2. Other Phase-8 searches (all negative)

- **Lead SA over all m:** `sa_m22.cpp`, unit transfers minimizing clique
  excess; >10.2M steps; zero-penalty states all in known raw90 images
  (18,744 checked); **0 new feasible patterns**.
- **w5:** escaped-pattern penalty SA 914 chains, 2,237,132 steps, best
  penalty0 only at known patterns, **0 new**; 5 MILP-sampled patterns all
  known and exhaustive lift-UNSAT; no22-set.
- **w3:** verified raw count of known90 = **23,912 distinct patterns**
  (294×73+147×16+98×1), all satisfy sum22/cliques; custom B&B prototypes
  (ternary and binary) did not finish (binary found12 solutions in first1e6
  nodes then no termination; ternary no first solution in timeout); no new
  pattern, no exhaustion proof.
- **w1:** long highspy solved on the 90-cut model; logs show kTimeLimit
  (180s, nodes3590, no primal); partial; no status2.
- **w4:** independent highspy/branch experiments; partial timeouts; no
  status2/new orbit (see its final files).
- **w2:** theta/H3 consolidation; no new strict multiplicative bound.

---

## 3. Theta-tightness / H3 context

- `θ(Q)=5.216754752740535`; `θ(Q²)=27.214530150240957`;
  `θ(G′)∈[20,27.214530150240957]` unsolved; θ=θ′=Delsarte LP;
  `θ(complement Q)=9.392812643580513`.
- **H3 route rigorously dead for every C** (Phase-6 exact PSD certificates
  `U1=4.0628815876049171`, `U2=4.0122175913084609`): with `α(Q²)≥21`,
  `C≥21/U2²=1.304518790972>θ(Q)/4` and
  `Cρ₂(Q)≥21/U2=5.234013241329>θ(Q)`. Universal finite H3 open; this does
  not prove `Θ(Q)<θ(Q)`.
- No new multiplicative upper<θ(Q); fractional Haemers
  `√21≤Θ(Q)≤H_f≤6.125`, no d/s<5.21675; G_p best explicit Q6.398402.
- Finite rates: α21→√21=4.582575695,lift1029 rate3.1773805237,α(Q³)≥84,
  α(Q⁴)≥441,δ₂=0.2283533875; α22→√22=4.690415760,lift1078 rate3.2021115724,
  α(Q³)≥88,α(Q⁴)≥484,δ₂=0.1916083108. One-way
  `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.

---

## 4. Claim ledger (Phase 8)

| # | claim | status | evidence |
|---|---|---|---|
| P8-1 | known90 histogram a=0:84,a=1:3,a=2:1,a=3:2; no known a≥4 | exact counts | lead `known_union_all.json` |
| P8-2 | a=1:1 W rep,15 cuts → kInfeasible | exact MILP | `fixedW_a1.json` |
| P8-3 | a=2:10 W reps all kInfeasible | exact MILP | `fixedW_a2.json` |
| P8-4 | a=3:198 W reps all kInfeasible | exact MILP (10.8s) | `fixedW_a3.json` |
| P8-5 | no unknown size-22 orbit with a=1,2,3 | follows P8-2..4 | this report |
| P8-6 | a=0:84 known binary orbits;49-var MILP with10142 cuts kTimeLimit55s | open/timeout | `binary_result.json` |
| P8-7 | a≥4: max|W|=10 with clique cap2; fixed-hist SA a4..11 no penalty0 | suggestive only | `sa_hist` outputs |
| P8-8 | lead SA >10.2M steps, w5 SA 914 chains: zero-penalty states all known,0 new | heuristic negative | sa logs; w5 |
| P8-9 | w3 raw count23912 exact valid; custom B&B did not finish | exact count; open B&B | w3 `known_raw_verification.json` |
| P8-10 | **21≤α(Q²)≤22 unchanged; exact open{21,22}; no22-set; no full proof α≤21** | open | this report |
| P8-11 | theta/H3: H3 route dead for all C via U1,U2; universal finite H3 open; no new multiplicative upper<θ(Q); θ(G′) unsolved; fractional Haemers bracket | rigorous/open | w2 |
| P8-12 | finite α21/22 rates/lifts; one-way conditional Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); converse not established | exact conditional/proved one-way | w1/w2 |

---

## 5. Remaining blockers / next steps

1. **a=0 binary case:** prove no unknown binary supports among84 known
   orbits, or find new support and test lift. Need stronger symmetry-breaking
   / cutting planes / custom exact search / different solver for49-binary
   MILP with10,142 cuts. If infeasible plus no a≥4 and known lifts UNSAT ⇒
   only90 orbits ⇒ `α(Q²)≤21` exact21; any SAT lift ⇒ verified22-set.
2. **a≥4:** prove infeasible (or find feasible pattern + lift). No known
   pattern; SA best penalty>0; clique cap2 alone allows up to10 doublings.
3. **Theta-tightness:** H3 route dead; fractional Haemers, θ(G′) SDP, new
   multiplicative functional, theta-rate family all open.
4. Uniform Fourier-defect gap.

**Bottom line.** Phase 8 proves **no unknown orbits with a=1,2,3**;
remaining cases a=0 binary (MILP timeout) and a≥4 (no feasible found,
unproved). Rigorous `21≤α(Q²)≤22`; exact open; no22-set; no proof α≤21;
theta-tightness open; no finite-only Θ claim.
