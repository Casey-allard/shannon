# c7-l-w5 — Phase 4: targeted search for 22/23-sets in Q² and all-n theta-tightness

Worker `c7-l-w5`, Pod L, Phase 4. Read `PHASE3_SYNTHESIS.md` and my phase-3
README/outputs. Wrote only under this member directory; no git, installs,
subagents; Python `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Target.** `Q = Q_H` (`H=<(1,2,3)>`; all eight GL(2,7)-isomorphic):
49 vertices, degree 26, `α(Q)=4`, `θ(Q)=θ(C7)^3/7=5.216754752740535`.
Global certified interval from Phase 3 (w1/Pod V): **`21 ≤ α(Q²) ≤ 23`**
(21 from w1's verified 21-set, 23 from Pod V row-fibre ILP; both team-verified,
not re-certified here). This worker found **no 22- or 23-set**; no `Θ(C7)` claim.

## 1. Row-fibre support analysis and targeted lifting

`scripts/rowfibre.py`, `scripts/support_lift.py`,
`outputs/rowfibre.json`, `outputs/rowfibre.log`, `outputs/support_lift.json`,
`outputs/support_orbit.txt`:

- Reproduced the maximal-clique row-fibre relaxation from first principles:
  Bron–Kerbosch enumerates **1379 maximal cliques** of Q (`49` size 8,
  `1330` size 7). The 49-variable integer program
  `max Σ m_x`, `Σ_{x∈C} m_x ≤ 4` for every maximal clique `C`, has optimum
  **23** (HiGHS optimal; LP relaxation `24.5`). This matches Pod V's upper
  bound and confirms the row-count data.
- **26 distinct optimal 0/1 row-count supports** `S0` of size 23 were
  enumerated (the first from the pure objective; the rest by random
  objectives/no-good cuts). **All 26 lie in one `Aut(Q)`-orbit of size 147**
  (Aut order 294 = translations 49 × GL stabilizer 6); hence they are
  equivalent for liftability under diagonal `Aut(Q)`-action on Q².
- For each support, `Q[S0]` has **128 edges**, max degree 12, degree
  sequence `(12^8, 11^10, 10^5)`, 204 triangles.
- Lifting a size-23 support `S0` to a 23-set `{(x,f(x))}` is equivalent to a
  graph homomorphism **`Q[S0] → complement(Q)`** (labels `f(x)∈Z7²`, edge
  constraint `f(x)−f(x') ∉ T=S_H∪{0}`, i.e. one of the 22 allowed
  differences).
- Targeted search over the 26 supports:
  * randomized min-conflicts (`0.25 s` per support) and forward-checking
    backtracking (`0.6 s` per support): **no homomorphism found** for any
    support → no 23-set found;
  * MILP for one support (1127 binary vars, 169,367 constraints, 339,815
    nonzeros): **did not finish** in 25 s solver / 70 s wall timeout
    (`outputs/support_hom_status.txt`); no certificate;
  * removing one vertex from each of the first 5 supports and min-conflicts
    on 69 trials (`0.12 s` each): no 22-set found.
- ILS seeded from w1's verified 21-set (`q2_21set.json`): exhaustive
  `(1→2)`-swap found none; 49,471 ILS iterations in 20 s found no 22-set
  (best remained 21).

**Result:** this worker found no 22/23-set; the global certified interval
remains **`21 ≤ α(Q²) ≤ 23`** (from w1/Pod V), not improved or refuted here.

## 2. All-n constructions / theta-tightness for Q

- Finite gap: `θ(Q²) = θ(Q)² = 27.214530150240957`, while the row-fibre upper
  bound gives `α(Q²) ≤ 23` (gap 4.2145). The finite theta bound is far from
  tight at n=2; no theta-rate family was found in phases 2–4.
- Product families are now **provably capped strictly below θ(Q)**:
  even if `α(Q²)=23` were attained, pure `Q²`-block products give rate
  `√23 = 4.795831523 < θ(Q)=5.216754753`; for `α(Q²)=22` rate `√22=4.690416`;
  the best product using the verified 21-set is `√21=4.582575695`.
  Products using `Q` alone have rate 4. No block-product family built from
  `α(Q)`/`α(Q²)` can approach `θ(Q)`.
- Homomorphism relations remain `C7³ ↠ Q` (coset lift,
  `Θ(Q)≤Θ(C7)³/7`) and `C7² ↠ Q` (`Θ(Q)≤Θ(C7)²`); conditional equality
  `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` still open. No new all-n construction approaching
  `θ(Q)` found.
- Structural non-tightness reason remains open: `Q` is not SRG/Paley/PDS, its
  row-fibre clique relaxation gives 23 vs `θ(Q)²=27.21`, and no
  Schrijver/Haemers/Delsarte gap below `θ(Q)` is known (phase-3 synthesis).
  The 21-set is non-product, so a theta-rate family (if one exists) must be
  genuinely higher-order than block products.

## 3. Claim ledger

| # | Claim | Status |
|---|---|---|
| 1 | 1379 maximal cliques; row-fibre ILP optimum 23, LP 24.5; 26 supports enumerated | computer-assisted exact (HiGHS) |
| 2 | All 26 supports lie in one Aut(Q)-orbit of size 147; Q[S0] has 128 edges, degree sequence (12^8,11^10,10^5), 204 triangles | exact computation |
| 3 | Lifting support equivalence to hom `Q[S0]→complement(Q)` | elementary reduction |
| 4 | No 23-set found (min-conflicts/backtracking on 26 supports; MILP timed out); no 22-set found from support removals or 20s ILS from 21-set | targeted heuristic limits |
| 5 | Global certified interval remains `21 ≤ α(Q²) ≤ 23` (w1/Pod V) | team-verified, unchanged |
| 6 | Product families capped at `√23=4.7958 < θ(Q)=5.21675` even if `α(Q²)=23` | proved conditional on finite bounds |

## 4. Files / reproduce

- `scripts/rowfibre.py` → `outputs/rowfibre.json`, `outputs/rowfibre*.log`
- `scripts/support_lift.py` → `outputs/support_lift.json`, `outputs/support_lift.log`
- `outputs/support_orbit.txt`, `outputs/support_hom_status.txt`
- `README.md`, `submission.json`

Run with the pinned Python command. No 22/23 witness exists in this directory
because none was found.
