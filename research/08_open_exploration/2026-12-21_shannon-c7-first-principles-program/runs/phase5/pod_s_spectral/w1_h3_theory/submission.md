# Phase 5 submission — `c7-s-w1`: H3 for `rho_2`

**Target.** Decide/prove/refute H3:
```
rho_2(G boxtimes H) <= C * rho_2(G) * rho_2(H)      for all finite graphs G,H,
```
where `rho_2` is the level-2 Lasserre / degree-4 SOS independence bound
(Phase-1 definition: moment matrix indexed by independent subsets `|S|<=2`,
variables `mu_U` for independent `|U|<=4`, `mu_empty=1`, `M>=0`,
`rho_2(G)=max sum_v mu_{ {v} }`). Known from Phase 1: H2
(cohomomorphism monotonicity) proved; supermultiplicativity
`rho_2(G⊠H)>=rho_2(G)rho_2(H)` proved; H3 with `C=1` false
(`rho_2(C5^2)=5>2^2=4`), so `C>=5/4`.

**Verdict:** **H3 remains OPEN.** No finite-C proof and no unbounded-ratio
family was found. The Phase-4 conditional route with `C<=theta(Q)/4` is
independently verified to be **dead**. Best known lower bound is
`C >= 21/rho_2(Q)^2 >= 21/4.00657^2 = 1.308199 > theta(Q)/4 = 1.3041886882`
(and `>=21/16=1.3125` if `rho_2(Q)=4`).

---

## 1. Independent verification of the Q^2 / C lower bound (lead correction)

`scripts/02_verify_q2_and_c_lower.py` → `outputs/02_verify_q2_c_lower.json`.

- Rebuilt `Q_H` independently (via read-only `qlib.py`: 49 vertices, 637
  edges, 26-regular, connection set `S_H`).
- Loaded the recorded 21-point set `q2_21set.json` from Phase-3 pod_l and
  checked all `C(21,2)=210` pairs in `Q_H^2`: **0 conflicts**; the set is
  independent.
- Therefore `alpha(Q^2)>=21` and `rho_2(Q^2)>=alpha(Q^2)>=21`.
- Phase 4 proved numerically `4<=rho_2(Q)<=4.00657` (exact lower from
  `alpha(Q)=4`; rounded dual residual bound 4.00657). Hence any H3 constant
  must satisfy
  ```
  C >= rho_2(Q^2)/rho_2(Q)^2 >= 21/(4.00657)^2 = 1.308199036896...
    > theta(Q)/4 = 5.216754752740535/4 = 1.304188688185...
  ```
  and if `rho_2(Q)=4`, `C>=21/16=1.3125`.
- The Phase-4 conditional statement "if H3 holds with `C<theta(Q)/4` then
  `F_2(Q)<=4C<theta(Q)`" is therefore **vacuously impossible**: no such `C`
  exists. In particular `C=5/4` is excluded. (Phase-4's own observed ratio
  `1.25` was an artifact of not including Q^2's 21-set.)
- This does not refute H3 itself; it only kills the proposed small-C
  conditional application.

## 2. Theory: upper bounds, partial results, falsifier

### 2.1 Trivial upper via theta

For every graph, `rho_2(G)<=theta(G)` (level-2 SDP is a strengthening of level
1 = theta). Since theta is multiplicative under strong product,
```
rho_2(G⊠H) <= theta(G⊠H) = theta(G) theta(H).
```
Thus
```
R(G,H) := rho_2(G⊠H)/(rho_2(G)rho_2(H)) <= d(G) d(H),
d(G):=theta(G)/rho_2(G).
```
So a universal finite bound on `d` would prove H3. We do **not** have such a
bound: from Phase 1 (w2), complements of triangle-free Mycielski graphs
`H_k` have `rho_2=2=alpha` and `theta` growing through
`2.236 (n=5), 2.400 (n=11), 2.529 (n=23), 2.639 (n=47)`; `d` reaches `1.3195`
already. Whether `d` is unbounded is open; this upper-bound route alone gives
no constant.

### 2.2 Exact partial theorem: tight graphs have ratio 1

**Proposition.** If `theta(G)=rho_2(G)` and `theta(H)=rho_2(H)`, then
`rho_2(G⊠H)=rho_2(G)rho_2(H)` (so `R(G,H)=1`).

*Proof.* `rho_2(G⊠H)<=theta(G⊠H)=theta(G)theta(H)=rho_2(G)rho_2(H)` by §2.1;
the reverse inequality is Phase-1 supermultiplicativity. ∎

In particular, for any two **theta-tight** graphs (`theta=alpha`, e.g. perfect
graphs, Kneser graphs, C5^2 where `alpha=theta=5`) the ratio is exactly `1`.
This gives a large class where H3 holds with constant 1, but `Q_H`
(`rho_2=4<theta=5.2168`) and `C5` (`rho_2=2<theta=sqrt5`) are outside it.

### 2.3 Exact falsifier for H3

H3 with a finite constant is equivalent to
`C* := sup_{G,H} R(G,H) < infinity`. A refutation requires:
- a sequence of graphs `G_n` (or pairs `G_n,H_n`) with `R(G_n,H_n)` unbounded;
  for squares this is `rho_2(G_n^2)/rho_2(G_n)^2 -> infinity`;
- since `rho_2>=alpha` and `rho_2<=theta`, a sufficient lower-bound route is a
  sequence with explicit independent sets in `G_n^2` and upper bounds on
  `rho_2(G_n)` (e.g., `rho_2(G_n)=alpha(G_n)` with
  `alpha(G_n^2)/alpha(G_n)^2` unbounded).
No such sequence was found. A single pair `G,H` gives the lower bound
`C>=R(G,H)`; current maximum is `R(Q,Q)>=21/16` (or `21/4.00657^2`).

## 3. Systematic lower-bound search

### 3.1 All unlabeled graphs n<=6 (squares and pairs)

`scripts/01_square_census_n6.py` → `outputs/01_square_census_n6.json`.

- For all 207 unlabeled graphs `2<=n<=6`: exact `alpha(G)` (brute force) and
  exact `alpha(G⊠G)` by HiGHS MILP (status 0, gap 0; full list in JSON).
- Because `rho_2(G)=alpha(G)` for every graph with `n<=6` (Phase-1 exhaustive
  result, max gap `1.33e-7`), the ratio
  `alpha(G^2)/alpha(G)^2` is a genuine lower bound on
  `rho_2(G^2)/rho_2(G)^2`.
- Result: **max ratio = 1.25** (attained by C5 and three `n=6`, `alpha=2`
  graphs with `alpha(G^2)=5`); no graph has ratio `>1.3125`.
- All 1,326 unordered pairs of unlabeled graphs with `|V(G)|,|V(H)|<=5`:
  `max alpha(G⊠H)/(alpha(G)alpha(H))=1.25`; no pair `>1.3125`.
  (All these are exact alpha MILPs; pair N<=25.)

### 3.2 Named graph square lower bounds

Exploratory exact MILP run (same routine; recorded in
`outputs/summary.json`). For each graph `rho_2(G)=alpha(G)` was already known
(Phase 1/2/4 or w2 families), so `alpha(G^2)/alpha(G)^2` is a lower bound on
`R(G,G)`.

| graph | alpha | alpha(G^2) | ratio lower bound |
| :--- | ---: | ---: | ---: |
| C5 | 2 | 5 | 1.25 |
| C7 | 3 | 10 | 1.11111 |
| C9 | 4 | 18 | 1.125 |
| C10 | 5 | 25 | 1.0 |
| C11 | 5 | 27 | 1.08 |
| C12 | 6 | 36 | 1.0 |
| C7bar | 2 | 4 | 1.0 |
| C9bar | 2 | 4 | 1.0 |
| C10bar | 2 | 4 | 1.0 |
| C11bar | 2 | 4 | 1.0 |
| Petersen complement | 2 | 5 | 1.25 |
| Grötzsch complement | 2 | 5 | 1.25 |
| Mycielski complements M2,M3 | 2 | 5,5 | 1.25 |
| **Q_H** | 4 | **>=21** | **>=21/16=1.3125** (rigorous `21/4.00657^2=1.308199`) |

Also explored random triangle-free complements with `alpha=2` on n=8,10,12
(30 trials): `alpha(G^2)` was always `4` or `5` (never `>5`); no ratio above
1.25. No unbounded family found. `G27` square alpha was not computed (729
vertices; out of wrap budget); its ratio lower bound via product is `>=1`.

**Best lower bound on C:** `C>=21/rho_2(Q)^2` with `rho_2(Q)<=4.00657`,
i.e. `C>=1.308199` (`1.3125` if `rho_2(Q)=4`). This exceeds `5/4` and
`theta(Q)/4=1.3041887`.

## 4. Calibration and honest status

| item | value/status |
| :--- | :--- |
| C5 `rho_2` / `theta` / `alpha` | 2 / sqrt5 / 2 |
| `rho_2(C5^2)` exact | 5; ratio `5/4=1.25` |
| G27 `alpha` / `rho_2` / `theta` / `H_f` upper | 6 / 6 / 9 / 7 |
| Q_H `rho_2` bracket | `[4, 4.00657]` (Phase 4) |
| Q_H^2 21-set | verified, 0 conflicts |
| C lower from Q_H | `>=1.308199` (`>=1.3125` if rho2(Q)=4) |
| theta(Q)/4 | `1.3041886882` |
| max square ratio n<=6 / pairs n<=5 | 1.25 / 1.25 |
| general finite C | **not proved** |
| unbounded-ratio family | **not found** |
| H3 status | **OPEN** |

**Files.** `scripts/01_square_census_n6.py`,
`scripts/02_verify_q2_and_c_lower.py`, `scripts/03_make_summary.py`;
`outputs/01_square_census_n6.json`, `02_verify_q2_c_lower.json`,
`summary.json`; `README.md`, `submission.md`.

No files outside the write scope were modified; no git, no package installs,
no compiled artifacts, no `__pycache__`. No finite-level C7 claim is made.
