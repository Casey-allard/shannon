# P2-W16 — Round-2 refutation audit (co-homomorphism violations)

- **Agent:** `p2-w16` (Pod 2 `pod2_vrana`)
- **Workstream:** `refutation_audit` (post-redirect; PO-2 search stopped)
- **Directory:** `runs/round2/refutation_audit/contrib/p2-w16/` only
- **Files:** `script.py`, `output.json` (captured stdout), `submission.json`, `README.md`
- **Reproduce:** from this directory,
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`
  (deterministic, < 2 s; self-contained; no other agent's evaluator imported; Round-1 files untouched).
- **Status:** `computer-assisted (exact arithmetic)` (MS-QUAD) and `computer-assisted (exact arithmetic)` + strict written bound (W04); both frozen Round-1 candidates are **refuted as Vrana spectral points** by the co-homomorphism `P6 <= Kbar_3`. No new candidate, no gate rerun, no bound movement.

## Assignment

Verify for `P2-W22-MS-QUAD-47`:
`phi(P6) = 201/61 = phi(C7)` (equality, so `P6 <= C7` holds), and `phi(Kbar_3) = 3`
(strict violation only at `P6 <= Kbar_3`). Also verify for `P2-W04-CLOSEDWALK-FCC`:
`phi(P6) = 3.3737208639... > 3 = phi(Kbar_3)`.

## (A) `P2-W22-MS-QUAD-47`: exact rational verification

Definition: `phi(G) = 1/q(G)`, `q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x`.

**Exact support enumeration (`script.py`, all arithmetic in `fractions.Fraction`).** For a global
minimiser `x*` with support `S = {i : x*_i > 0}`, the KKT equations on the face `S` are
`M_S x = lambda 1`, `1^T x = 1` with `M = I + (4/7) A`. `script.py` enumerates every nonempty
subset `S` of each graph and solves this rational linear system exactly by Gaussian elimination.
All KKT matrices were nonsingular (`singular=0`, `inconsistent=0`), so every global minimum is
among the enumerated feasible stationary points.

| Graph | n | KKT supports (unique/singular) | exact `q(G)` | exact `phi(G)` |
|---|---:|---|---:|---:|
| `Kbar_2` | 2 | 3 / 0 | `1/2` | `2` |
| `Kbar_3` | 3 | 7 / 0 | `1/3` | `3` |
| `P3` | 3 | 7 / 0 | `1/2` | `2` |
| `C4` | 4 | 15 / 0 | `1/2` | `2` |
| `P6` | 6 | 63 / 0 | `61/201` | `201/61` |
| `C7` | 7 | 127 / 0 | `61/201` | `201/61` |

- Minimiser for both `P6` and `C7`: support `S={0,1,2,3,5}`,
  `x = (49,21,21,49,0,61)/201` (i.e. `[49/201, 7/67, 7/67, 49/201, 0, 61/201]`),
  exact value `x^T M x = 61/201`. Exact rational identities are asserted in `script.py`, and the
  value is recomputed directly from `x` and `M` as a cross-check.
- `Kbar_3`: `M = I`, so `q = min sum x_i^2 = 1/3` by Cauchy–Schwarz (uniform `x=(1/3,1/3,1/3)`),
  `phi(Kbar_3)=3` exactly.
- Therefore `phi(P6) = 201/61 = phi(C7) = 3.295081967213115...`: **`P6 <= C7` holds with equality**
  (margin `0`), and the other two gate-v7 co-hom checks hold with equality too
  (`phi(P3)=phi(C4)=phi(Kbar_2)=2`).
- **Strict violation:** `phi(P6) - phi(Kbar_3) = 201/61 - 3 = 18/61 = 0.29508196721311475 > 0`.
  This is the only failed one of the four co-hom checks: `gate0.monotonicity.P6_le_Kbar_3`.

**Explicit co-homomorphism `bar(P6) -> K3 = bar(Kbar_3)`** (verified edge-by-edge in `script.py`):
`0->0, 1->0, 2->1, 3->1, 4->2, 5->2`, i.e. colour classes `{0,1},{2,3},{4,5}`.
Each class is an edge of `P6` (hence independent in `bar(P6)`; all same-class pairs are non-edges
of `bar(P6)`). `bar(P6)` has 10 edges; all 10 images are pairs of distinct elements of `{0,1,2}`,
i.e. edges of `K3`. Hence `bar(P6) -> bar(Kbar_3)` is a graph homomorphism, so `P6 <= Kbar_3`
in co-homomorphism order. Vrana P4/co-homomorphism monotonicity would require
`phi(P6) <= phi(Kbar_3)`, contradicted by `201/61 > 3`. **MS-QUAD is not a Vrana spectral point;
the v7 gate failure is independently reproduced by exact rational arithmetic.**

## (B) `P2-W04-CLOSEDWALK-FCC`: `phi(P6) > 3 = phi(Kbar_3)`

Definition: `N=I+A`, `c_j(v)=((N)^j)_{vv}`, `w_v = c4(v)^3 c5(v)^(-2.23)`,
`C(G)=D_w QSTAB(G)^o ∩ STAB(G)^o`, `phi(G)=1/max_{b in C(G)} min_v b_v`.

- **Exact integer closed-walk counts** (`script.py` uses exact Python-integer matrix powers):
  - `P6`: `c4 = [9,18,19,19,18,9]`, `c5 = [21,46,51,51,46,21]`.
  - `Kbar_3`: `c4 = c5 = [1,1,1]`, hence `w_v=1`; `QSTAB(Kbar_3)^o = STAB(Kbar_3)^o = {b>=0: sum b <=1}`,
    so `max min b_v = 1/3` and **`phi_W04(Kbar_3) = 3` exactly**.
- **Clean-room corner LP for P6** (variables `lambda_e` for 5 edges, `s_v` for 6 vertices, `r`;
  constraints `sum lambda <=1`, `s_v <= sum_{e∋v} lambda_e`, `r <= w_v s_v`,
  `sum_{v in I} w_v s_v <=1` for the 5 maximal independent sets `{0,2,4},{0,2,5},{0,3,5},{1,3,5},{1,4}`;
  weights `w_v = c4_v^3 / c5_v^2.23` computed in 80-digit `Decimal`, then `float` for HiGHS):
  `r_opt = 0.29640863614328405`, **`phi_W04(P6) = 3.373720863910995`**, exact match to the frozen
  Round-1 value (`diff = 0.0`), with `lambda = [0.36117057,0,0.27765886,0,0.36117057]` and
  `w = [0.8206887895,1.1425298376,1.0675280867,1.0675280867,1.1425298376,0.8206887895]`.
- **Exact rational strict proof `phi_W04(P6) > 3`** (no floating-point reliance):
  `1/w_v = c5_v^{2.23}/c4_v^3 = c5_v^{223/100}/c4_v^3`.
  With `scale = 10^8`, for each distinct `c5_v` let `r_v = floor((c5_v^{223}·10^{800})^{1/100})`,
  verified exactly by `r_v^100 <= c5_v^223·10^800 < (r_v+1)^100`. Then
  `1/w_v >= (r_v/10^8)/c4_v^3`, and summing over the 6 vertices gives
  `L = 12122442939673831 / 2000084400000000 = 6.060965697084499... > 6`.
  Any `b = w·s ∈ C(P6)` has `s ∈ QSTAB(P6)^o`. Every clique of `P6` has size `<=2`, and
  `QSTAB(P6)^o` is the down-closure of `conv{1_C : C clique}`, hence `sum_v s_v <= 2`.
  If `min_v b_v >= r`, then `b_v = w_v s_v >= r` for all `v`, so
  `2 >= sum_v s_v >= r · sum_v 1/w_v >= r·L`, giving `r <= 2/L = 0.329980418955... < 1/3`.
  Therefore `phi_W04(P6) = 1/r* >= L/2 = 3.030482848542... > 3`.
  Combined with the LP reproduction, **`phi_W04(P6) = 3.373720863910995... > 3 = phi_W04(Kbar_3)`**,
  a strict co-homomorphism violation by margin `0.373720863910995`. (The same verified hom
  `bar(P6)->K3` witnesses `P6 <= Kbar_3`; hence W04 also fails `gate0.monotonicity.P6_le_Kbar3`.)
  For context the frozen W04 table also has `phi(P6)=3.37372 > 3.27860=phi(C7)`; the present audit
  independently reproduces the `P6 <= Kbar_3` violation only.

## Verdict / summary

| Object | Exact values verified here | Co-hom `P6 <= Kbar_3` | Verdict |
|---|---|---|---|
| `P2-W22-MS-QUAD-47` | `phi(P6)=phi(C7)=201/61`; `phi(Kbar_3)=3`; `phi(P3)=phi(C4)=phi(Kbar_2)=2` | **FAIL** `201/61 > 3` (margin `18/61 = 0.2950819672`) | refuted by exact rational KKT enumeration + explicit hom `bar(P6)->K3` |
| `P2-W04-CLOSEDWALK-FCC` | `phi(P6)=3.373720863910995` (LP, matches frozen); exact lower bound `> L/2 = 3.0304828485`; `phi(Kbar_3)=3` | **FAIL** (margin `0.3737208639`) | refuted; strict `>3` proved by exact rational/integer bounds |

No gate v7 rerun was performed (assignments p2-w03/p2-w17 cover that); the failed-check names
above follow from the exact ranks/values and the v7 schema. MS-QUAD fails only
`gate0.monotonicity.P6_le_Kbar3` among the four co-hom checks; W04 fails that check too (and the
root's v7 record reports its additional P3/C4/P6<=C7 failures).

**Provenance/hygiene.** All new files for this redirect live only in
`runs/round2/refutation_audit/contrib/p2-w16/`; Round-1 artifacts were read only and not modified;
no commits; no `__pycache__`. Pre-redirect PO-2 exploratory scratch generated before the 19:20
redirect remains untouched in `runs/round2/po2_msquad/contrib/p2-w16/` and is not a deliverable.
