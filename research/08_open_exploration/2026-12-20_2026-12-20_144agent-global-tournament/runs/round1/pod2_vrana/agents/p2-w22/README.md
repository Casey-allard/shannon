# p2-w22 — lagrangian subteam (fractional Motzkin–Straus / complement-Lagrangian functionals)

Pod `pod2_vrana`, subteam `lagrangian`, agent `p2-w22`. Everything here was run with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`.

## What is proved (written proof)

1. **Quadratic tilt family.** For `G=(V,E)` and `t>0` define
   `M_t(G)=I+t A_G`, `q_t(G)=min_{x in Delta(V)} x^T M_t(G) x`, and
   `phi_t(G)=1/q_t(G)`. Because a maximum independent set `I` with `x=1_I/|I|`
   gives `A_G x=0` and `x^T M_t x=1/alpha(G)`, we get `q_t(G) <= 1/alpha(G)`,
   hence **`phi_t(G) >= alpha(G)` for every graph and every `t>0`**.
   Equivalently
   `phi_t(G)=max_{x>=0}[2 1^T x - x^T(I+(1/tau)A_G)x]` with `tau=1/t`,
   which is exactly the convex-quadratic stability number `upsilon_G(tau)` of
   Cardoso, arXiv:1811.05516. At `t=1` it equals `alpha`; at `t->0` it tends to
   `n`; for regular `G`, `upsilon_G(-1/lambda_min)` is the Hoffman/theta value.
   Our chosen `t=4/7` gives `tau=7/4 < -lambda_min(C7)=1.801938`, i.e. the
   **non-convex regime** of the quadratic program.
2. **Exact KKT values at `t=4/7`** on the 14-graph v6 gate suite:
   - `C5 = 5/(1+2t) = 7/3` (uniform support, `= 2.3333333333333335`);
   - `C7 = (5-t-t^2)/(1+t-t^2) = 201/61` (5-vertex KKT support
     `{0,±2,±3}`; weights `a=(1+t-t^2)/(5-t-t^2)`, `b=1/(5-t-t^2)`,
     `c=(1-t)/(5-t-t^2)`; at `t=4/7`: `(61,49,21,21,49)/201`);
   - `Cbar7 = 2(2-t)/(1+t-t^2) = 140/61` (induced `P4` support; weights
     `1/(2(2-t))` endpoints, `(1-t)/(2(2-t))` interior);
   - product KKT supports (checked by solving `M_S y=1`, `y>0`):
     `C5_sq`: `56/11`, `C7_sq`: `7182/671`, `C7_x_Cbar7`: `4956/671`;
   - `Kbar_2=2, Kbar_3=3, Kbar_4=4, P3=2, C4=2, P6=201/61, C9=262/61, Pet=4`.
   Every value is rational with small denominator and was independently matched
   by vectorised multi-start projected-gradient minimisation to `<= 1.8e-15`.
3. **Feasible `t` window.** Single-graph gates force
   `t > t0 = 1/(2 cos(pi/7)) = 0.5549581320873712` (where `phi_t(C7)=vartheta(C7)`),
   `t <= (sqrt5-1)/2 = 0.6180339887` (Gate 2), and Gate 0 forces
   `t <= t_hi = 0.599379413307067` (where `phi_t(C7)=3.258840066218353`).
   `t=4/7=0.5714285714` is strictly in this window and is **not** a rounding
   false positive: `C7` sits `0.0225852402` below `vartheta(C7)` and
   `0.0362419010` above the certified Lean lower bound.
4. **Log-convex envelopes.** For
   `phi_w = alpha^{w_a} omega^{w_w} chi_f^{w_c} chibar_f^{w_d}` on `Kbar_m`
   one has `alpha=m, omega=1, chi_f=1, chibar_f=m`, so `phi_w(Kbar_m)=m^{w_a+w_d}`.
   Validity for `m=2,3,4` forces `w_a+w_d>=1`, hence (with nonnegative weights
   summing to 1) `w_w=w_c=0` and `w_a+w_d=1`. The only surviving family is
   `phi_t=alpha^t chibar_f^{1-t}`. Single-graph gates give
   `t in (0.34707, 0.5]`, but on `C5^2` the exact ratio is `(5/4)^t>1` for
   every `t>0` (and on `C7 x Cbar7` it is `(7/6)^t>1`), so **no constant-weight
   log-convex envelope of `alpha,omega,chi_f,chibar_f` passes all gates**.
   A step-1/20 grid over 1771 weight vectors confirms: 3 pass all single-graph
   checks, 0 pass the product inequalities. Adding `n` does not help:
   `n^b chibar_f^{1-b}` has `C7=(7/2)2^b >= 7/2 > vartheta`.
5. **Generalized clique-monomial Lagrangians.** For
   `F_lambda(G)=max_{x in Delta}[(3/7)x^T A_G x + x^T A_barG x + 2 lambda T_G(x)]`
   (`T_G=sum over triangles of G x_i x_j x_k`, `phi_lambda=1/(1-F_lambda)`),
   the triangle sum is `0` at the `lambda=0` maximisers on all four
   triangle-containing gate graphs (`Cbar7`: 7 triangles, `C5_sq`: 100,
   `C7_sq`: 196, `C7_x_Cbar7`: 735). Thus `lambda in {0.02,0.05,0.1}` leaves
   all 14 values unchanged to 12 digits; at `lambda=0.2` only `C5_sq` moves
   slightly (`56/11 -> 5.095822`, worse for the product margin). If triangle
   monomials are applied only to the complement, `C5` and `Cbar7` stay at
   `alpha=2` because their complements are triangle-free; Gate 2 and Gate 3
   fail immediately. No new candidate emerges from clique monomials.

## Shared gate result (GATE_VERSION 2026-12-20-v6)

**Provisional survivor:** `candidates/P2-W22-MS-QUAD-47/` — **PASSES all v6
checks**, `gate_result.json` v6 with `passed: true`, runtime ~2.2 s.

| key | exact | float |
|---|---|---|
| Kbar_2/3/4 | 2,3,4 | 2,3,4 |
| P3, C4, Pet | 2, 2, 4 | 2,2,4 |
| P6, C7 | 201/61 | 3.295081967213115 |
| C9 | 262/61 | 4.295081967213115 |
| C5 | 7/3 | 2.3333333333333335 |
| Cbar7 | 140/61 | 2.295081967213115 |
| C5_sq | 56/11 | 5.090909090909091 |
| C7_sq | 7182/671 | 10.703427719821162 |
| C7_x_Cbar7 | 4956/671 | 7.385991058122205 |

Margins: Gate 0 (`C5_sq-5=9/11`, `C7-L=+0.0362419`, `C7_sq-10=0.703428`,
`C7_x_Cbar7-7=0.385991`, `P3=0`, `C4=0`, `P6-3=0.295082`, `C9-4=0.295082`,
`Pet=0`); monotonicity `Cbar7<=C5` margin `15/61=0.245902`, `C5<=C7` margin
`134/61=2.196721`; products: `C5_sq` margin `35/99=0.353535`,
`C7_sq` margin `6309/40931=0.154137`, `C7_x_Cbar7` margin
`7224/40931=0.176492`; Gate 2 `7/3-sqrt5=0.0972654`; Gate 3 `C7` margin
`0.0225852`, `Cbar7` margin `0.1851657`; complement duality
`28140/3721-7=2093/3721=0.562483`.

**Status: numerical/provisional (not proved).** Global submultiplicativity of
`phi_t` is **not proved**. Empirical stress tests at `t=4/7` found **no**
failure among 129 structured pairs (`explore7.py`), 160 random pairs
(`explore9.py`), or 465 pairs of non-convex-QP random graphs (`explore12.py`);
no failure was found at `t=0.6` among 160 random pairs either. Since the
functional equals `upsilon_G(tau)` (arXiv:1811.05516) and that survey contains
no strong-product/multiplicativity theorem, the strongest honest statement is:
**passing gate v6 candidate whose finite-graph submultiplicativity is open and
must be adversarially audited.** (Note `upsilon_G(tau)` is monotone under
induced subgraphs, additive on disjoint unions, and normalized; only
multiplicativity is unproved.)

Closest closed buckets: **1** (fractional clique cover / nonnegative packing),
**3** (PSD/Hilbert theta), **9** (Motzkin–Straus / Fourier saddle), **21/4**
(simplex/quadratic forms). The candidate breaks the closed assumptions by
being a non-conic, non-SDP **non-convex-regime** quadratic minimum over the
simplex mixing vertex-square mass with an asymmetric edge tilt
`t=4/7`; it is not the Bucket-9 Fourier `N(e)^{tensor d}` saddle, not a
fixed-level Lasserre/Terwilliger SDP, and not a fractional cover LP.

## Kills retained (all in `candidates/`, all `gate_result.json` v6)

| candidate | exact failure / smallest witness |
|---|---|
| `P2-W22-MS-QUAD-060` | KILLED Gate0: `C7=101/31=3.258064516 < 3.258840066218353` (deficit `0.00077555`); still passes Gate2/3/duality and all 3 finite products |
| `P2-W22-MS-PURE-OMEGA` | KILLED: `omega(Kbar_2)=1<2=alpha` (validity), also Gate2 `C5=2<sqrt5`, duality `6<7`, Gate0 `P6=2<3` |
| `P2-W22-MS-PURE-ALPHA` | KILLED: `alpha(C5_sq)=5 > 4=alpha(C5)^2` (excess 1), plus Gate2 `C5=2<sqrt5`, `C7=3<L`, `Cbar7=2<2.1099`, duality `6<7` |
| `P2-W22-LOGLIN-ALPHA-CHIBAR-04` | KILLED Gate1 at `C5_sq`: `5.716 > 5.228` (excess 0.487); also `C7_sq` and `C7_x_Cbar7` excess; passes single-graph gates |
| `P2-W22-LOGLIN-ALPHA-CHI-04` | KILLED validity at `Kbar_2`: `2^{2/5}=1.3195<2` |
| `P2-W22-LOGLIN-N-CHIBAR-05` | KILLED Gate3: `C7=sqrt(49/2)=4.94975>3.31767` (excess 1.63208); also monotonicity `Cbar7=4.0415>3.5355=C5` |
| `P2-W22-FRAC-COVER-CHIBAR` | KILLED Gate3: `chibar_f(C7)=7/2=3.5>3.317667` (excess 0.182333); duplicate of Bucket 1 fractional clique cover |

## Files

- `script.py`, `output.json` — full exact table, tilt analysis, log-convex grid,
  triangle-monomial scan, kill ledger (`script.py > output.json`, ~3.7 s).
- `submission.json` — machine-readable summary.
- `candidates/<ID>/{manifest.json,evaluate.py,output.json,gate_result.json}` —
  self-contained 14-key v6 evaluators and shared-gate records.
- Supporting exploration logs/scripts: `explore1.py`–`explore12.py`,
  `explore7.log`, `explore9.log`, `explore9_06.log`, `explore11.log`,
  `explore12.log`, `compute_tables.py`, `invariants_table.json`.
- No `__pycache__`, no protected files touched, nothing outside this directory
  written.

## Prior art consulted

`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
(Buckets 1–28); curvature-asymmetry campaign `README.md` and
`notes/theory_combinatorial.md`/`notes/theory_audit.md` (fractional clique
cover `chi_bar_f(C7)=3.5`, log-convex mixtures of spectral points, C5²
calibration trap); `runs/round1/pod2_vrana/shared/graphlib.py`; and
D. M. Cardoso, *A survey on graphs with convex quadratic stability number*,
[arXiv:1811.05516](https://arxiv.org/abs/1811.05516) (identity
`upsilon_G(tau)=max_{x>=0}[2 e^T x - x^T(I+(1/tau)A_G)x]`, validity
`alpha <= upsilon_G(tau)`, monotonicity in `tau`, Hoffman/theta at
`tau=-lambda_min`). The survey contains no strong-product multiplicativity
result; that question is the live provisional point.
