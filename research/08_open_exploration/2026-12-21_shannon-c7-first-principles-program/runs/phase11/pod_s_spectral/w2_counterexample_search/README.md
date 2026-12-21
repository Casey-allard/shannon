# Phase 11 / Pod S / c7-s-w2 — Gibbs/t-space counterexample search

**Write scope:** this directory only (`runs/phase11/pod_s_spectral/w2_counterexample_search/`).
No git/installs/pycache/other-pod writes.

## Verdict

**No counterexample found** to `||p||_2^2 <= 7^{-2n/3}`, `H(p) >= (2/3)n ln7`, or the
weak entropy gap `H(p) >= (17/16)L_n` on `P_n` at u1.  Two new Phase-11 findings:
1. t-space LP (`t=theta^n p`, `W^{tensor n} t=1`) is fast with sparse W; 80 random n=3
   t-vertices have `H>=4.46765`, collision `<=.0137195` (target .0204082); the first
   n=4 t-vertex has `H=6.1359`, collision `.002577` (target .0055771). All pass.
2. The **Gibbs/CE bound can be negative at feasible t vertices**, although the true
   entropy and collision pass.  Hence the binary-Gibbs CE route cannot prove the floor;
   a negative CE RHS is not a counterexample to H/collision.

## t parametrization

`t=theta^n p`; `P_n` maps affinely to `Q_n={t>=0: W^{tensor n}t=1}` (then
`t_x<=1`, `sum t=theta^n` automatically).  `p` collision `=theta^{-2n}||t||^2`;
`H(p)=theta^{-n} sum_x(-t_x ln t_x)+n ln theta`.

## Gibbs/CE bound values (n=3 unless noted)

`M(p)=sum_x p_x h_bin(t_x) - n Lambda ln(1/u1)`; the Gibbs-coupling entropy inequality
is `H(p)-L_n >= M(p)` with `L_n=n ln theta`.

| point | H | collision | t_max | Lambda | M(p) |
|---|---|---|---|---|---|
| hyperplane p_H | 3.8918203 | 1/49=.0204082 | .745251 | .254749 | **+.1174559** |
| max-atom vertex (support125) | 4.5090215 | .0128224 | .99999999999998 | .335029 | **-.0111313** |
| random LP vertex | 4.5289082 | <=e^-H | .830260 | .360170 | **-.0421154** |
| n=1 p1 extreme | 1.5276378 | .2308510 | 1.0000000 | .234113 | **+.2429404** |

So CE fails (negative) at feasible u1 vertices (max-atom and generic random), even
though their H/collision satisfy the bounds.  At p_H it is positive .117456, matching
the brief.  CE positivity is therefore not a viable sufficient route on the full face.

## t-space search

| n | vertices | min H | max collision | H floor | collision target |
|---|---|---|---|---|---|
|3|80 random LP|4.4676531|.01371947|3.8918203|.02040816|
|4|1 random LP (first)|6.1359|.002577|5.1890937|.00557706|

All supports generic (125 at n=3, 625 at n=4); n=4 sparse-W t-space LP is feasible
(one solve ~18 s), only the first vertex was completed at wrap-up.  p_H (n=3) remains
the known equality point: H=ln49, collision=1/49.

## Files

- `scripts/01_ce_bound_test.py` — CE values on feasible vertices.
- `scripts/02_tspace_random.py` — random LP vertices in t-space Q_n.
- `outputs/01_ce_bound_test.json`, `outputs/02_tspace_random.json`.

No finite-only Theta(C7) claim; the missing proof remains a collision/entropy bound on
nonuniform extreme points of P_n, and CE cannot supply it (can be negative).
