# Phase 6 / W4 — independent rational/interval certificate for `rho2(Q) < 4.0987803`

**Worker:** `c7-pod-s/c7-s-w4` (task-80, tree-6be26c8968d658d3)
**Date:** 2026-12-21
**Write scope:** `runs/phase6/pod_s_spectral/w4_independent_cert/` only.
**Prior inputs read-only:** Phase-3 Q² 21-set; Phase-4 w1 Fourier-block SDP
reference; Phase-5 w4/w5 certificates.

## 0. Result

**Theorem (certified here).** The Lasserre-2 value of `Q=Q_H` satisfies

```
rho2(Q) <= U := 200610879565423044961 / 50000000000000000000
             = 4.012217591308461...   <   4.0987803.
```

This is proved by an explicit rational dual certificate for the 25-block
translation-Fourier Lasserre-2 SDP:

- dual matrices `Z_b = N_b / 100000 + (2/100000) I` with `N_b` integer symmetric
  (denominator `D=100000`, integer diagonal shift `2`);
- exact rational `LDL^T` over Q: all 25 blocks PSD, all 589 pivots positive
  (minimum pivot `6.666657862760902e-06`); full pivot sequences in
  `outputs/verification.json`;
- certified rational intervals for `cos(2πk/7), sin(2πk/7)` (denominator 10^15,
  from rational Machin π plus Taylor remainder bounds);
- dual objective interval `[200001/50000, 200001/50000] = 4.00002` and
  stationarity residual bound `S = 609879565423044961/50000000000000000000
  = 0.0121975913084609`;
- upper bound `U = 4.00002 + S = 200610879565423044961/50000000000000000000
  = 4.012217591308461`;
- margin to the required threshold `4.0987803` is `0.0865627087`.

**Consequence for H3.** With the independently verified 21-set in `Q²`
(`alpha(Q²)>=21`; all 210 pairs checked, 0 conflicts):

```
21 <= alpha(Q²) <= rho2(Q²) <= C rho2(Q)^2 <= (5/4) U²
   = 20.1223625000063...   < 21,
```

so **H3 with `C <= 5/4` is rigorously impossible**. More generally any
`C < theta(Q)/U = 1.3002173...` would give the conditional all-n separation
`F_2(Q) <= C rho2(Q) < theta(Q)`; in particular `C<=5/4` is ruled out with
large margin. H3 itself remains open; **no finite-only Theta(C7) bound is
claimed**.

## 1. Certificate construction (independent of w1)

The script `01_solve_round_cert.py` builds Q and the translation-scheme
Lasserre-2 SDP from scratch:

1. `Q=Cay(Z7²,S_H)`, `S_H=π({-1,0,1}³\{0})`; verified 49 vertices, 637 edges,
   26-regular.
2. Independent subsets of sizes 1..4 are enumerated directly; translation
   orbits give `1+11+28+15=55` moment variables (empty moment fixed to 1).
3. The 589×589 translation-invariant moment matrix is block-diagonalized by
   characters of Z7²: one 13×13 trivial block and 24 realified 24×24 blocks
   for conjugate character pairs. Block entries are stored as exact integer
   combinations of `cos(2πk/7)` and `sin(2πk/7)` (not floating coefficients),
   evaluated numerically only for the CVXPY/CLARABEL solve.
4. Primal: `max 49*x_single` subject to `R_b + Σ_v x_v C_{b,v} ⪰ 0`
   (`b=1..25`, `v=1..55`). CLARABEL returns 4.00000000154 (optimal).
5. Dual blocks are extracted, symmetrized, rounded to denominator `D=100000`
   (upper triangle rounded and mirrored to keep symmetry), and shifted by
   `2/D I` so that all blocks are positive definite. Exact rational LDL^T
   verifies positivity (no numerical eigen check is used for the certificate).

Certificate file: [rho2_dual_certificate.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/outputs/rho2_dual_certificate.json>)
(`38 KB`): `denominator_D=100000`, `diagonal_shift_integer=2`, block chars/dims,
all 25 integer numerator matrices `Z_numerators`, meta (55 orbit keys, single
variable index, 24 pair reps), residual intervals, dual objective interval and
the upper bound.

## 2. Rigorous interval evaluation and theorem proof

Let `x_v` be translation-orbit moments. Under the Lasserre-2 moment matrix,
`μ_∅=1` and PSD implies `0≤μ_S≤1` for every independent `|S|≤2` (from the
2×2 principal minor with `∅`), and for every independent `|U|≤4`, partitioning
`U=S⊔T` with `|S|,|T|≤2` gives `|μ_U|=|M_{S,T}|≤sqrt(μ_S μ_T)≤1`. Hence
`|x_v|≤1` for all variables.

For any rational symmetric `Z_b = N_b/D + shift/D I` with exact `Z_b⪰0`,
primal feasibility `G_b(x)=R_b+Σ_v x_v C_{b,v}⪰0` yields

```
c·x = -Σ_b <Z_b, Σ_v x_v C_{b,v}> + r·x
    = Σ_b <Z_b,R_b> - Σ_b <Z_b,G_b(x)> + r·x
    <= Σ_b <Z_b,R_b> + Σ_v |r_v|,
r_v = c_v + Σ_b <Z_b,C_{b,v}>.
```

`c_v=49` for the singleton variable, else 0. Every `R_b`/`C_{b,v}` entry is an
explicit integer combination of `cos(2πk/7), sin(2πk/7)`. Replacing these by
their certified rational intervals (`rigorous_trig.py`: rational Machin π and
alternating-series Taylor with remainder bounds, outward-rounded to denominator
10^15) gives exact Fraction intervals:

| quantity | exact rational / interval |
|---|---|
| dual objective `Σ_b⟨Z_b,R_b⟩` | `200001/50000 = 4.00002` |
| residual bound `Σ_v max|r_v|` | `609879565423044961/50000000000000000000 = 0.0121975913084609` |
| `rho2(Q)` upper `U` | `200610879565423044961/50000000000000000000 = 4.012217591308461` |
| target `< 4.0987803` | margin `0.0865627087` |

`Z_b` exact PSD: `02_independent_verify.py` rebuilds Q, orbits and blocks from
scratch (does not import `01`), checks symmetry of all integer matrices,
performs Fraction LDL^T (all pivots positive, 25 blocks/589 pivots), recomputes
all interval quantities, and confirms `U=4.012217591308461` matches the
certificate. Output: [verification.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/outputs/verification.json>).

## 3. Q² 21-set and H3 C≤5/4 theorem

- Independent reconstruction of Q; Phase-3 `q2_21set.json` points encode to
  exactly `indices_Q2`; 21 distinct vertices; all `210` pairs non-adjacent in
  `Q⊠Q`; 0 conflicts ⇒ `alpha(Q²)≥21`.
- Theorem statement (also in [theorem_and_calibration.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/outputs/theorem_and_calibration.json>)):

```
H3: rho2(G⊠H) <= C rho2(G)rho2(H) for all graphs G,H.
If C <= 5/4, then
 21 <= alpha(Q²) <= rho2(Q²) <= C rho2(Q)² <= (5/4) U²
    = 40244725000012669432668681210969027491521 /
      2000000000000000000000000000000000000000
    = 20.122362500006336 < 21,
contradiction.
```

Thus no universal H3 constant `C<=5/4` exists. Any H3 constant must satisfy
`C> (21/U²) = 1.304476...` (from our U), and any `C<theta(Q)/U=1.3002173...`
would imply the conditional all-n bound `F_2(Q)<theta(Q)`. H3 itself is open.

## 4. Calibration

- C5: exact `alpha(C5)=2` (HiGHS MILP status 0), prior exact `rho2(C5)=2`,
  `alpha(C5²)=5` ⇒ forced `C≥5/4=1.25`; theta(C5)=√5.
- G27: exact `alpha(G27)=6` (HiGHS status 0); theta SDP CLARABEL
  `9.00000009`; `rank(I-A)=7` (numeric) ⇒ prior `H_f≤7` quality gate.
- C7: no finite-level value is promoted; `theta(C7)=3.3176672073940954`,
  `theta(Q)=theta(C7)^3/7=5.216754752740535`. Only the H3 contradiction above
  is claimed; no all-n Theta(C7) or Theta(Q) bound.

## 5. Files and reproduction

Scripts:
[01_solve_round_cert.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/scripts/01_solve_round_cert.py>),
[02_independent_verify.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/scripts/02_independent_verify.py>),
[rigorous_trig.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/scripts/rigorous_trig.py>).

Outputs:
[rho2_dual_certificate.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/outputs/rho2_dual_certificate.json>),
[verification.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/outputs/verification.json>),
[theorem_and_calibration.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w4_independent_cert/outputs/theorem_and_calibration.json>).

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_solve_round_cert.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_independent_verify.py
```

All prior directories were read-only; no git, no package installs, no compiled
artifacts, no `__pycache__`.
