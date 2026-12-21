# p6_w12 — Duplicate/Kill Detector: Buckets 6–10

**Pod:** `pod6_redteam`  
**Scope:** Deterministic duplicate/kill detector and live mathematical obstruction verifiers for closed Buckets 6–10 (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`, lines 25–29), plus global auto-rejected family checks (`exclusion_buckets.json`).  
**Candidate status:** Not a $\Theta(C_7)$ bound candidate (`is_candidate: false`, `gate_passed: false`).

## Files
- [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w12/script.py) — live Bucket 6–10 kill-probes, deterministic text/numeric-fingerprint classifier (`--scan <file.json>`), and 30-case control suite.
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w12/output.json) — captured results (`overall_passed: true`, 5/5 probes, 30/30 controls, `1.792s`).
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w12/submission.json) — tournament artifact manifest.

## Usage
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --scan <submission_or_list.json>
```

## Exact / Verified Obstruction Evidence (from `output.json`)

### Exact / Algebraic Verifications
- **Bucket 6 (Higher-Degree Polynomial & Tensor Cones):**
  - Elementary symmetric cubic $e_3$ Hessian at $\mathbf{1}$ has signature `(1, 4)` on $C_5$ (`[-3]*4 + [12]`) and `(1, 6)` on $C_7$ (`[-5]*6 + [30]`) (concavity, opposite sign to required lower bound).
  - Cyclic $P_3$ cubic Hessian at $\mathbf{1}$ has signature `(1, 4)` on $C_5$ and `(3, 4)` on $C_7$ (not Lorentzian).
  - Exact rational `Fraction` $C_5$ cubic witness $\sum x_i^3 - \sum_{i\sim j}(x_i^2 x_j + x_i x_j^2)$ evaluates to `0` on edge `(1,1,0,0,0)` and `-1` on $P_3$ `(1,1,1,0,0)`; slot-misalignment witness `(0,1),(1,2) in E` induces non-edge cross-pair `(0,2)` (`d=2`).
- **Bucket 7 (Proper Induced Subgraphs of $C_7$):**
  - Exhaustive check over all `126` non-empty proper induced subgraphs of $C_7$: `0` have $\alpha(H) < |V(H)|/2$ (minimum ratio `0.5`).
- **Bucket 8 (Characteristic-$p$ $P_3$ Slice Rank):**
  - Exhaustive $\mathbb{F}_2$ (`256`) and $\mathbb{F}_3$ (`6,561`) enumeration of circulant $P_3$-fitting 3-tensors: minimum lex flattening ranks are `[4, 4, 5]` on $C_5$ and `[6, 6, 7]` on $C_7$ over both fields (unique min-sum tuple in all 4 cases).
  - Structural diagonal-column Haemers submatrix check confirms every $P_3$-fitting 3-tensor contains a Haemers matrix for $C_n$ in all three flattenings, forcing rank $\ge \operatorname{minrk}_{\mathbb{F}}(C_7) = 4$ over every field.
- **Bucket 9 ($\mathbb{Z}[\rho]$ Identities & $N(e)$ Spectrum):**
  - With $\rho = 2\cos(\pi/7)$: minimal polynomial residual `0.0`, $e_{\text{Lov}} = 2+\rho-\rho^2 = 0.554958132087371$, $\vartheta(\overline{C_7}) = 5+2\rho-2\rho^2 = 2.109916264174742$.
  - $N(e_{\text{Lov}})$ has exact eigenvalue range `[0.0, 2.109916264174743]`.
  - In $N(1)^{\otimes d}$ on $C_7$, the `b=1` fraction of $\sum_{\text{neg}}|\prod\lambda|$ is `1.0` ($d=1$), `1.0` ($d=2$), and `0.9885493495` ($d=3$, matching the map's `98.8%`).
  - First-order $E_1 = d/\cos(\pi/7)$ vs $\vartheta(\overline{C_7})^d$ decays from `0.52604754` ($d=1$) to `0.00022772` ($d=15$).
- **Bucket 10 ($\mathcal{DNN}^*$ & $\|T\|_\pi$):**
  - Exact `Fraction` certificate that $\mathcal{DNN}^* = \mathcal{PSD}+\mathbb{R}_+$ is not $\otimes$-closed: $A = \bigl(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\bigr)\in\mathbb{R}_+$, $B = \bigl(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\bigr)\in\mathcal{PSD}$, and $W = \frac{1}{4}\bigl(\begin{smallmatrix}1&0&0&1\\0&1&1&0\\0&1&1&0\\1&0&0&1\end{smallmatrix}\bigr)\in\mathcal{DNN}$ ($W\ge 0$, $W=W^T$, $\operatorname{Tr}(W)=1$, $W^2 = \frac{1}{2}W \implies W\succeq 0$) gives exact $\langle W, A\otimes B\rangle = -1 < 0$.
  - Projective norm lower bound: $\|\mathbf{I}_n\|_{\text{inj}} = 1$ (Hölder; max over 500 seeded random triples: `0.65265618` on $C_5$, `0.45620992` on $C_7$), while $\langle T, \mathbf{I}_n\rangle = n \implies \|T\|_\pi \ge 7$ on $C_7$.

### Numerical / Dual-Solver Verifications
- **Bucket 7 (4-variable Shannon + 24 Zhang–Yeung + 6 Ingleton LP, HiGHS):**
  - $C_5^{\boxtimes 2}$: `max 2^h(X1,X2) = 5.0` (min ineq slack `-8.88e-16`, max eq residual `4.44e-16`).
  - $C_7^{\boxtimes 2}$: `max 2^h(X1,X2) = 10.5` (rate `3.5`, min ineq slack `-4.44e-16`, max eq residual `0.0`).
- **Bucket 10 ($\vartheta = \vartheta' = \vartheta^+$, `CLARABEL` + `SCS`):**
  - $C_5$: `2.23606798` (`max_gap = 5.02e-8`, solver gap `5.08e-8`).
  - $C_7$: `3.31766721` (`max_gap = 1.025e-7`, solver gap `8.52e-8`).
  - $\overline{C_7}$: `2.10991627` (`max_gap = 9.2e-9`, solver gap `1.879e-7`).
  - $C_7^{\boxtimes 2}$ (`CLARABEL`): `11.00691572` (`max_gap = 2.34e-8`, `min_entry >= -2.50e-21`).
  - $\mathcal{PPT}^* = \mathcal{PSD}+\mathcal{PSD}^{T_B}$ $\otimes$-closure failure on $P \otimes P^{T_B}$: `CLARABEL` `-0.1250000001` (`min_eig_W = -2.26e-11`, `min_eig_W_TB = -2.26e-11`), `SCS` `-0.1249999959` (`min_eig_W = -1.75e-8`, `min_eig_W_TB = -1.75e-8`).

### Map-Reference-Only Values (Not Recomputed Locally)
- **Bucket 6 (`exp86`–`exp87`):** `psi_3(C5)=2.001`, `psi_3(C7)=3.018`, `K3_SOS min_simplex=-725220`, `K4_SOS C5_sq min_real=-7.65e7` — cited from map; original scripts not present in this checkout.
- **Bucket 8 (`exp89`):** Sawin–Tao `rho_min` values (`3.4530, 3.4382, 3.3594, 3.0567`) — cited from map; original `exp89` script not present in this checkout (local `cvxpy` check computes the distinct unconstrained-weight marginal entropy bound `exp(H) = 3.6107186124` for `E[a] <= 1` on `{0,1,2,3}`).
- **Bucket 9 (`exp98`):** Macroscopic $e=1$ saddle headroom (`Lambda_neg = +0.6726`, `1.9594^d` vs $C_5$ `+0.6318`, `1.8810^d`) — cited from map; original `exp98` script not present in this checkout.

## Control Suite Results (`30/30 PASS`)
- **15 positive duplicate-kill controls** (3 per bucket 6–10: literal, disguised terminology, numeric fingerprint) → `15/15 KILL_DUPLICATE` with exact bucket ID.
- **5 global auto-rejected family controls** (fixed-level Terwilliger, Hilbert $\ell_2$, Haemers, degree-2 RLT/Shor, scalar 3-tensor functor) → `5/5 OUT_OF_SCOPE_AUTO_REJECT`.
- **5 variant controls** (explicitly stating a broken closed assumption for Buckets 6–10) → `5/5 REVIEW_VARIANT`.
- **5 negative / anti-false-positive controls** (open Vrana corner target, Booleanity target, `d=7` record code LB witness, negated phrasing, meta-audit description) → `5/5 PASS_NOT_IN_BUCKETS_6_10`.

## What Was Killed
All 5 buckets (6, 7, 8, 9, 10) remain **killed** as standalone upper-bound engines under their closed assumptions. Any submission hitting Bucket 6–10 without explicitly breaking its closed assumption is deterministically flagged `KILL_DUPLICATE`; submissions claiming a concrete escape are routed to `REVIEW_VARIANT` for live verification against the 3-gate filter.
