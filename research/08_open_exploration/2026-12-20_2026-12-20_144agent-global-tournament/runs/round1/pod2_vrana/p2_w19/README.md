# `p2_w19` — Bare-axiom `F_C(G, P)` `P_lambda` curvature search

- **Pod:** `pod2_vrana`
- **Status:** `killed` (no gate-passing candidate found; exact kill witnesses recorded for all 7 families)
- **Closest Obstruction Buckets:** `3`, `4`, `13`, `15`, `27` (none are fixed-level Lasserre/Terwilliger, Hilbert/l2 PSD, Haemers rank, deg-2 RLT/Shor, or scalar 3-tensor functors; `F2` turns out to be the exact `VP`-side dual analogue of Bucket 27's `O(1)`-vertex conditioning lock).

## What is proved (written proofs + exact checks)

1. **`P_lambda` stiffness-exponent Complement Duality inequality (`F0`):**
   If a valid corner family obeys $F_C(G, P_\lambda) - F_C(G, P_0) = \gamma_C(G)\lambda\log_2(1/\lambda) + O(\lambda)$ as $\lambda \to 0^+$ along $P_\lambda = (1-\lambda)u_{P_6} + \lambda\delta_6$, then Complement Duality on the diagonal distribution $\Delta(P_\lambda)$ on $C_7 \boxtimes \overline{C_7}$ forces
   $$\gamma_C(C_7) + \gamma_C(\overline{C_7}) \ge 1.$$
   Canonical corners sit at `(0, 0)` (`STAB°`), `(1/2, 1/2)` (`TH`), and `(1, 1)` (`VP`).
2. **Family 1 (`VP`–`TH`–`STAB°` barycentric entropy interpolation) exact kill:**
   For any $(s, t)$ with $t > 0$ and $s + t \le 1$, $\log_2 f(C_5^{\boxtimes 2}) - 2\log_2 f(C_5) = t\log_2(5/4) > 0$, so `C5_sq <= C5^2` fails for every $t > 0$. For $t = 0$, $f(C_7) \ge \vartheta(C_7)$.
3. **Family 2 ($\ell_p$-face-stiffness corner $C^{\mathrm{face}}_p$) asymptotic lock (dual of Bucket 27):**
   On $C_7^{\boxtimes d}$, deleting one vertex drops $\bar{\chi}_f$ by at most $1$, so $((7/2)^d - 1)c + c^p = 1$ forces $\lim_{d\to\infty} f(C_7^{\boxtimes d})^{1/d} = 7/2$ for every $p > 1$.
4. **Polar-paired reciprocal identity (`F5`):**
   For any polar-paired corner $C(\overline{G}) = C(G)^\circ$, $(f(C_7^{\boxtimes 2})/f(C_7)^2)(f(\overline{C_7}^{\boxtimes 2})/f(\overline{C_7})^2) = 1$ identically, so strict submultiplicativity on $\overline{C_7}^{\boxtimes 2}$ forces a `C7_sq <= C7^2` violation on $C_7^{\boxtimes 2}$.
5. **Exact minimal-poset co-homomorphism witnesses:**
   Verified explicitly for `K2<=P6`, `Kbar2<=Cbar7`, `Kbar2<=C5`, `Cbar7<=C5`, `C5<=C7`, `Cbar7<=C7`, `C7<=C9`, `Cbar9<=Cbar7`, `CbarPet<=C7`, `C5<=Pet`, `P6<=C7`.

## What is numerical (reproduced in `script.py` -> `output.json`)

- **`P_lambda` curve anchor (`F0`):**
  - `P_6` anchors: `F(C7, P_0) = 1.584963` (`log2 3`), `F(Cbar7, P_0) = 1.000000` (`log2 2`).
  - `theta` jumps at $\lambda = 1/7$: `C7 = +0.145207`, `Cbar7 = +0.077186`, sum `= 0.222392 = log2(7/6)`.
  - Max Marton residual `|F_th(C7) + F_th(Cbar7) - H(P_lambda)| = 6.738e-09`.
  - `b_6 / sqrt(lam)` at `lam = 1e-4`: `0.422883` (approaching `1/sqrt(6) = 0.408248`).

## What was killed (all 7 families, first killing axiom)

| Family | Best near-miss values | First killing axiom |
|---|---|---|
| `F1` Barycentric `VP`–`TH`–`STAB°` (861 grid pts, 135 scalar passers) | `s=0.5, t=0.5`: `C5=√5`, `C7=3.2404`, `Cbar7=2.1602`, `C7·Cbar7=7` | `C5_sq <= C5^2` (**135/135** scalar passers) |
| `F2` $\ell_p$ face-stiffness at $G-v=P_6$ | Unclipped `p=2.0`: `C7=3.3028`, `C5=2.4142`, `Cbar7=2.4142` | `C5_sq <= C5^2` (`6.1623 > 5.8284`); clipped saturates at `3.5` |
| `F3` Clique-poly dual `D^{IP}_γ` (`γ=30` decoy) | `C5=2.3659`, `C7=3.2730`, `Cbar7=2.1820`, `C5_sq<=C5^2`, `C7_sq<=C7^2`, `C7·Cbar7=7.1416` | **Axiom 1 `Kbar_2 = 1.9538 < 2`** (also `P6 = 2.8391 < 3`, high-$d$ blowup at `d>=16`) |
| `F3b` Indep-poly `C^{IP}_γ` | Crossing `γ*=20.30`: `C7=3.3177`, `Cbar7=2.2120` | Gate 2 `C5 = 2.1722 < √5` |
| `F4` Rényi-$q$ entropy on `TH`, `VP` | Uniform `C7 = 3.317667` unchanged for all $q$ | `P3` on asymmetric `Kbar_2` (`p=0.2`): nonzero defect for all $q \ne 1$ |
| `F5` Polar-paired KL bulge (`κ=0.0005`, **gate-tested best near-miss**) | **9/10 gate checks**, `6/6` poset co-homomorphisms, `P6=3`, `C7=3.2672`, `Cbar7=2.1425`, `C7·Cbar7=7` | **`C7_sq <= C7^2`** (`10.8079 > 10.6749`; also `C5_x_C7: 7.3260 > 7.3058`) |
| `F6` Concave elementwise gauge (`τ = ω`) | `g=t^0.75`: `C7=5.3140` | Gate 3 `C7 < vartheta(C7)` (strictly worse than `3.5`) |
| `F7` Power-mean `VP`–`STAB°` (28 pts, 3 scalar passers) | `0/28` pass all gates | `C5_sq <= C5^2` / `C7_sq <= C7^2` |

## Files

- `script.py` — full 7-family search + `P_lambda` anchor + minimal-poset co-homomorphism verifier
- `output.json` — captured output from `script.py`
- `evaluate.py` — standalone evaluator for best near-miss `F5_polar_KL_alpha_omega_k0.0005`
- `manifest.json` — gate manifest for `checks/verify_candidate.py`
- `gate_result.json` — captured output from `checks/verify_candidate.py` (`passed: false`, exact kill on `gate1.submultiplicative.C7_sq`)
- `submission.json` — structured tournament submission record
