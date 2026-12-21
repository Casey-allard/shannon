# r2_p3_w04 — Exact `d=4` `B_0 = 0` & `y = 1_{0,1}^4 * x <= 1` Linear Constraints in Orbit Vars

- **Pod:** `pod3_globald`
- **Role:** `r2_p3_w04`
- **Status:** `computer-assisted (exact arithmetic)` for the orbit-basis constraint encoding and $\mathbb{Q}(s)$ identities; `numerical` for HiGHS/CLARABEL LP cross-checks.
- **Candidate:** No (`is_candidate: false`, `gate_passed: false`). This is an exact constraint-encoding and verification artifact for $d=4$, not an all-$d$ $\Theta(C_7)$ bound.

## 1. Orbit Basis & Constraint Encoding (`C_7^{\boxtimes 4}`, $N = 2401$)

Under the vertex stabilizer $H = \mathbb{Z}_2^4 \rtimes S_4$ ($|H| = 384$) inside $\mathrm{Aut}(C_7^{\boxtimes 4}) = D_{14}^4 \rtimes S_4$ ($|\mathrm{Aut}| = 921{,}984$):

| Object | Count (orbit basis) | Full `Z_7^4` count | Exact algebraic domain |
|---|---:|---:|---|
| Vertex / pair orbits `a_o` | 35 | 2401 | `Z` sizes summing to 2401 |
| `x >= 0` | 35 | 2401 | exact |
| `sum x = rho^4` | 1 | 1 | exact (`vartheta^4 = 17689 - 4312 s - 7840 s^2`) |
| `B_0 \ {0}` Fourier equalities | 14 | 624 | exact in `Q(s)` (`s = 2 cos(2π/7)`, `s^3+s^2-2s-1=0`) |
| `B_{>=1}` frequencies (`hat{f}_4 = 0`) | 20 | 1776 | exact zero in `Q(s)` |
| `y = 1_{0,1}^4 * x <= 1` | 35 | 2401 | exact integer matrix `C[35,35]` (row sum 16) |
| Forward `2^4`-clique sums `<= 1` | 35 | 2401 | identical integer matrix `C[35,35]` (`w = v - 1`) |
| Edge-zeros (`N(0) = {-1,0,1}^4 \ {0}`) | 4 | 80 | exact zero (`(0,0,0,1),(0,0,1,1),(0,1,1,1),(1,1,1,1)`) |
| PSD / Shor RLT-2 (`hat{a} >= 0`) | 20 (or 34) | 2400 | exact in `Q(s)` (14 `B_0` rows dropped for Slater under `B_0=0`) |

All exported exact matrices and orbit definitions are stored in [`orbit_basis_d4.json`](orbit_basis_d4.json).

### Exact $\mathbb{Q}(s)$ Verification (proved / exact arithmetic)
- $\vartheta(C_7) = -11 + 4s + 6s^2$ and $\vartheta(C_7)^4 = 17689 - 4312s - 7840s^2 \approx 121.15219320529195$ (float64 cancellation err `2.73e-12`, rel `2.25e-14`).
- Full `35 × 35` association-scheme character table `P` verified for both orthogonality identities exactly in $\mathbb{Q}(s)$ (`max |P_exact - P_float| = 2.13e-13`).
- Exact $\mathbb{Q}(s)$ ranks: `rank(B_0\0) = 14`, `rank(sum + B_0\0) = 15`, `rank(sum + B_0\0 + edge) = 19`.
- Exact vanishing $\hat{f}_1(\pm 3) = 0$ and $\hat{f}_4(\chi) = 0$ on all 20 $B_{\ge 1}$ orbits in $\mathbb{Q}(s)$.
- Exact identity `C_conv == C_clq`, every row sums to `16`, double-counting `|q|^T C = 16 |o|^T`, and `x <= 1` follows from `x >= 0` and `y <= 1`.
- **Exact `K_Lov^4` vertex-cap identity verified in $\mathbb{Q}(s)$:**
  $$\frac{1}{2401}\sum_{\chi \in B_0} |\chi|\hat{f}_4(\chi) P[\chi, o] = |o|\,K_{\mathrm{Lov}}^{\otimes 4}(o) \quad \forall o \in O_2.$$
  Therefore, for **every** $x \ge 0$ with `sum x = rho^4` and literal `B_0 = 0` (even without `y <= 1`, PSD, or explicit edge-zeros),
  $$x_0 \le \left(\frac{\rho}{\vartheta(C_7)}\right)^4,$$
  with equality iff `edge-zeros` ($x_v = 0$ for all $v \in N(0)$) holds. At $\rho = 3.30$, $(3.30/\vartheta(C_7))^4 = 0.9788687836550026$.
- For the lifted Lovász face at $\rho = 3.30 < \vartheta(C_7)$, the exact RHS is $(7/\vartheta)^4 (\vartheta^4 - 3.30^4) \approx 50.73605044433498$. Lower clique RLT `y >= 16 - 2401/rho^4` is strictly negative (`-3.818048` at $\vartheta$, `-4.245868` at `3.30`) and therefore redundant.

## 2. Brute-Force 2401-Coord & Benchmark Checks (numerical)

- **10 random $H$-invariant vectors:** max linear/FFT/`y`/clique/edge error `1.82e-12`; `q_lov_lin` rel error `1.44e-14`; `q_lov_quad` rel error `2.25e-15`.
- **Explicit $|H| = 384$ group averaging** on a random non-invariant vector: averaging error `4.02e-16`, `sum` error `0.0`, `y/clq/B_0/edge/Q_Lov` all contract as required.
- **Staged `d=4, M=108` record code** (`witness_REPAIRED_d4_108_from107_108v.json`, read-only): `0` conflicts; autocorrelation `z_0 = 1.000000000000`, `max_edge = 9.76e-18`, `max_y = 1.000000`, `min_hat_orbit = 2.85e-3`, `Q_Lov` exact equality residual `7.62e-12` (vs `260.6507983920395`).
- **`C_5^{\boxtimes 4}` control** ($N=625$, 15 orbits, $M=25 = (\sqrt{5})^4$): code `z_0 = 1.0`, `B_0 max = 5.00e-16`, `max_y = 1.0`, `edge = 8.86e-18`; LP gives `1.000000000000` (HiGHS) and `1.0000000000000064` (CLARABEL).

## 3. Dual-Solver LP Diagnostics (`HiGHS` vs `CLARABEL`, 12/12 `optimal`)

| Config | HiGHS `max x_0` | CLARABEL | `|diff|` | `eq_res` | `gap` | `edge_bf` | `max_y_bf` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `theta_b0_only` | `1.0000000000` | `1.0000000000` | `4.19e-11` | `1.80e-10` | `7.34e-11` | `0.00e+00` | `1.000000` |
| `theta_b0_edge` | `1.0000000000` | `1.0000000000` | `3.33e-15` | `5.28e-14` | `6.86e-12` | `0.00e+00` | `1.000000` |
| `theta_b0_psd` | `1.0000000000` | `1.0000000000` | `1.20e-12` | `4.95e-12` | `1.76e-12` | `0.00e+00` | `1.000000` |
| `theta_b0_psd_edge` | `1.0000000000` | `1.0000000000` | `3.77e-15` | `1.11e-11` | `6.56e-12` | `0.00e+00` | `1.000000` |
| `rho330_b0_only` | `0.9788687837` | `0.9788687837` | `1.14e-11` | `4.45e-11` | `1.36e-11` | `0.00e+00` | `1.000000` |
| `rho330_b0_edge` | `0.9788687837` | `0.9788687837` | `1.33e-15` | `4.26e-14` | `2.18e-12` | `0.00e+00` | `1.000000` |
| `rho330_b0_psd` | `0.9788687837` | `0.9788687837` | `1.26e-11` | `4.69e-11` | `1.39e-11` | `0.00e+00` | `1.000000` |
| `rho330_b0_psd_edge` | `0.9788687837` | `0.9788687837` | `2.44e-15` | `4.26e-14` | `3.45e-12` | `0.00e+00` | `1.000000` |
| `rho330_qlov_only` | `1.0000000000` | `1.0000000000` | `4.08e-12` | `1.59e-11` | `5.43e-12` | `0.00e+00` | `1.000000` |
| `rho330_qlov_edge` | `1.0000000000` | `1.0000000000` | `2.12e-13` | `1.28e-13` | `2.22e-12` | `0.00e+00` | `1.000000` |
| `rho330_qlov_psd` | `1.0000000000` | `1.0000000000` | `3.21e-12` | `1.54e-11` | `3.38e-12` | `0.00e+00` | `1.000000` |
| `rho330_qlov_psd_edge` | `1.0000000000` | `1.0000000000` | `3.83e-12` | `3.27e-13` | `1.88e-11` | `0.00e+00` | `1.000000` |

Note on Bucket 25: This confirms the degree-2 RLT-2 + PSD + edge-zeros saturation at `z_0 = 1.0` for `d = 4` (at both `vartheta(C_7)` and `rho = 3.30` with the true lifted Lovász face `Q_Lov`). No new upper bound is claimed.

## 4. What Is Killed / Not Claimed
- Degree-2 RLT-2 / Shor LP with `B_0 = 0`, `y <= 1`, PSD, and edge-zeros saturates at `z_0 = 1.0` at `d = 4` (already closed in Bucket 25).
- Literal `B_0 = 0` at `rho = 3.30` strictly caps `x_0 <= (3.30/vartheta)^4 = 0.978868783655`, which is an artifact of imposing `B_0 = 0` instead of the true lifted `Q_Lov` face inequality at `rho < vartheta`.
- No `Theta(C_7)` bound or all-$d$ claim is made here.

## 5. Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
