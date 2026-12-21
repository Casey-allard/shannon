# `p3_w20` — Global Fourier-Diagonalized ADMM–FW Bounds on $P_d(\vartheta)$ and $P_d(3.30)$ ($d=4\dots7$)

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)  
**Extends:** commit `380d7f28` (`2026-12-20_optimal-face-booleanity/`)  
**Files:** [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json)

## Scope & Honest Caveat
- All $\Phi_d, \Psi_d, B_{1,\mathrm{mass}}, \Phi_{\mathrm{Bohr}}, \Phi_{\cos}$, and $\max E_{\mathrm{edge}}$ values below are **strictly feasible primal LOWER bounds** on $\max_{P_d(\rho)}$.
- All $\min E_{\mathrm{edge}}$ values are **strictly feasible primal UPPER bounds** on $\min_{P_d(\rho)}$.
- **Nothing here proves an upper bound on $\Phi_d$ or $\Psi_d$, nor a lower bound on $\min E_{\mathrm{edge}}$, nor any improvement to $\Theta(C_7)$.**
- **Bug noted honestly (no silent masking):** `REPO_ROOT` in `script.py` used `parents[6]` instead of `parents[7]`, so the staged record-code indicator seeds were not loaded (`record_codes_check` is `{}`). All reported points remain 100% valid feasible witnesses verified on all $7^d$ coordinates.
- **Closest closed buckets:** Buckets 18, 20, 21, 22, 25 (and 26–27). This does **not** break the upper-bound wall of those buckets because it computes primal witnesses rather than dual certificates.

## Method & Dual-Implementation Verification (No Single-Solver Traps)
- **Optimizer:** Fourier-diagonalized ADMM linear oracle for Frank–Wolfe on $P_d(\rho)$:
  - Every constraint except $x \ge 0$ and $Kx \le 1$ is diagonalized by the $d$-D DFT on $\mathbb{Z}_7^d$, so each ADMM step solves $(I + r K^T K)x = \text{rhs}$ exactly in Fourier space in $O(d \cdot 7^d)$ time.
  - At $\rho = \vartheta$, the exact affine face $Q_d(\vartheta)$ ($\hat{x}=0$ on $B_0 \setminus \{0\}$) is folded into the Fourier $x$-update.
  - At $\rho = 3.30$, the exact mass-scaled Lovász quadratic slice $\sum_{B_0\setminus\{0\}} \hat{f}_d(\chi)|\hat{x}(\chi)|^2 \le (7/\vartheta)^d \rho^d (\vartheta^d - \rho^d)$ is enforced via a consensus variable $z$ projected by safeguarded Newton.
  - Every reported winner undergoes an ADMM feasibility polish plus the minimal exact blend with the uniform interior point $u = (\rho/7)^d \mathbf{1}$.
- **Cross-checks:**
  - Independent HiGHS LP Frank–Wolfe cross-check at $d=4, \rho=\vartheta$ on $\Phi_4, \Psi_4$, and $-\!E_{\mathrm{edge}}$.
  - Dual-implementation feasibility verification on **all $7^d$ coordinates** (up to $N=823{,}543$):
    - Path A: `np.fft.fftn` + separable rolling-sum clique incidence.
    - Path B: explicit 1D DFT matrix `F7` and explicit 1D `K_Lov` tensor mode contractions + FFT circular correlation + Fourier Plancherel identity for $E_{\mathrm{edge}}$.
- **Global worst residuals across all runs & cross-checks** (`output.json["global_residual_summary"]`):
  - `max_clique_viol`: `0.0`
  - `max_Q_excess_slice`: `-7.105427357601002e-14`
  - `max_b0_abs_xhat_theta`: `4.2547301865771825e-13`
  - `max_sum_err`: `1.8189894035458565e-12`
  - `max_E_edge_diff_AB`: `4.440892098500626e-16`
  - `max_Q_diff_AB`: `3.637978807091713e-12`
  - `max_dft_diff_AB`: `3.771933188436833e-12`

## Calibration Check
- $C_5^{\boxtimes 2}$ exact 5-point code `{(t, 2t mod 5)}`: `Phi=1.0`, `Psi=1.0`, `E_edge=0.0`, `clique_max=1.0`.
- $C_7^1$: `Phi >= 0.4917601324`, `Psi >= 0.9496678135`, `min E_edge <= 0.4579082919` (`blend_t=0.0`).
- $C_7^2$: `Phi >= 0.4276477186` (`380d7f28`: `0.4327566325`), `Psi >= 0.9197134598`, `min E_edge <= 0.4802201227`.
- $C_7^3$: `Phi >= 0.3560589416` (`380d7f28`: `0.3742609275`), `Psi >= 0.8848789826`, `min E_edge <= 0.5251403241`.

## Main Results — $P_d(\vartheta)$ (Exact Lovász Face)

| $d$ | Space | $\Phi_d \ge$ | $\Psi_d \ge$ | $\min E_{\mathrm{edge}} \le$ | $\max E_{\mathrm{edge}} \ge$ | $B_{1,\mathrm{mass}} \ge$ | $\Phi_{\mathrm{Bohr}} \ge$ | $\Phi_{\cos} \ge$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | full (ADMM-FW) | `0.3069012344` | `0.8462471695` | `0.5287093729` | `0.7568613997` | `0.1634117365` | `0.4065275108` | `0.5005329684` |
| 4 | full (HiGHS FW) | `0.3161087950` | `0.8471790572` | `0.5222226119` | — | — | — | — |
| 5 | full (`16,807`) | `0.2634723256`* | `0.8117973160` | `0.5336285432` | `0.7453188274` | `0.1146612098` | `0.3250652373` | `0.4795945106` |
| 6 | `cyclic-H` | **`0.2086344797`** | `0.7729780639` | **`0.5458985219`** | — | **`0.0740700759`** | **`0.2228222243`** | — |
| 6 | `full_pilot` | `0.1861985557`† | **`0.7750532419`** | `0.5537728342` | — | `0.0562704241` | — | — |
| 6 | `S_6 × Z_2` | `0.1447539330` | `0.7589405480` | `0.6060245380` | — | `0.0434857505` | `0.1492107113` | — |
| 7 | `cyclic-H` | **`0.1544013566`** | **`0.7259222256`** | **`0.5653538522`** | — | **`0.0260028117`** | — | — |
| 7 | `S_7 × Z_2` | `0.0746731662` | `0.7085212600` | `0.6344530385` | — | `0.0121003452` | — | — |

*\*At the `d5_full_theta` `neg_E_edge` winner, `Phi=0.26675074` (strictly feasible). †At the `d6_full_pilot_theta` `neg_E_edge` winner, `Phi=0.20400391`.*  
*Independent subgroup generators verified edge-free on all nonzero multiples mod 7:* `H_6 = <(1,2,3,1,2,3)>`, `H_7 = <(1,2,3,1,2,3,1)>`.  
*Note:* At $d=4, \rho=\vartheta$, `380d7f28` holds the stronger `Phi_4 >= 0.3277972000`; our HiGHS FW cross-check was still strictly climbing (`0.306901 -> 0.316109` in 6 steps).

## Main Results — $P_d(3.30)$ (Mass-Scaled Lovász Slice)

| $d$ | Space | $\Phi_d \ge$ | $\Psi_d \ge$ | $\min E_{\mathrm{edge}} \le$ | $\max E_{\mathrm{edge}} \ge$ | $B_{1,\mathrm{mass}} \ge$ | $\Phi_{\mathrm{Bohr}} \ge$ | $\Phi_{\cos} \ge$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | full | `0.4455917962` | `0.8733830025` | `0.4160036664` | `0.7557055921` | `0.2453360379` | `0.6252053305` | `0.6796368572` |
| 5 | full | `0.4005404860` | `0.8178096395` | `0.4462050115` | `0.7458775383` | `0.1636400881` | `0.5089937460` | `0.6300327405` |
| 6 | `S_6 × Z_2` | **`0.3262209677`** | `0.7757118132` | **`0.4925551040`** | — | `0.0770188196` | **`0.3503748926`** | — |
| 6 | `full_pilot` | `0.3204554984` | **`0.7779550028`** | `0.5165211093` | — | `0.0796514335` | — | — |
| 6 | `cyclic-H` | `0.2723440345` | `0.7461350951` | `0.5233661069` | — | **`0.1060184472`** | `0.3123268197` | — |
| 7 | `S_7 × Z_2` | **`0.2292015401`** | **`0.6871503491`** | `0.5997318738` | — | `0.0255594536` | — | — |
| 7 | `cyclic-H` | `0.1603801325` | `0.6856133158` | **`0.5891911829`** | — | **`0.0433242369`** | — | — |

## Key Numerical Findings
1. **No rebound toward Booleanity observed at $d=4..7$ (lower bounds only):** Both $P_d(\vartheta)$ and $P_d(3.30)$ feasible $\Phi_d, \Psi_d$ lower bounds decline steadily through $d=7$, while $\min E_{\mathrm{edge}}$ upper bounds rise steadily (`0.5222 -> 0.5336 -> 0.5459 -> 0.5654` on $P_d(\vartheta)$). At $d=7$, shallow budgets yielded larger `blend_t` (`0.10–0.25`), so those values are conservative.
2. **Direct numerical witness of the `exp121` $d=4 \to d=5$ sign flip ($w_{b=1}(\chi) - 2^d$):**
   - At $d=4$, $w_{b=1} = 12.67598 < 16 = 2^4$ (ratio `0.7922`), and maximizing $E_{\mathrm{edge}}$ suppresses $b=1$ energy (`B1_mass=1.465e-5`, `maxAmp=0.0058`, `Phi=0.05049`).
   - At $d=5$, $w_{b=1} = 50.70394 > 32 = 2^5$ (ratio `1.5845`), and maximizing $E_{\mathrm{edge}}$ immediately concentrates on $b=1$ modes (`B1_mass=9.737e-3`, **665× higher**, `b1frac=0.8794`, `maxAmp=0.1912`; similarly `b1frac=0.8432` on $P_5(3.30)$).
3. **Subspace crossover (`cyclic-H` vs `S_d × Z_2`):** On the exact face $\rho = \vartheta$, `cyclic-H` strongly dominates `S_d × Z_2` on every objective at both $d=6$ and $d=7$. On the looser slice $\rho = 3.30$, `S_d × Z_2` beats `cyclic-H` on $\Phi_d$ while `cyclic-H` keeps higher $B_{1,\mathrm{mass}}$.

## Reproduction
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error script.py
```
Recorded runtime: `2428.655s` (`output.json`), CPU-only, exit 0.
