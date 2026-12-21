# p3_w19 — Exact $C_5^{\boxtimes d}$ ($d=2,4,6$) Calibration Controls

**Pod:** `pod3_globald` | **Status:** `computer-assisted (exact arithmetic)` | **Candidate:** `false` (calibration control suite)

## Summary

Computed the exact calibration suite for Pod 3's global-in-$d$ invariants across six optimal zero-conflict independent sets in $C_5^{\boxtimes d}$ achieving $|I| = (\sqrt{5})^d = 5^{d/2}$:

1. `C5_2_standard` ($d=2, N=25, M=5$): linear $\mathbb{F}_5$-subgroup $\{(t, 2t)\}$.
2. `C5_4_standard` ($d=4, N=625, M=25$): linear $\mathbb{F}_5$-subgroup $I_2 \times I_2$.
3. `C5_4_keyed_flat` ($d=4, N=625, M=25$): exact nonlinear `c5_nonlinear_keyed_flat_4d()` from `scripts/calibration_suite.py`, $\{(u, 2u, v+u^2, 2v)\}$.
4. `C5_6_standard` ($d=6, N=15{,}625, M=125$): linear $\mathbb{F}_5$-subgroup $I_2^{\times 3}$.
5. `C5_6_keyed_flat_chain` ($d=6, N=15{,}625, M=125$): nonlinear chained quadratic shifts $\{(u, 2u, v+u^2, 2v, w+v^2, 2w)\}$.
6. `C5_6_keyed_flat_prod` ($d=6, N=15{,}625, M=125$): nonlinear product $I_2 \times I_4^{\text{kf}}$.

## Key Exact Table

| Code | $d$ | $M$ | Linear $\mathbb{F}_5$? | $\Phi_d, \Psi_d, \Phi_d^{(3)}$ | $E_{\text{edge}}$ | $E_{\text{add}}/M^3$ | Gowers $U^3$ ratio | $b=1$ share | `nz / |B>=1|` | $S_3$ eff | `zpB0` | `max|B0_leak|` |
|---|---:|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_2_standard` | 2 | 5 | yes | `1, 1, 1` | `0` | `1` | `1` | `1.0000` | `4 / 16` | `1.0000` | `0.0000` | `2.3e-16` |
| `C5_4_standard` | 4 | 25 | yes | `1, 1, 1` | `0` | `1` | `1` | `0.3333` | `24 / 544` | `1.0000` | `0.0000` | `1.7e-15` |
| `C5_4_keyed_flat` | 4 | 25 | **no** | `1, 1, 1` | `0` | **`9/25 = 0.3600`** | **`13/125 = 0.1040`** | `0.4667` | `104 / 544` | **`0.5982`** | **`0.0563`** | `2.8e-15` |
| `C5_6_standard` | 6 | 125 | yes | `1, 1, 1` | `0` | `1` | `1` | **`0.0968`** | `124 / 14,896` | `1.0000` | `0.0000` | `5.4e-15` |
| `C5_6_keyed_flat_chain` | 6 | 125 | **no** | `1, 1, 1` | `0` | **`81/625 = 0.1296`** | **`169/15625 = 0.0108`** | `0.1794` | `2,204 / 14,896` | **`0.3882`** | **`0.0221`** | `6.1e-15` |
| `C5_6_keyed_flat_prod` | 6 | 125 | **no** | `1, 1, 1` | `0` | `9/25 = 0.3600` | `13/125 = 0.1040` | `0.1226` | `524 / 14,896` | `0.6220` | `0.0104` | `1.2e-14` |

Additional exact controls (see `output.json`):
- **Heavy-mode $\mathbb{F}_5$-rank:** On `C5_4_keyed_flat` and `C5_6_keyed_flat_chain`, at $\gamma \ge 0.5$ only **4** modes survive (`rank = 1`, from the unshifted `(u, 2u)` block), whereas at $\gamma = 0.3$ Gauss-sum modes ($1/\sqrt{5} \approx 0.4472$ at $d=4$, $1/5 = 0.2000$ at $d=6$) drive the rank to `3` ($d=4$) and `5` ($d=6$) and participation ratio from `24 -> 72` ($d=4$) and `124 -> 1011.58` ($d=6$).
- **`2^d`-cube packing & hole fraction (Bucket 19):** Exact covered fraction $(4/5)^{d/2}$ gives hole fractions `1/5 = 0.2000 (d=2)`, `9/25 = 0.3600 (d=4)`, `61/125 = 0.4880 (d=6)`.
- **Weighted `g`-Parseval water-filling (Bucket 21):** Ratio to non-DC Parseval mass explodes `1.8541 (d=2) -> 9.5172 (d=4) -> 44.3761 (d=6)`; `w(chi) > 2^d` flips sign already at **`d=4`** on $C_5$.
- **Local-conditioning decay:** Deleting $N[0]$ retains `0.8000 (d=2)`, `0.9600 (d=4)`, `0.9920 (d=6)`, strictly above $1 - (3/5)^d = 0.6400, 0.8704, 0.953344$.

## What Is Exact vs Numerical vs Killed

- **Exact (`computer-assisted (exact arithmetic)`):** Zero-conflict independence, exact $M = 5^{d/2}$, exact $2^d$-cube packing disjointness (`max_2d_clique_sum = 1`), exact $K_{\text{Lov}}^{\otimes d}$ quadratic form equal to $M$ (zero off-diagonal nonzero entries on $I \times I$), $\Phi_d = \Psi_d = \Phi_d^{(3)} = \ell_\infty = 1$, $E_{\text{edge}} = 0$, booleanity defect `0`, hole counts & `Var(g)` fractions, `E_add`, Gowers `U^3` counts & exact ratios, `is_linear_subgroup_F5`, autocorrelation edge zeros, exhaustive projective Bohr 1/2/3-coset counts, and `GF(5)` ranks of thresholded modes (thresholded on FFT magnitudes).
- **Numerical (double-precision FFT cross-checked to `<= 1.2e-14`):** `B_0 \ {0}` Fourier zero checks (`max < 1e-12`), Parseval identities, `g`-Parseval & water-filling ratios, `S_3_tot` (cross-checked against exact `(N-M)(N-2M)/M^2`), `S_3_abs`, `S_3_efficiency`, `exact_max_B0_leakage` (`<= 1.2e-14`), `zero_phase_B0_leakage_fraction`, Fourier entropies (`H`, `H_2`, `H_inf`, `PR`), `N(1)` positive/negative balance, `T_rho` energies, and `RLT-2+Shor` PSD eigenvalue check.
- **False Species 1 obstructions refuted by `C_5`:**
  1. Any requirement of $\mathbb{F}_p$-linearity (`C5_4_keyed_flat` is nonlinear).
  2. High additive energy $E_{\text{add}}/M^3 = \Omega(1)$ (decays `1 -> 0.36 -> 0.1296`).
  3. High Gowers $U^3$ ratio $= \Omega(1)$ (decays `1 -> 0.104 -> 0.010816`).
  4. High $S_3$ phase efficiency $= \Omega(1)$ (drops `1 -> 0.5982 -> 0.3882`).
  5. Zero zero-phase $B_0$-leakage (`0.0563` at $d=4$, `0.0221` at $d=6$).
  6. High $b=1$ Parseval share (decays even for linear subgroups: `1 -> 0.3333 -> 0.0968`).
  7. High $\gamma \ge 0.5$ heavy-mode rank (`rank = 1` on `C5_4_keyed_flat` and `C5_6_keyed_flat_chain`).
  8. Bounding $2^d$-cube hole fraction away from `1` (`0.20 -> 0.36 -> 0.488 -> 1`).
  9. Unconstrained weighted $g$-Parseval water-filling (`1.85x -> 9.52x -> 44.38x`).
- **True optimal-face invariants passing all 6 $C_5$ codes (14/14 checks passed):** $\Phi_d = 1$, $\Psi_d = 1$, $E_{\text{edge}} = 0$, $\ell_\infty = 1$, $\Phi_d^{(3)} = 1$, exact $B_0$-leakage $= 0$, exact `RLT-2+Shor+edge=0` feasibility at $\Phi_d = 1$, and exact local-conditioning retention $> 1 - (3/5)^d$.

*No claim is made on $\Theta(C_7)$.* Note: `max|xhat_mean| = 1.0` and `max_1coset_frac = 1.0` still hold on these keyed-flat constructions because the first block `(u, 2u)` is unshifted; a non-keyed nonlinear $C_5^{\boxtimes d}$ code would be needed to test whether `Linf = 1` is also breakable.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

Runtime: ~2.0 seconds (CPU only, zero warnings).
