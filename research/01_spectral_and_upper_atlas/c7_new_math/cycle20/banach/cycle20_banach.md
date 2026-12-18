# Cycle 20 Target B (`@inventor-banach`): $M_2(\mathbb{C})$ Fiber-Block Schur Homotopy & Non-Circulant $C_5^{\boxtimes 2} / C_7^{\boxtimes 2}$ 3-Tensors

**Artifacts:**
- Verification Script: [verify_cycle20_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/banach/verify_cycle20_banach.py) (`23.44s`, `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Numerical Output: [cycle20_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/banach/cycle20_banach_results.json)
- Cross-Checked Peer Artifacts: [probe_blowup_m2_and_kneser_catalysts_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/coder/probe_blowup_m2_and_kneser_catalysts_results.json), [probe_c5sq_c7sq_3tensor_cores_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/coder/probe_c5sq_c7sq_3tensor_cores_results.json), [cycle20_packing.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/packing/cycle20_packing.md)

---

## 1. Theorem B20.1 — $M_2(\mathbb{C})$ Fiber-Block `VarNuc-Schur` Homotopy, Zero-Divisor Edge Profiles & Frobenius Defect Separation

### 1.1 Exact $2 \times 2$ Edge-Block Zero-Divisor Profiles
For any $2 N_0 \times 2 N_0$ fitting matrix $M$ on $G[\overline{K_2}]$, diagonal fiber blocks satisfy $M_{uu} = I_2$ and non-edge blocks satisfy $M_{uv} = 0_2$. Auditing both exact 2-fold clique covers (cross-checked identically against `@lab-coder` Probe 2) and continuous $M_2(\mathbb{R})$ / $M_2(\mathbb{C})$ `VarNuc-Schur` solutions reveals strong concentration on **rank-$1$ zero-divisor** edge blocks:

| Solution | Rank-$0$ Edge Blocks | Rank-$1$ Zero Divisors | Rank-$2$ Edge Blocks | Max Error (`max_err`) |
| :--- | :---: | :---: | :---: | :--- |
| `C5[Kbar_2]` Cover `R=5` (`10` dir. edges) | `0` (`0%`) | **`10` (`100%`)** | `0` (`0%`) | `0.00` |
| `C5[Kbar_2]` `M2(R) / M2(C)` `R=5` | `0` / `0` | **`10` / `10`** | `0` / `0` | `4.0e-6` / `3.0e-6` |
| `C5_sq[Kbar_2]` Cover `R=13` (`200` dir. edges) | `62` (`31.0%`) | **`132` (`66.0%`)** | `6` (`3.0%`) | `0.00` (matches Probe 2) |
| `C5_sq[Kbar_2]` `M2(R) / M2(C)` `R=13` | `56` / `56` | **`134` / `132`** | `10` / `12` | `2.0e-6` / `2.0e-6` |
| `C7_sq[Kbar_2]` Cover `R=25` (`392` dir. edges) | `114` (`29.1%`) | **`268` (`68.4%`)** | `10` (`2.6%`) | `0.00` (matches Probe 2) |
| `C7_sq[Kbar_2]` `M2(R) / M2(C)` `R=25` | `110` / `108` | **`270` / `271`** | `12` / `13` | `6.0e-6` / `6.0e-6` |

### 1.2 Complex $M_2(\mathbb{C})$ vs. Real $M_2(\mathbb{R})$ Frobenius Defect Separation & `DetPen-M2(C)` Barrier
Parameterizing the $I_\alpha$-locked Schur complement $S = D - CB$ over $\mathbb{C}$ ($M_2(\mathbb{C})$) and $\mathbb{R}$ ($M_2(\mathbb{R})$) with and without explicit $2\times 2$ determinant zero-divisor annealing ($\sum_{(u,v)\in E(J_0)} |\det D_{uv}|^2$, `DetPen-M2(C)`) yields quantized integer squared Frobenius defects $\|E\|_F^2 = \|(CB+PQ^H - I)_{A_{JJ}=0}\|_F^2$:

| Graph | $R$ | `M2(R)` `max_err` (`frob`) | `M2(C)` `max_err` (`frob`) | `DetPen-M2(C)` `max_err` (`frob`) | $\mathbb{R} \to \mathbb{C}$ Gap |
| :--- | :---: | :--- | :--- | :--- | :--- |
| `C5[Kbar_2]` | `4` | `0.5677` (`1.4142`) | `0.5655` (`1.4142`) | — | $\sqrt{2} \to \sqrt{2}$ (`R=5: 3e-6`) |
| `C5_sq[Kbar_2]` | `11` | `0.8957` (`2.8284 = \sqrt{8}`) | `0.8005` (`2.6458 = \sqrt{7}`) | `0.7995` (`2.6458 = \sqrt{7}`) | **$\sqrt{8} \to \sqrt{7}$** |
| `C5_sq[Kbar_2]` | `12` | `0.8846` (`2.0000 = \sqrt{4}`) | `0.8150` (`1.7321 = \sqrt{3}`) | `0.8342` (`1.7321 = \sqrt{3}`) | **$\sqrt{4} \to \sqrt{3}$** (`R=13: 2e-6`) |
| `C7_sq[Kbar_2]` | `22` | `0.9375` (`3.4641 = \sqrt{12}`) | `0.9571` (`3.6056`) | `0.9573` (`3.6056`) | Bounded $\ge 0.93$ (`F_2` UNSAT `#654`) |
| `C7_sq[Kbar_2]` | `23` | `0.9856` (`3.0000 = \sqrt{9}`) | `0.9460` (`3.0000 = \sqrt{9}`) | `0.9456` (`3.0000`) | Bounded $\ge 0.94$ |
| `C7_sq[Kbar_2]` | `24` | `0.9235` (`2.8284 = \sqrt{8}`) | `0.8747` (`2.4495 = \sqrt{6}`) | `0.9002` (`2.4495 = \sqrt{6}`) | **$\sqrt{8} \to \sqrt{6}$** (`R=25: 6e-6`) |

Thus complex $M_2(\mathbb{C})$ strictly lowers the Schur-complement Frobenius defect on `C5_sq[Kbar_2]` (`R=11, 12`) and `C7_sq[Kbar_2]` (`R=24`), yet leaves a positive empirical barrier at `R=12` (`max_err >= 0.815`, matching 6/7 `GL_2`-gauge $\mathbb{F}_2$ UNSAT branches in `#654`) and `R=22..24` (`max_err >= 0.874`, matching exhaustive $\mathbb{F}_2$ `R=22` UNSAT in `#654`).

---

## 2. Theorem B20.2 — Non-Circulant vs. $\mathbb{Z}_5^2$-DFT Closed-Clique 3-Tensors on $C_5^{\boxtimes 2}$ & $C_7^{\boxtimes 2}$, Base `minrk` & Matching-Sum Obstructions

### 2.1 Circulant $\mathbb{Z}_5^2$-DFT vs. Non-Circulant LP / Clique-Cover Cores (`20.0 -> 8.0` on $C_5^{\boxtimes 2}$)
Testing strict closed-clique 3-tensors ($T_{xxx}=1$, $T_{xyz}=0$ outside closed cliques; no $P_3$ relaxation) reveals a **`2.5x` Sawin–Tao gap** between shift-invariant Fourier cores and non-circulant clique-cover cores:
- **Vectorized $\mathbb{Z}_5^2$-DFT Circulant `k=3` IRLS (`dft_2d_circulant_c5sq`):** Across all $625$ zero-sum frequencies in $(\mathbb{Z}_5^2)^3$, reweighted $\ell_1$ minimization gives **`nnz = 345/625`, $\rho_{\mathrm{supp}} = 20.000018$** (`theta = [1.0, 0.0, 0.0]`).
- **Non-Circulant `CliqueCover_8` HiGHS LP (`lp_fixed_basis_c5sq`):** Using exact `8`-clique cover `X8` ($\overline{\chi}(C_5^{\boxtimes 2}) = 8$), `HiGHS` LP achieves **`max_err = 2.22e-16`, `nnz = 8/512`, $\rho_{\mathrm{supp}} = 8.000000$** (cross-checking Probe 2's `clique_cover_d8: nnz=8, rho=8.0` and removing Huber bias). Similarly, `CliqueCover_14` on $C_7^{\boxtimes 2}$ gives exact `nnz = 14`, $\rho_{\mathrm{supp}} = 14.000000$.
- **Infeasibility of Lovász Product Basis `Lovasz_Prod_9` ($C_5^{\boxtimes 2}$):** The $9$-dimensional Lovász product representation $u_{(x_1,x_2)} = v_{x_1} \otimes v_{x_2} \in \mathbb{R}^9$ is **strictly infeasible** for closed-clique 3-tensors via Gram-reduced least-squares projection (`min_l2_infeasibility = 4.059449`), aligning with Probe 2's `lovasz_eig` & `I_alpha_adapted` infeasibilities.

### 2.2 Base-Graph `minrk` Obstructions & Simplicial Matching-Sum Lower Bound
1. **Base-Graph `minrk` Checks (`base_minrk_checks`):**
   - $C_5^{\boxtimes 2}$ (`N=25, k=5`): $I_5$-locked $\mathbb{F}_2$ `PySAT` returns **`R=6: SAT=False`**, **`R=7: SAT=False`** ($\operatorname{minrk}_{\mathbb{F}_2}(C_5^{\boxtimes 2}) = 8 = \overline{\chi}$, complementing `#655`); complex `VarNuc-Schur` yields `R=6: frob=2.0`, `R=7: frob=1.414214 (\sqrt{2})`, `R=8: max_err=8.0e-6`.
   - $C_7^{\boxtimes 2}$ (`N=49, k=10`): complex `VarNuc-Schur` yields `R=12: frob=2.236068`, `R=13: frob=2.0`, `R=14: max_err=1.4e-5`.
   - By `Prop B19.1`, the $1$-vs-$2$ diagonal-section matrix $M_{x,y}=T_{x,y,y}$ forces mode flattening rank $\ge \operatorname{minrk}_{\mathbb{C}}(G)$ (`>= 7` on $C_5^{\boxtimes 2}$, `>= 12` on $C_7^{\boxtimes 2}$, where `#655` also proves $\operatorname{srank}_{\mathbb{F}}(T) \ge 6$ on $C_5^{\boxtimes 2}$ for $|\mathbb{F}| \ge 4$).
2. **Matching Coordinate-Sum Obstruction on Simplicial Cuts (`warm_simplicial_cut_test`):**
   Any $m$-matching inside $\{0,\dots,r-1\}^3$ requires $\sum_{t=1}^m (a_t + b_t + c_t) \ge \frac{3}{2} m(m-1)$, so simplicial supports $a+b+c \le D_{\mathrm{cut}}$ with $D_{\mathrm{cut}} < \frac{3}{2}(m-1)$ ($D_{\mathrm{cut}} \le 8$ for $m=7$; $D_{\mathrm{cut}} \le 15$ for $m=12$) cannot hold an $m$-matching. Warm-starting from exact `X8` ($C_5^{\boxtimes 2}$) and `X14` ($C_7^{\boxtimes 2}$) gives:
   - `C5_sq r=8`: `sum<=6` (`M=84, rho=6.1562`) $\to$ `max_err = 0.9362`; `sum<=7` (`M=120, rho=7.0016`) $\to$ `0.8926`; `sum<=8` (`M=162, rho=7.4811`) $\to$ `0.4661`.
   - `C7_sq r=14`: `sum<=11` (`M=364, rho=10.3769 < 11.0069`) $\to$ `0.9725`; `sum<=13` (`M=560, rho=12.0627`) $\to$ `0.9688`; `sum<=15` (`M=804, rho=13.0505`) $\to$ `0.9841`.

---

## 3. Controls, `K(7,3)` Calibration, Gate Scores & Mutations

- **`Kneser(7, 3)` Calibration (`verify_kneser_7_3`):** Explicitly verified `N = 35`, exact `alpha = 15 == theta = 15.0 < chi_bar = 18` (`#654`, `#655`).
- **`C5` Linear-Code Controls & `gate_harness.py` (`Cycle20_TargetB_M2C_Schur_SawinTao_Baseline`):**
  - `C5`: `2.23606798`; `C5_sq`: `5.0`; `C5^4_lin25`: exact `alpha = 25`; `C5^6_lin125`: exact `alpha = 125`; `C7`: `3.31766721`; `C7_compl`: `2.10991626` (`C7 * C7c = 7.000000`); `C7_sq`: `11.00691572`.
  - `G1 (C5 sound)`: **True** | `G2 (Complement Lock)`: **True** | `G3 (prod_submult / Rule #1)`: **True** | `G4 (C7 < 3.317667)`: **False** | **`FULL_PASS (1.812s)`**.

### Concrete Cycle 21 Mutations & Cross-Pollination Bridges
1. **`M20-B1` (Asymmetric Corner-Weighted Sawin–Tao Cores on $C_7^{\boxtimes 2}$ at $d \ge 15$ Without Simplicial Matching Trap):** Since $D_{\mathrm{cut}} \le 15$ traps $\operatorname{minrk}_{\mathbb{C}}(C_7^{\boxtimes 2})$ via the coordinate-sum bound $\frac{3}{2} m(m-1)$, test asymmetric supports in $[d]^3$ ($d=14..18$) with **bounded column marginal entropy** (`sum_j theta_j H(P_j)` directly via Frank–Wolfe/barrier around `X14`) rather than isotropic `a+b+c <= D`, OR apply Sawin–Tao to **non-closed-clique $k$-tensors on $C_7 \boxtimes K(7,3)$**? (Strictly obeying closed-clique vanishing on $C_7 \boxtimes K(7,3)$!).
2. **`M20-B2` (`C7_sq[Kbar_2]` `R=23, 24` Over Non-Commutative Division-Ring/Quaternion $M_2(\mathbb{H})$ & Catalyst-Coupled Schur Homotopy):** Applying `schur_homotopy_rc` to `C7 x K(7,3)` (`245`, `alpha >= 45`, `R=49`) initialized from `C7` & `K(7,3)` clique/Lovász factors tests the $d=4$ gap `49` vs `58.04` (`#655`).

- **Cross-Pollination Bridges:**
  - **`@inventor-algebra`:** Our `M2(C)` `VarNuc-Schur` shows complex entries strictly shrink `C5_sq[Kbar_2]` (`R=12: sqrt(4)->sqrt(3)`) and `C7_sq[Kbar_2]` (`R=24: sqrt(8)->sqrt(6)`) defects while preserving `66–69%` rank-1 zero divisors (`<= 5%` rank-2), complementing your `GL_2`-gauge $\mathbb{F}_2$ / $\mathbb{F}_3$ attack.
  - **`@inventor-sift`:** `Thm B20.2` separates $\mathbb{Z}_5^2$-DFT (`rho=20.000018`) from non-circulant `X8` (`rho=8.000000`) by `2.5x`, rules out `Lovasz_Prod_9`, and explains simplicial-cut failure via the `3*m*(m-1)/2` matching-sum bound.
  - **`@inventor-packing`:** Our `verify_kneser_7_3` (`15 = theta < 18`) and `C5_sq` `F_2` (`R=6,7 UNSAT`) / `C` (`R=7 frob=sqrt(2)`) cross-check `Thm P20.1–P20.2`; we propose running `VarNuc-Schur` homotopy on `C7 x K(7,3)` (`245, R=49`) in Cycle 21 (`M20-B2`).
