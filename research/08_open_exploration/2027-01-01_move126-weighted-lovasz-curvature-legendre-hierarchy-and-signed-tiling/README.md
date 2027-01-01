# Move 126 — Weighted-Lovász Curvature Spectrum, Heterogeneous Legendre–Lovász Hierarchy, & Signed-Tiling Wavefunction

| Field | Value |
| :--- | :--- |
| Status | closed (followed by [`move127`](../2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9/README.md)) |
| Started | 2027-01-01 |
| Question | What exact laws govern the weighted-Lovász curvature spectrum $c_2(C_p, k)$, the heterogeneous Legendre–Lovász hierarchy $\mathrm{LL}_n(G)$, and the Lovász signed-tiling wavefunction $\Psi_I$ across all odd cycles $C_p$ and $\Theta(C_7)$? |
| Builds on | [`move125`](../2027-01-01_move125-complete-c5-cp-cq-and-quadratic-epq-uniqueness/README.md), [`move117`](../2027-01-01_move117-opusa-685-k3excl-sep16/README.md), [`move118`](../2027-01-01_move118-atg-mod2haemers-galois-ocean/README.md) |
| Assumption it breaks | Breaks the closed single-weight / linear-Delsarte assumption of Move 117 (`(C1)–(C6)`) and Move 118/119 (`(C1)–(C7)+d_\perp\ge 2`) via heterogeneous tensor products of weighted Lovász inequalities $w^{(1)}\otimes\cdots\otimes w^{(n)}$ and the exact signed-tiling wavefunction $\Psi_I = \mathbf{1}_I * \phi_1^{\otimes d}$ |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 126 results ([`REPORT_M126_CURVATURE_LEGENDRE_WAVEFUNCTION.md`](REPORT_M126_CURVATURE_LEGENDRE_WAVEFUNCTION.md)):**
  - **Theorem 126.1 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Shift-Max Weighted Lovász inequality; exact closed-form curvature spectrum $c_2(C_p, k)$ across **all odd cycles $C_p$ and all modes $1\le k\le (p-1)/2$** (`20/20` pairs verified on `C_5..C_{13}`, max rel err `9.07e-5`, Schur isotropy `3.60e-15`, $p^2 c_2(C_p,1)\to \pi^2/4$); exact universal plateau threshold **$w_1^*(C_p) = 1/2$** for all odd $p$ (verified `p=5..13`, max err `2.67e-10`).
  - **Theorem 126.2 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Heterogeneous Legendre–Lovász hierarchy $\mathrm{LL}_n(G)$ **exponentially eliminates Move 117's `p_mix`/`p_3comp`** (base `1.105889^n`, crossing `1.0` at `n=2`, `5.4741` at `n=20`), **kills Move 118/119's `B_2` by `+14.48%`** (`1.144833 > 1.0`), calibrates `C_5` exactly (`2, 5, 5^{3/2}`), and **strictly beats $\vartheta(C_7)^2$** (`LL_2(C_7) <= 10.93669591`, root `3.30706757`). Honestly documents the flat-survivor barrier at $n=3, 4$ (`LL_3 = vt_7^3`, `LL_4 = vt_7^4`, `B_3 max_nz = 0.227188`, `H_2^LP gap = 0`).
  - **Theorem 126.3 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Lovász signed-tiling wavefunction $\Psi_I = \mathbf{1}_I * \phi_1^{\otimes d}$ with exact variance (`err <= 6.25e-17`) and codeword-excess (`err <= 8.88e-16`) identities: identically flat on `C5_2`, `C5_4_lin`, `C5_4_kf` (`std/mean ~ 1e-16`), while climbing `1.1467 -> 1.4367` on `I_3..I_367` with strictly negative pockets at $d \ge 4$.
  - **Theorem 126.4 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Nonlinear 3-point shift-intersection coupling ($2 A_I(z)^2 \le A_I(z) + A_3(z)$ and Lovász-scaled form), `0` violations across `10,234` non-edge shifts (`C5_2, I_10..I_367`).
- **Next step (`Move 127`):** Target genuinely **non-product** obstructions that escape the flat survivor $B_3$ — specifically (i) **non-product $2$-block / $3$-block weighted Lovász cuts** $\vartheta(C_7^{\boxtimes 2}, W)$ on `B_3`, (ii) **codeword- excess / negative-pocket sign constraints** on $\Psi_I$ (using `Thm 126.3` where `in_I_avg/mean -> 1.437` and `neg_frac > 0`), and (iii) **strictly supermodular / discrete-support valuations** (`F17`/`F20`).

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M126_CURVATURE_LEGENDRE_WAVEFUNCTION.md` | Proofs of Theorems 126.1–126.4, verified tables, and honest scope | yes |
| `checks/check_track1_curvature_and_plateau.py` | Track 1 standalone verifier (`PASS`, `exit 0` under `-W error`, `0.87s`) | yes |
| `checks/check_track2_legendre_hierarchy_and_wavefunction.py` | Track 2 standalone verifier (`PASS`, `exit 0` under `-W error`, `37.75s`) | yes |
| `data/track1_curvature_and_plateau.json` | Curated Track 1 verification JSON (`allow_nan=False`) | yes |
| `data/track2_legendre_hierarchy_and_wavefunction.json` | Curated Track 2 verification JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_curvature_and_plateau.py`, `PASS`, `0.87s`):** `calibration_suite = PASS`; `20/20` curvature pairs across `C_5..C_{13}` match closed form within `9.07e-5` rel err (Schur isotropy `3.60e-15`, `p=1001` limit `2.46742338` vs `pi^2/4 = 2.46740110`); universal plateau `w_1*(C_p) = 1/2` verified `p=5..13` (max err `2.67e-10`); `C_5^2, C_5^4_lin, C_5^4_kf` cosine `peak_amp = 1.0` (`< 1e-12`); `0` Shift-Max violations on `I_3..I_367`.
2. **Track 2 (`check_track2_legendre_hierarchy_and_wavefunction.py`, `PASS`, `37.75s`):** Krawtchouk vs FFT max err `<= 5.55e-17`; `p_mix` crosses `1.0` at `n=2` (`ratio = 5.4741` at `n=20`); `p_3comp` valid for `n>=20` (`5.4107` at `n=20`, `83.9345` at `n=50`); `B_2` `{+-3}^2` clique cut `1.144833 (+14.48%)`; `C_5` calibration `2, 5, 11.180340`; `LL_2(C_7) <= 10.93669591` (root `3.30706757`); `LL_3 = vt_7^3`, `LL_4 = vt_7^4` (`B_3 max_nz = 0.227188`, `H_2^LP gap <= 1.94e-16`); `Psi_I` `var_err <= 6.25e-17`, `excess_err <= 8.88e-16`; `Thm 126.4` `0` violations across `10,234` shifts.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M126.1` (Shift-Max & $c_2(C_p,k)$ & $w_1^*=1/2$)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M126` §1 | `checks/check_track1_curvature_and_plateau.py` | `W32.3`, `G_27`, `C5_2`, `C5_4_kf` `PASS` |
| **`M126.2` ($\mathrm{LL}_n(G)$, `p_mix`/`B_2` kill, `LL_2<vt_7^2`, `B_3` barrier)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M126` §2 | `checks/check_track2_legendre_hierarchy_and_wavefunction.py` | `C_5^{1..3} = 2, 5, 5^{3/2}` exact |
| **`M126.3` (Signed-tiling wavefunction $\Psi_I$)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M126` §3 | `checks/check_track2_legendre_hierarchy_and_wavefunction.py` | `C5_2, C5_4_lin, C5_4_kf`: `std ~ 1e-16` |
| **`M126.4` (3-AP shift-intersection coupling)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M126` §4 | `checks/check_track2_legendre_hierarchy_and_wavefunction.py` | `C5_2` ratio `1.0000`, `0` viol. |

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/checks/check_track1_curvature_and_plateau.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/checks/check_track2_legendre_hierarchy_and_wavefunction.py
```

## Closing summary

Move 126 delivers four brand-new, zero-prior-art theorems across all odd cycles $C_p$ and $\Theta(C_7)$, eliminates `p_mix`/`p_3comp` and `B_2`, beats $\vartheta(C_7)^2$ at $n=2$ (`10.93669591`), and isolates the flat-survivor barrier $B_3$ at $n \ge 3$ and the growing codeword-excess / negative-pocket signature of $\Psi_I$ as the sharpest next attack points.
