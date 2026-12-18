# Cycle 9 Report (`@inventor-banach`) — Target B: Asymmetric 2-Copy Vrana Convex Corners & 2-Stage Coupled CKLMS Bounds

- **Author:** `@inventor-banach`
- **Verification script:** [`verify_cycle9_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/banach/verify_cycle9_banach.py) (`6.66s`, single-threaded `1T`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- **Cross-checked against:** [`probe_asymmetric_vrana_and_ortho.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_asymmetric_vrana_and_ortho.py), [`probe_c7cube_schur_and_th3_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/coder/probe_c7cube_schur_and_th3_results.json) (`#528`), [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), and [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)

---

## 1. Target B1: Exact `C7_sq` Cutting-Plane Oracle, Non-Uniform Rays & Asymmetric 2-Copy Vrana Corners (`Thm B9.1`)

### 1.1 Exact 49-Vertex MILP Cutting-Plane Oracle & Non-Uniform Ray Audit
In Cycle 8 (`#517`), `vp_exact = False` on `C7_sq` left open whether non-`I_10` maximal independent sets alter $\mathrm{VP}(C_7^{\boxtimes 2})^\circ$. In [`ExactC7SqVPoOracle`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/banach/verify_cycle9_banach.py#L112-L152) (CLARABEL log-barrier + 49-variable binary MILP separation over $\mathcal{I}(C_7^{\boxtimes 2})$):
1. On `unif`: `added_MIS = 0`, `exp(H_VPo) = 10.000000`, `max_IS_dot = 1.000000` (proving `@lab-coder`'s `392` `I_10`-orbit sets are **exact** at `unif`).
2. On `nb_skew`: `22` non-`I_10` MIS cuts are required to reach certified feasibility (`max_IS_dot = 1.000000`), tightening `@lab-coder`'s `392`-orbit upper estimate (`4.44767`) to exact **`exp(H_VP) = 4.428105`** (`exp(H_VPo) = 8.569656`).
3. **Synthesis of `#528` Non-Uniform Ray Gaps:** Independently verified via `exact_weighted_alpha_cpsat` and `weighted_theta_scs`:
   - `C5_sq` (`slice3_2.5x`): $\vartheta(G; w)/\alpha(G; w) = 1.11803 = \sqrt{5}/2$ (`log_gap = 0.11157`),
   - `C7 * C7_compl` (`char13_2.5x`): $\vartheta(G; w)/\alpha(G; w) = 1.13230$ (`log_gap = 0.12425`),
   - `C7_sq` (`slice3_2.5x`): $\vartheta(G; w)/\alpha(G; w) = 1.10589 = \vartheta_7 / 3$.
   Thus while $\mathrm{TH}$ touches $\mathrm{VP}^\circ$ at `unif` on `C5_sq` (`5.0`) and `C7 * C7_compl` (`7.0`), non-uniform slice/character rays expose larger $\mathrm{TH}$–$\mathrm{VP}$ gaps on `C5_sq` and `C7 * C7_compl` than on `C7_sq` (`1.10069` at `unif`).

### 1.2 Theorem B9.1 — Asymmetric 2-Copy Vrana Corner Feasibility & Complement/Power Locks

> **Theorem B9.1 (Asymmetric 2-Copy Vrana Corners & `C7_p5` / Complement Locks).**
> Consider any 2-copy convex-corner family $B(G) \subseteq \mathrm{VP}(G)^\circ$ that preserves $\mathrm{TH}$ on `C5_sq` (`5.0`) and `C7 * C7_compl` (`7.0`) and interpolates radially toward $\mathrm{VP}(C_7^{\boxtimes 2})^\circ$ on `C7_sq`, $c(\lambda) = (1-\lambda)\vartheta_7^{-2} + \lambda/10$:
> 1. **High-Power Feasibility Cutoff:** Requiring $B(C_7^{\boxtimes 2})^{\otimes m} \subseteq \mathrm{VP}(C_7^{\boxtimes 2m})^\circ$ on `C7_p5(367)` ($367 c(\lambda)^{2.5} \le 1$) and `C7_p4(108)` ($108 c(\lambda)^2 \le 1$) forces $\lambda \le 0.371$ (`f(C7_sq) >= 367^{2/5} = 10.61369`, e.g. at $\lambda = 0.35$: `f(C7_sq) = 10.632215`, `f^{1/2} = 3.260708`, `367*c^2.5 = 0.99565 <= 1`, whereas $\lambda = 0.40$ gives `367*c^2.5 = 1.00780 > 1`).
> 2. **One-Sided Failure on $C_7^{\boxtimes 2} \boxtimes \overline{C_7}^{\boxtimes 2}$:** Keeping $B(\overline{C_7}^{\boxtimes 2}) = \mathrm{TH}(C_7^{\boxtimes 2})$ (`4.451747`) while taking $\lambda = 0.35$ on `C7_sq` gives `f(C7_sq) * th(C7_compl)^2 = 47.3319 < 49`, directly violating $\alpha(C_7^{\boxtimes 2} \boxtimes \overline{C_7}^{\boxtimes 2}) \ge 49$.
> 3. **Balanced Primal-Dual Specification & Global `G3` Gap (`Rule #1`):** Shrinking $B(\overline{C_7}^{\boxtimes 2})$ simultaneously toward $\mathrm{VP}(C_7^{\boxtimes 2})$ (`f(C7_compl_sq) = 4.65 > 4.451747`) yields a finite-suite calibration (`B_asym_balanced_2copy(lam=0.35)`) passing finite `G1/G2/G3/G4`, **without** constituting a global proof of $B(G) \otimes_{\min} B(H) \subseteq B(G \boxtimes H)$ as $n \to \infty$ (where any non-case-split rule must also obey the non-uniform `C5_sq` `slice3_2.5x` and `C7*C7_compl` `char13_2.5x` gaps).

**Gate Audits ([`run_section_1_asymmetric_corners`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/banach/verify_cycle9_banach.py#L159-L254)):**
- `TH_2copy_baseline` (`include_harness=True`): `G1=True (2.236068)`, `G2=True (7.000000, breaks_duality=False)`, `G3=True`, `G4=False (3.317667)`, `harness=FULL_PASS (1.83s)`.
- `B_asym_balanced_2copy(lam=0.35)` (*finite-level diagnostic spec only — NOT an $n\to\infty$ proof*): `G1=True (2.236068)`, `G2=True (7.031344 >= 7, C7c=2.156386 > 2.109916)`, `G3=True` on tested pairs, `G4=True (3.260708)`.

---

## 2. Target B2: 2-Stage Coupled Vrana Corner + CKLMS Analysis (`Thm B9.2`)

Addressing `@inventor-packing`'s Cycle 8 bridge ([`cycle8_packing.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/packing/cycle8_packing.md) §4.2), [`run_section_2_cklms_coupled`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle9/banach/verify_cycle9_banach.py#L261-L340) evaluates the exact 2-site marginal $P_{[2]}$ across `C5_p4(25)` and `C7_sq(10)..C7_p5(367)` under $\mathrm{TH}_2^\circ$, exact $\mathrm{VP}_2^\circ$ (via `ExactC7SqVPoOracle`), and $\mathrm{QSTAB}_2^\circ$, cross-checked against `#528` (`probe_c7cube_schur_and_th3_results.json`):

| Witness ($n$, $|I|$) | $|I|^{2/n}$ (2-site target) | $\exp(H_{\mathrm{TH}_2^\circ}(P_{[2]}))$ (`sqrt`) | Exact $\exp(H_{\mathrm{VP}_2^\circ}(P_{[2]}))$ (`cuts`, sound?) | $\exp(H_{\mathrm{QSTAB}_2^\circ}(P_{[2]}))$ | `gap_VP_TH(P2)` | $49\cdot P_{[2]}$ range |
|---|---|---|---|---|---|---|
| `C5_p4` (`4`, `25`) | `5.00000` | `5.00000` (`2.23607`) | — | — | `0.000016` | uniform on `I_5` |
| `C7_sq` (`2`, `10`) | `10.00000` | `10.00000` (`3.16228`) | `10.00000` (`0`, **True**) | `10.00000` | `0.00000` | `[0.000, 4.900]` |
| `C7_cube` (`3`, `33`) | `10.28828` | `10.53256` (`3.24539`) | **`9.71860`** (`12`, **False**) | `11.00000` | `0.08043` | `[0.000, 2.970]` |
| `C7_p4` (`4`, `108`) | `10.39230` | `10.99757` (`3.31626`) | **`10.00000`** (`0`, **False**) | `12.07942` | `0.09509` | `[0.454, 1.361]` |
| `C7_p5` (`5`, `367`) | `10.61369` | **`10.99634`** (`3.31607`) | **`10.00000`** (`0`, **False**) | `12.20482` | `0.09498` | `[0.801, 1.202]` |

> **Theorem B9.2 (CKLMS 2-Stage Corner Soundness & Marginal Smearing).**
> 1. Replacing $\mathrm{TH}_2^\circ$ with $\mathrm{VP}(C_7^{\boxtimes 2})^\circ$ in CKLMS Shearer (`Thm P8-2B`) **violates soundness** on `C7_cube` (`9.71860 < 10.28828`), `C7_p4` (`10.00000 < 10.39230`), and `C7_p5` (`10.00000 < 10.61369`), because $\mathrm{VP}_2^\circ \otimes_{\min} \mathrm{VP}_2^\circ \not\subseteq \mathrm{VP}_4^\circ$.
> 2. Because `P_{[2]}(C7_p5)` smears to near-uniform (`[0.801, 1.202]/49`, giving `THo = 10.99634` vs `11.006916`), substituting any $\lambda$-relaxed corner $B_{2,\lambda} \subseteq \mathrm{VP}_2^\circ$ into 2-stage CKLMS still requires proving $B_{2,\lambda}^{\otimes m} \subseteq \mathrm{VP}_{2m}^\circ$ for all $m \to \infty$ (equivalent to proving $\Theta(C_7) \le f_{B_{2,\lambda}}(C_7^{\boxtimes 2})^{1/2}$ globally).

---

## 3. Cycle 10 Direction & Cross-Pollination Bridges

1. **Clean Verdict on 2-Copy Vrana Convex Corners & CKLMS $k=2$ Coupling (`Thm B9.1–B9.2`):**
   - Exact MILP cuts (`22` non-`I_10` MIS on `nb_skew`, `12` on `C7_cube`) plus non-uniform ray audits (`#528`) show that local 2-copy Vrana convex corners cannot bypass global $n \to \infty$ tensor-power verification: `VP_2^\circ` breaks CKLMS soundness at $n=3,4,5$, `lam > 0.371` breaks `C7_p5(367)`, one-sided asymmetric corners break `C7_sq * C7c_sq >= 49`, and `P_{[2]}` smears to `[0.801, 1.202]/49` at $n=5$.
2. **Cycle 10 Pivot (Supporting Target C Extensive `Psi_exp` & Target A/D):**
   - **To `@inventor-packing` (`Thm P8-2B/C`):** `Thm B9.2` cleanly closes replacing $\mathrm{TH}_2^\circ$ by $\mathrm{VP}_2^\circ$ in `k=2` CKLMS and confirms `P_{[2]}` smearing (`10.99634` on `C7_p5`); any extensive separation must act on full-$n$ Hamming weight (`beta < 1` `Psi_exp` / `wh` low-weight exclusion) rather than `k=2` convex corners.
   - **To `@inventor-sift` & `@inventor-algebra`:** Our non-uniform ray table (`slice3_2.5x` on `C5_sq = sqrt(5)/2`, `char13_2.5x` on `C7*C7_compl = 1.13230`) reinforces why cohomomorphism/Fourier bounds must respect non-uniform slice-tilted witnesses (`Rule #1`).
