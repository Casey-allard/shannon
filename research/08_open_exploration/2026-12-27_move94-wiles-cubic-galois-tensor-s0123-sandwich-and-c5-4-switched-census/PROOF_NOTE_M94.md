# Move 94 Proof Note — Cubic Galois 3-Tensor $N_{\mathrm{tr}}(I)$, Pairwise `S_{01}/S_{02}/S_{03}` $\tau_7$-Sandwich, $C_7^{1..8}$ Bispectrum & Additive Energy, and Exhaustive 2,330-Code $C_5^4$ Census

**Status:** Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**. This move makes **zero** claim of closing $\Theta(C_7)$. It runs purely under the non-relaxation Wiles contradiction program (`0` SDPs, `0` LPs, `0` Parrilo, `0` RLT, `0` `cvxpy`/`scipy`/`np.linalg`, `0` product-matrix operations, `16,905` AST nodes / `0` violations, `OVERALL: PASS 5/5`).

---

## 1. Prior-Art Attribution

- **Prior art (NOT claimed as new here):**
  - Chiral bispectrum `imag_frac` on $C_5^2, C_7^2, C_7^3$: first measured in `research/01_spectral_and_upper_atlas/c7_new_math/cycle1/algebra/cycle1_algebra.md`.
  - $\operatorname{minrk}_{\mathbb{F}}(C_7^2) \ge 12$: Bucket 28 / `ShannonC7/`.
- **NEW in Move 94:** Exact 343-triple $\overline{T}_{\mathrm{Gal}}$ classification + global $T_1^{\otimes d}$ verification, $C_5$ $T_{\mathrm{Gal}}^{(5)} = -J_5$ contrast, exact pairwise `S_{01}/S_{02}/S_{03}` $\mathbb{Q}(s)$ proofs + $\tau_7$-sandwich + exact 4-term $\sum_x W_I(x)$ identity, $d = 1..8$ (`5.76M` vertices) cubic Galois & additive-energy census, and complete 100% zero-truncation census of **all `2,330`** switched character-free 25-ISs in $C_5^4$ (which permanently kills bispectrum chirality and `|I-I| != |I+I|` as $C_5$-vs-$C_7$ separators).

---

## 2. Exact Theorems (`m94a`)

### Theorem 94-1a — Exact 1D Cubic Galois 3-Tensor $\overline{T}_{\mathrm{Gal}}$ & $C_5$ Contrast
- Over $\mathbb{Z}_7$, averaging $T_1(a,b,c) = \sum_{x \in \mathbb{Z}_7} K(u_1)_{xa} K(u_2)_{xb} K(u_3)_{xc}$ over all $6$ permutations $\pi \in S_3$ (`e_1=2, e_2=-1, e_3=-1`) yields **exact** rational values across all $7^3 = 343$ triples:
  - `7` diagonal triples `(a,a,a)` $\to -1$,
  - `42` dist-2 pairs (`(0,0,2)` etc.) $\to -1$,
  - `42` dist-1 pairs (`(0,0,1)` etc.) $\to +\frac{1}{3}$,
  - `42` consecutive triples (`(0,1,2)` etc.) $\to -\frac{1}{3}$,
  - `210` triples containing a dist-3 pair $\to 0$.
- **Exact Global Correction (Honesty Check):** Because the $S_3$ Galois action is global across all $d$ coordinates, the exact identity is $\sum_x v_1(x) v_2(x) v_3(x) = \sum_{a,b,c \in I} T_1^{\otimes d}(a,b,c) = (-1)^d N_{\mathrm{tr}}(I) \in \mathbb{Z}$ (`0` residual in $\mathbb{Q}(s)$ on $I_3 \to 15$, $I_{10} \to 62$, $I_{33} \to 699$), whereas the naive factored tensor $\overline{T}_{\mathrm{Gal}}^{\otimes d}$ matches at $d=1,2$ (`15, 62`) and **diverges at $d=3$** (`593/9 != 699`).
- **Exact $C_5$ Contrast:** $T_{\mathrm{Gal}}^{(5)}(a,b) = \sum_{x \in \mathbb{Z}_5} K(u_1)_{xa} K(u_2)_{xb} = -J_5$ identically (`d=0,1,2` all equal `-1`).

### Theorem 94-1b — Pairwise `S_{01}/S_{02}/S_{03}` Proofs & 4-Term $\sum_x W_I(x)$ Identity
Verified with zero floats in $\mathbb{Q}(s)$ (`s = 2\cos(2\pi/7)`, `s^3 + s^2 - 2s - 1 = 0`):
- $K(u_1)K(u_2)$ vanishes on $k = \pm 2, \pm 3$ (`S_{01} = \{0,\pm 1\}`), giving the **all-$n$ $\tau_7$-sandwich** for $r_{12} = \frac{\sum_x v_1 v_2}{(\lambda_0^{(2)})^n |I|}$:
  $$\rho_n \;\le\; r_{12} \;\le\; \rho_n + \tau_7 (1 - \rho_n), \qquad \rho_n = \frac{|I|}{\vartheta_7^n},\; \tau_7 = 0.692021471630.$$
- $K(u_1)K(u_3)$ vanishes on $k = \pm 1, \pm 3$ (`S_{02} = \{0,\pm 2\}`), giving $|\sum_x v_1 v_3| \le (1.356896)^n |I|$.
- $-K(u_2)K(u_3)$ is **PSD**, distance-3 entry is identically `0`, vanishes on $k = \pm 1, \pm 2$ (`S_{03} = \{0,\pm 3\}`), and satisfies $\frac{\lambda_3^{(2)}\lambda_3^{(3)}}{\lambda_0^{(2)}\lambda_0^{(3)}} = u_2$ identically in $\mathbb{Q}(s)$, so $(-1)^n \sum_x v_2 v_3 = (\vartheta_7/7)^n \sum_{\xi \in S_{03}} u_2^{k_3(\xi)} |F_I(\xi)|^2 > 0$.
- $K(u_1)K(u_2) + K(u_1)K(u_3) + K(u_2)K(u_3) = I + 4A - C_2$ (distances `0: +1, 1: +4, 2: -1, 3: 0`). The exact 4-term integer identity $\sum_x W_I(x) = (-1)^d N_{\mathrm{tr}}(I) - (P_{12}+P_{13}+P_{23}) + \sum(v_1+v_2+v_3) - 7^d$ matches exact $\mathbb{Z}[u]$ norms with `0` error on $I_3$ (`0`), $I_{10}$ (`17`), and $I_{33}$ (`552`).

### Theorem 94-1c — Analytical Kill Ledger & $C_5^6$ `min_dual = 3` Calibration
- **Mode-ratio bypass of $K(u_2) \leftrightarrow K(u_1)$:** $\lambda_0^{(2)}/\lambda_0^{(1)} = 2.6039$, $\lambda_1^{(2)}/\lambda_2^{(1)} = 5.0489$, $|\lambda_3^{(2)}|/\lambda_1^{(1)} = 1.8019$ — explaining why `k_1`-heavy modes satisfy $K(u_2)$ without contradicting $K(u_1)$.
- **Non-circulant Hermitian inertia on $C_7$:** `5.0688` (`40` random starts, pure Jacobi); matching $K_2^{\oplus 3} \oplus K_1$ gives `4.0` (`SEALED`).
- **Tensor-power `avg k_3 / d`:** `I_3^3 -> 0.4036`, `I_{10}^2 -> 0.5000` (so Move 93's $C_7^8$ value `1.513/8 = 0.189` is consistent with $\Theta(d)$ rather than proving $O(1)$!).
- **$C_5^6$ `min_dual = 3` (`M=[[2,3,0],[0,2,4],[3,2,3]]`):** `max|v_1-1| = 4.44e-16`, `max|v_2-1| = 2.22e-16` across all `15,625` vertices, `124/124` duals in $S_{\mathrm{2col}}$, $E(I) = 125^3$, `|I-I| = |I+I| = 125`, `bispectrum_imag_frac = 0.0`.

---

## 3. $C_7^{1..8}$ Cubic Galois Census (`5.76M`, `0.275s` on 32c `wick`)

Max errors across all `d = 1..8`: `N_tr_int_err <= 8.94e-8`, `pair_rel_err <= 1.44e-13`, `sum_W_4term_err <= 5.48e-6`, `E_add_int_err <= 2.38e-7`.

| $d$ | $M$ | $N_{\mathrm{tr}}$ | `N_tr/dc` (`root`) | `B0_cubic%` | `r12` `[rho, upper]` | `P23/diag` | `sum_W` | `W+` | `E_add` | `E/M^2` (`E/rnd`) | `BSG` | `chir` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 15 | 3.889 (3.889) | +9.46% | 0.9386 [0.9042, 0.9705] | 1.9227 | 0 | 0.5000 | 19 | 2.11 (1.64) | 0.6801 | 0.00000 |
| 2 | 10 | 62 | 3.038 (1.743) | +5.95% | 0.9224 [0.9085, 0.9718] | 0.9467 | 17 | 0.6410 | 454 | 4.54 (2.22) | 0.6571 | 0.02029 |
| 3 | 33 | 699 | 6.672 (1.883) | -3.67% | 0.9117 [0.9037, 0.9703] | 1.3763 | 552 | 0.5677 | 11,281 | 10.36 (3.26) | 0.6686 | 0.00000 |
| 4 | 108 | 1,719 | 3.276 (1.345) | -10.57% | 0.8982 [0.8914, 0.9666] | 0.4294 | 9,344 | 0.6454 | 249,980 | 21.43 (4.41) | 0.6546 | 0.02807 |
| 5 | 367 | 83,582 | 28.419 (1.953) | +2.96% | 0.9158 [0.9131, 0.9732] | 2.0220 | 158,533 | 0.6659 | 6,674,267 | 49.55 (6.18) | 0.6609 | n/a |
| 6 | 1,120 | 379,958 | 31.818 (1.780) | +5.16% | 0.8459 [0.8399, 0.9507] | 1.2290 | 4,677,801 | 0.7420 | 56,326,096 | 44.90 (4.21) | 0.5419 | n/a |
| 7 | 3,686 | 4,885,746 | 80.344 (1.871) | +8.30% | 0.8461 [0.8332, 0.9486] | 1.7976 | 86,073,379 | 0.7560 | 1,871,432,138 | 137.74 (8.35) | 0.5998 | n/a |
| 8 | 12,143 | 62,725,076 | 201.952 (1.942) | +4.15% | 0.8365 [0.8273, 0.9468] | 2.8321 | 1,637,392,981 | 0.7155 | 38,051,304,563 | 258.06 (10.09) | 0.5905 | n/a |

---

## 4. Complete 2,330-Code Exhaustive Census of Switched $C_5^4$ 25-ISs (`19.24s` on 32c `wick`)

Zero truncation (`canonical_orbs = 14,224`, `fibered = 864`, `p1_nonfib_sols = 0`, `total_switched = 2,330`, `trunc = 0`):

- **100% Universal $C_5^4$ Laws (SURVIVE all 2,330 switched codes!):**
  - `all_v1_eq_1 = True` (`max_v1_err = 4.44e-16`),
  - `all_v2_eq_1 = True` (`max_v2_err = 8.88e-16`),
  - `all_s2col_100pct = True` (`304/304` or all nonzero modes live in `S_{2col}`),
  - `p1_nonfib_sols = 0` (every 25-IS sits in a fibered slice-0 orbit!).
- **Exact Distribution:** `max|F|` takes **only 3 values**: `{'15.0000': 64, '20.0000': 1946, '22.0636': 320}`. Additive energy `E_add` takes `11` distinct values in `[2809, 4625]` (`min_E = 2809 = 53^2`, `BSG = 0.467`, at `max|F| = 15.0`, `n_diff = n_sum = 209`, `bispectrum_imag_frac = 0.0`).
- **PERMANENT KILL of Bispectrum Chirality & `|I-I| != |I+I|` as $C_5$-vs-$C_7$ Separators:**
  - **`2,180 / 2,330` (`93.6%`)** switched $C_5^4$ 25-ISs have `|I - I| != |I + I|` (`|I-I| in [173, 279]`, `|I+I| in [138, 209]`) AND strictly nonzero chiral bispectrum imaginary energy!
  - `max_chiral_witness` (`idx = 4`): `max|F| = 22.0636`, `n_diff = 181`, `n_sum = 146`, `E_add = 3425`, exact **`bispectrum_imag_frac = 21000 / 146212 = 0.143627`** — **5.1× LARGER** than $C_7^4$'s `0.02807`!

---

## 5. Honest Verdict & Next Non-Relaxation Seams

- **Killed cleanly in Move 94:**
  - Chiral bispectrum `imag_frac > 0` and `|I - I| != |I + I|` (`cycle1_algebra.md` heuristic) — **dead** as $C_5$-vs-$C_7$ separators (`C_5^4` hits `0.1436`, `5.1×` $C_7^4$!).
  - Non-circulant Hermitian inertia on $C_7$ (`5.0688 > 3.3177`; matching `4.0`).
  - Factored $\overline{T}_{\mathrm{Gal}}^{\otimes d}$ (only equals $N_{\mathrm{tr}}$ at `d=1,2`; diverges at `d=3`: `593/9 != 699`).
  - Naive `avg k_3 = O(1)` claim (`I_3^3 -> 0.404 d`, `I_{10}^2 -> 0.500 d`).
  - `r12` upper bound alone (`r12` hugs `rho` closely from above: `0.8365` vs `rho = 0.8273` at $d=8$).
- **What STILL separates ALL $C_5^{2k}$ codes (all `2,330` switched $C_5^4$ + `C_5^6` `min_dual=3`) from $C_7^n$:**
  1. **Exact Galois constant-potential law:** $v_1 \equiv 1$ **and** $v_2 \equiv 1$ (`100%` `S_{2col}`) on **every** $C_5^{2k}$ optimal code vs. $C_7^n$ where $v_1 \ne 1$ on every $x \notin I$, `W_+` climbs **`0.500 → 0.756` (`0.716` at $d=8$)**, and `sum_W` grows super-linearly (`0 → 1.64 × 10^9`).
  2. **Additive energy / `BSG` exponent gap (`53^2` vs `258 M^2`):** Even in $C_5^4$, `min E/M^2 = 4.49` (`BSG = 0.467`) vs $C_7^4$'s `21.43` (`BSG = 0.655`) and $C_7^8$'s `258.06` (`BSG = 0.591`, `10.09×` random!). Investigate whether high-density $C_7^n$ codes ($M \ge (\vartheta_7 - \varepsilon)^n$) are forced to have `BSG -> 1` or high `W_+` bias, **OR** whether `E/M^2` just reflects $C_7^n$'s higher packing/ball-overlap geometry.
  3. **Global $T_1^{\otimes d}$ & `B_0`-cubic phase structure:** `N_tr / dc = 201.95` at $d=8$ (`1.94^d`), dominated by the PSD `S_{03}` slice (`P_23`), with `B_0`-cubic oscillating `±10%`.
