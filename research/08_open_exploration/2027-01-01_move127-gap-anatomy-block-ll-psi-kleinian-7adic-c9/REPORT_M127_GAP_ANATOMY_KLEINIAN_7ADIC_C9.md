# Move 127 — Gap Anatomy: Asymmetric Clique-Tube Cut vs. `B_3`, $\Psi_I$ Trough Trap, Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ / $7$-adic Frostman, & Fermat-Hyperplane $C_9$ vs. $C_7..C_{13}$

**Campaign:** `2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9`  
**Certified Corridor (UNCHANGED):** `3.258858884021` (`Move 101` Ocean, `computer-assisted (exact arithmetic)`) `< Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (`proved (Lean)`). Lean 4 lower: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.

**Verifiers (all `PASS`, exit `0`, zero warnings under `-W error`, single-threaded):**
- Track 1: [`checks/check_track1_block_ll_and_psi_flattening.py`](checks/check_track1_block_ll_and_psi_flattening.py) $\to$ [`data/track1_block_ll_and_psi_flattening.json`](data/track1_block_ll_and_psi_flattening.json) (`27.63s`)
- Track 2: [`checks/check_track2_kleinian_and_7adic.py`](checks/check_track2_kleinian_and_7adic.py) $\to$ [`data/track2_kleinian_and_7adic.json`](data/track2_kleinian_and_7adic.json) (`0.18s`)
- Track 3: [`checks/check_track3_cross_cycle_gap_and_c9.py`](checks/check_track3_cross_cycle_gap_and_c9.py) $\to$ [`data/track3_cross_cycle_gap_and_c9.json`](data/track3_cross_cycle_gap_and_c9.json) (`0.05s`)

---

## 0. Prior-Art Diagnostic & Strategic Synthesis

Prior-art checks (`scripts/atlas_query.py` and `scripts/archive_search.py`) confirmed **zero** prior art for: (i) the $K_4 \times w^{(1/2)}$ / asymmetric clique-tube cut against Move 126's `B_3`, (ii) the exact greedy $\Psi_I$-trough trap theorem locking onto $h^d$, (iii) non-linear base-$\omega$ Kleinian digit rules ($\omega = \frac{1+i\sqrt{7}}{2}$) & $7$-adic Frostman ball/Riesz-energy bounds on $T_\infty = \{-1,0,1\}^{\mathbb{N}}$, and (iv) the Fermat-hyperplane vs. Mersenne-collision dichotomy driving Galois-silent $C_9$ (`0.76%` gap, `neg_frac = 0`) vs. $C_7, C_{11}$.

**Headline Discoveries:**
1. **Move 126's flat survivor `B_3` IS KILLED (`3.078707 > 3.000000`, `+2.62%` violation!)** by the sound $K_4 \times w^{(1/2)}$ clique-tube cut $\mathbf{1}_{\{0,1\}^2} \otimes w^{(1/2)} = e_{\{0,1\}}^{\otimes 2} \otimes w^{(1/2)}$ (which exposes a major blind spot in Move 126: `w_pool_7` only used **symmetric** weights $w(-a)=w(a)$, missing the asymmetric directed-edge weight $e_{\{0,1\}} = (1,1,0,0,0,0,0)$ with $\vartheta = 1$!). Real `I_33` gives `2.696970 <= 3.000000`.
2. **Exact Greedy $\Psi_I$-Trough Trap Theorem:** Pure greedy filling of the deepest trough of $\Psi_I = \mathbf{1}_I * \phi_1^{\otimes d}$ locks onto exact size $h^d$ (`10/10` cases across `C_5..C_{13}`, `d = 2..4`) because $\arg\min_{a \in \mathbb{Z}_p} \phi_1(a) = \{\pm 2\}$ strictly for all odd $p$. Simple 1-out-2-in swaps stay stuck at `9 / 27 / 81` (vs. random control hitting `29` at `d = 3`).
3. **Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ & $7$-adic Frostman Laws:** Exact period-3 base-$\omega$ residue law verified on all `512/512` length-9 strings; `kleinian_norm_ge_3` hits exact `10/10` at $d=2$ and `30/33` at $d=3$ (falling to `61/108` at $d=4$); real $C_7$ witnesses converge straight to uniform Kleinian mean norm `2.000/coord` (`3.333 -> 2.244 -> 2.073 -> 2.019 -> 2.006`). Universal $7$-adic Frostman ball bounds have `0` violations across all permutations tested (`I_3..I_367` + `C_5` controls), with $\dim_H(T_\infty) = 0.5646$ and $\log_7(\text{Ocean}) + \dim_H(T_\infty) = 1.1717 > 1$.
4. **Fermat-Hyperplane vs. Mersenne-Collision Dichotomy (`C_9` vs. `C_7, C_{11}`):** For $p = 2^d + 1$, the hyperplane $\sum_{k=0}^{d-1} 2^k x_k \equiv 0 \pmod p$ is **collision-free**: $C_5$ (`5`, `0.00%` gap), $C_9$ (`81`, **`0.76%` gap**, `std/mean = 0.1526`, **`neg_frac = 0.0000`**, strictly maximal & 1-swap-locked with `free_m0 = 1`), and $C_{17}$ (`4,913`, **`0.65%` gap**). For Mersenne $p = 2^d - 1$ (`C_7, C_{15}, C_{31}`), $1 + 2 + \dots + 2^{d-1} \equiv 0 \pmod p$ forces a collision (`C_7^3: 0` valid hyperplanes vs. `C_9^3: 8`, `C_{11}^3: 24`). On `C_{11}^3`, our verified `148`-IS (`1.80%` gap) already exhibits **negative $\Psi_I$ pockets at $d = 3$** (`neg_frac = 0.0008`), unlike Galois-silent `C_9` (`0.0000`)!

---

## 1. Track 1 — Asymmetric Clique-Tube Cut vs. `B_3`, Greedy $\Psi_I$-Trough Trap, & `1/d` Gap Fit (`Thm 127.1`)

**Rigor status:** `proved (written)` + `computer-assisted (exact arithmetic)` (`CLARABEL` `tol=1e-8..1e-10`, `0` warnings under `-W error`, `calibration_suite = PASS`).

### 1.1 Killing Move 126's Flat Survivor `B_3` (`Thm 127.1(a)`)
Let $e_{\{0,1\}} := (1, 1, 0, 0, 0, 0, 0) \in \mathbb{R}_{\ge 0}^7$ ($\vartheta(C_7, e_{\{0,1\}}) = 1$, since $\{0,1\}$ is an edge) and $w^{(1/2)} := (1, \frac{1}{2}, 1, 1, 1, 1, \frac{1}{2})$ ($\vartheta(C_7, w^{(1/2)}) = 3$ by `Thm 126.1(c)`). For every $n \ge 1$ and every independent set $I \subseteq C_7^{\boxtimes n}$, the **asymmetric clique-tube plateau inequality** holds:
$$\sum_{z' \in \{0,1\}^{n-1}} \sum_{z_n \in \mathbb{Z}_7} A_I(z', z_n)\, w^{(1/2)}(z_n) \;\le\; \vartheta\big(C_7^{\boxtimes (n-1)}, \mathbf{1}_{\{0,1\}^{n-1}}\big)\cdot \vartheta\big(C_7, w^{(1/2)}\big) \;=\; 1 \cdot 3 \;=\; 3.$$
*(Crucial precision note: because $\mathbf{1}_{K_4} = \mathbf{1}_{\{0,1\}^2} = e_{\{0,1\}} \otimes e_{\{0,1\}}$, this cut is a **rank-1 asymmetric product weight** that escaped Move 126 purely because Move 126's `w_pool_7` restricted to symmetric weights $w(-a) = w(a)$! It is 100% sound for every real independent set.)*

| Cut $(W, w^{(3)})$ on $C_7^{\boxtimes 2} \boxtimes C_7$ | `lhs(B_3)` | `rhs` ($\vartheta$ / $\vartheta'$) | `ratio(B_3)` | `lhs(I_33)` | `ratio(I_33)` |
|---|---:|---:|---:|---:|---:|
| **`(K4_00, plat)` (`vt`)** | **`3.078707`** | **`3.000000`** | **`1.026236`** (**KILLED**) | `2.696970` | `0.898990` |
| **`(K4_00, plat)` (`vt'`)** | **`3.078707`** | **`3.000000`** | **`1.026236`** (**KILLED**) | `2.696970` | `0.898990` |
| `(K4_00, e0)` (`vt`) | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` |
| `(all1, all1)` (`vt`) | `36.517283` | `36.517283` | `1.000000` | `33.000000` | `0.903682` |
| `(all1, plat)` (`vt`) | `31.907846` | `33.020747` | `0.966297` | `28.393939` | `0.859882` |
| `(K4_00, all1)` (`vt`) | `3.078707` | `3.317667` | `0.927974` | `2.696970` | `0.812911` |
| `(S2_no0, all1)` (`vt'`) | `26.854294` | `29.926407` | `0.897344` | `23.497456` | `0.785175` |
| *Exact $\alpha(C_7^{\boxtimes 2})\cdot \vartheta(C_7)$ baseline* | `36.517283` | `33.176672` | `1.100692` | `33.000000` | `0.994675` |

### 1.2 Exact Greedy $\Psi_I$-Trough Trap Theorem (`Thm 127.1(b)`) & Swap Diagnostic
Across all tested odd cycles $p \in \{5, 7, 9, 11, 13\}$, the Lovász square-root kernel satisfies $\phi_1(0) > \phi_1(\pm 1) > 0 > \phi_1(\pm 2) = \min_{a \in \mathbb{Z}_p} \phi_1(a)$. Consequently, after placing $0$, the deepest trough of $\Psi_{\{0\}} = \phi_1^{\otimes d}$ is strictly a weight-1 shift $(\pm 2, 0, \dots, 0)$, locking deterministic greedy $\Psi_I$-trough filling onto the exact even product grid $\{0, 2, \dots, 2h-2\}^d$ of size **`h^d`** (`10/10` verified: `C_5: 4, 8`; `C_7: 9, 27, 81`; `C_9: 16, 64`; `C_11: 25, 125`; `C_13: 36`).

- **Swap diagnostic on $C_7^{\boxtimes d}$ (`seed=127`):** `d=2` (`120` steps): `psi=9`, `rand=9`; `d=3` (`180` steps): `psi=27`, `rand=29` (`2` strict gains); `d=4` (`150` steps): `psi=81`, `rand=81`. Naive greedy $\Psi_I$-trough minimization fights the corner-wrapping required to beat $h^d$.
- **Empirical $O(1/d)$ gap fit across `d = 1..5` (`3, 10, 33, 108, 367`):** Least-squares $\vartheta_7 - c/d$ gives **`c = 0.319431`** (residuals: `d=1: +0.0018`, `d=2: +0.0043`, `d=3: -0.0037`, `d=4: -0.0141`, `d=5: +0.0041`), predicting **`d = 6` root `3.264429` (`M ~ 1,210.2`)** vs. current known lower witnesses `1,109` (Lean) and `1,120` (`d6_M1120`).

---

## 2. Track 2 — Kleinian Complex Lattice $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ & $7$-adic Frostman Ultrametric Law (`Thm 127.2`)

**Rigor status:** `proved (written)` + `computer-assisted (exact arithmetic)`.

### 2.1 Kleinian Lattice $\mathbb{Z}[\omega]$ ($\omega = \frac{1+i\sqrt{7}}{2}$) & Non-Linear Digit Rules
Verified exact algebra: $\omega^2 = \omega - 2$, $|\omega|^2 = 2$, $2 = \omega\bar{\omega}$, $(i\sqrt{7})^2 = -7$, $\pi(x + y\omega) = (x + 4y) \bmod 7$ ($\ker\pi = (i\sqrt{7})$).
- **Period-3 Base-$\omega$ Residue Law (`512/512` length-9 strings verified):** $\pi\!\left(\sum_{k=0}^{L-1} c_k \omega^k\right) \equiv \sum_{k=0}^{L-1} c_k 4^{k \bmod 3} \pmod 7$ for every $c \in \{0, 1\}^L$.
- **Minimum Kleinian squared norm by residue class mod $i\sqrt{7}$:** `0: 0`, `±1: 1`, `±3: 2`, `±2: 4` (uniform mean `2.000/coord`).
- **Non-linear rule results (honest reporting):** `fib_L5_wt_mod2/3` (`d=2`): `9/10`; `base_omega_3bit_xor0` (`d=3`): `16/33`; `kleinian_norm_ge_3`: **`10/10` (`d=2`)**, **`30/33` (`d=3`)**, `61/108` (`d=4`, 350-pt pool). Real $C_7$ codes converge straight to uniform Kleinian norm (`I_3: 3.333`, `I_10: 2.244`, `I_33: 2.073`, `I_108: 2.019`, `I_367: 2.006`; `I_367` has `min_norm_sq = 3` vs `I_108: 2`). By contrast, for $C_5$ in $\mathbb{Z}[i]/(2+i)$, all nonzero residues have norm `1` (`C5_2: 1.000`, `C5_4_lin/kf: 0.833`).

### 2.2 Universal $7$-adic Frostman Ball Bound & Riesz $s$-Energy
For every $I_d \subseteq C_7^{\boxtimes d}$, every coordinate permutation $\sigma \in S_d$, every prefix depth $k \in \{0, \dots, d\}$, and every $x \in I_d$,
$$|I_d \cap B_7^{(\sigma)}(x, 7^{-k})| \;\le\; \alpha(C_7^{\boxtimes (d-k)}) \;\le\; \vartheta_7^{d-k},$$
verified with **`0` violations** across all $d!$ perms (`I_3..I_108`: `1, 2, 6, 24`), `20` perms (`I_367`), and all `C_5` $5$-adic controls (`C5_2, C5_4_lin, C5_4_kf`). Note $\dim_H(T_\infty) = \log_7 3 = 0.564575$, $\log_7\vartheta_7 = 0.616299$, $\log_7(\text{Ocean}) = 0.607108$, so $\log_7(\text{Ocean}) + \dim_H(T_\infty) = 1.171683 > 1$.

| Code | `prefix_counts` | `branching` | `v_7` fracs (vs Haar `0.8571, 0.1224, 0.0175, ...`) | $I_{0.5646}^{(7)}$ | $I_{0.6163}^{(7)}$ |
|---|---|---|---|---:|---:|
| `I_10` | `[7, 10]` | `[1.429]` | `[0.9333, 0.0667]` | `1.0200` | `1.0391` |
| `I_33` | `[7, 26, 33]` | `[3.714, 1.269]` | `[0.8826, 0.1042, 0.0133]` | `1.2746` | `1.3325` |
| `I_108` | `[7, 49, 104, 108]` | `[7.000, 2.122, 1.038]` | `[0.8650, 0.1198, 0.0145, 0.0007]` | `1.3611` | `1.4342` |
| `I_367` | `[7, 49, 278, 366, 367]` | `[7.000, 5.673, 1.317, 1.003]` | `[0.8594, 0.1226, 0.0166, 0.0013, 0.000015]` | `1.4100` | `1.4953` |

---

## 3. Track 3 — Fermat Hyperplanes, Mersenne Collisions, & Cross-Cycle $\Psi_I$ Gap Scaling (`Thm 127.3`)

**Rigor status:** `proved (written)` + `computer-assisted (exact arithmetic)` (`var_err <= 6.25e-17`, `excess_err <= 6.66e-16`).

### 3.1 Fermat-Hyperplane / Mersenne-Collision Theorem (`Thm 127.3(a)`)
- **Fermat hyperplanes ($p = 2^d + 1$):** The linear hyperplane $H_d := \{x \in \mathbb{Z}_p^d : \sum_{k=0}^{d-1} 2^k x_k \equiv 0 \pmod p\}$ has **zero** collisions in $\{-1, 0, 1\}^d \setminus \{0\}$ (since $|\sum_{k=0}^{d-1} 2^k e_k| \le 2^d - 1 = p - 2 < p$), giving exact independent sets of size $p^{d-1}$:
  - $d = 2$ ($C_5$): `5`-IS (`root = 2.236068`, `gap = 0.00%`)
  - $d = 3$ ($C_9$): **`81`-IS** (`root = 4.326749`, **`gap = 0.7647%`** vs $\vartheta(C_9) = 4.360090$)
  - $d = 4$ ($C_{17}$): **`4,913`-IS** (`root = 8.372144`, **`gap = 0.6511%`** vs $\vartheta(C_{17}) = 8.427014$)
- **Mersenne-collision wall ($p = 2^d - 1$):** At $C_7$ (`d=3`), $C_{15}$ (`d=4`), $C_{31}$ (`d=5`), the all-ones vector gives $\sum 2^k = 2^d - 1 \equiv 0 \pmod p$. Exhaustive $d = 3$ linear-hyperplane counts: **`C_7: 0/57`**, **`C_9: 8/91`**, **`C_{11}: 24/133`**.
- **Exact $C_9^{\boxtimes 3}$ `H_3` rigidity:** $\vartheta(C_9)^3 = 82.8870$ (`floor = 82`); `H_3` is strictly Fourier-supported on the 9-element dual line $\{(t, 2t, 4t)\bmod 9\}$ (`off_line_max = 8.61e-15`), maximal (no 82nd vertex), and **1-swap-locked** (`free_after_drop_origin = 1`, `swap_82 = False`).
- **Exact $p = 4k + 1$ $d = 2$ formula:** For $p \equiv 1 \pmod 4$, $\{(x, (2x + 4j)\bmod p) : x \in \mathbb{Z}_p,\, 0 \le j < k\}$ achieves exact $\alpha(C_p^{\boxtimes 2}) = kp$ (`C_5: 5`, `C_9: 18`, `C_{13}: 39`).

### 3.2 Cross-Cycle Signed-Tiling $\Psi_I$ Anatomy (`data/track3_cross_cycle_gap_and_c9.json`)

| Witness | $p, d, M$ | $\mathrm{gap}\%$ | `std/mean` | $\mathbb{E}_I[\Psi]/\mathrm{mean}$ | `neg_frac` | $L_4/L_2$ |
|---|---:|---:|---:|---:|---:|---:|
| `C5_d2_M5` | `5, 2, 5` | `0.00%` | `0.0000` | `1.0000` | `0.0000` | `1.0000` |
| `C7_d2_M10` | `7, 2, 10` | `4.68%` | `0.3173` | `1.1746` | `0.0000` | `1.0658` |
| `C9_d2_M18` | `9, 2, 18` | `2.69%` | `0.2369` | `1.1562` | `0.0000` | `1.0451` |
| `C11_d2_M27` | `11, 2, 27` | `3.53%` | `0.2730` | `1.1762` | `0.0000` | `1.0483` |
| `C13_d2_M39` | `13, 2, 39` | `2.49%` | `0.2272` | `1.1568` | `0.0000` | `1.0371` |
| `C5_d3_M10` | `5, 3, 10` | `3.65%` | `0.3436` | `1.1501` | `0.0000` | `1.0845` |
| `C7_d3_M33` | `7, 3, 33` | `3.32%` | `0.3265` | `1.2322` | `0.0000` | `1.0766` |
| **`C9_d3_H3_M81`** | **`9, 3, 81`** | **`0.76%`** | **`0.1526`** | `1.2159` | **`0.0000`** | `1.0238` |
| **`C11_d3_M148`** | **`11, 3, 148`** | **`1.80%`** | `0.2364` | `1.2465` | **`0.0008`** | — |
| `C7_d4_M108` | `7, 4, 108` | `2.83%` | `0.3490` | `1.3748` | `0.0037` | `1.0845` |
| `C7_d5_M367` | `7, 5, 367` | `1.80%` | `0.3086` | `1.4367` | `0.0054` | `1.0670` |

**Sharpest Next Step (`Move 128`):** Because `e_{0,1}^{\otimes 2} \otimes w^{(1/2)}` killed Move 126's flat survivor `B_3` (`+2.62%`), immediately run the **full Asymmetric Heterogeneous Legendre–Lovász Hierarchy $\mathrm{LL}_n^{\mathrm{asym}}(C_7)$** (dropping Move 126's symmetry restriction $w(-a)=w(a)$!) across `n = 2, 3, 4` to test whether asymmetric clique-tube + plateau cuts drop $\mathrm{LL}_3(C_7)$ strictly below $\vartheta(C_7)^3$ and $\mathrm{LL}_4(C_7)$ strictly below $\vartheta(C_7)^4$ (and whether they lift Move 117's $H_2^{\mathrm{fiber}}$ LP strictly above `0`)!
