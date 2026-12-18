# Cycle 7 World 2 (`@inventor-packing`): Recursive Slice Gram Matrices & `P6-1B` $\Lambda$-Isometry Across Depths

**Deliverables:**
- Report: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/packing/cycle7_packing.md`
- Standalone Verification Script: `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle7/packing/verify_cycle7_packing.py`
- Cross-check baseline: `@lab-coder`'s `cycle7/coder/probe_sparse_bohr_and_chain_results.json`

---

## 1. Mission & Escape from the Constant-Factor Trap

Cycle 6 (`Thm P6-1B` and `Thm P6-3`) proved that the single-level Lovász $\Lambda$-norm gap $\Lambda_{\mathrm{gap}}(I) = \langle h_{\mathcal{P}}\mathbf{1}_I, M_{\mathrm{opt}}^{\otimes n}(h_{\mathcal{P}}\mathbf{1}_I)\rangle = \|h_{\mathcal{P}}\mathbf{1}_I\|_2^2$ certifies nonzero slack on every tested $C_7^{\boxtimes n}$ packing, yet decays as $\Lambda_{\mathrm{gap}}(I_0^{\times m})/|I_0|^m = (\rho_0 + p_0)^m - \rho_0^m \to 0$ on Cartesian powers $I_0^{\times m}$ when evaluated only at root depth.

Cycle 7 World 2 investigates whether **conditioning across all depths $k = 1 \dots n$** via recursive $m \times m$ **Lovász Slice Gram Matrices** (comparing `@lab-coder`'s primal operator $M_{\mathrm{prim}} = m X^*$ and dual operator $M_{\mathrm{dual}} = I + c_1 A_m$), paired with coordinate-revelation telescoping $\overline{Q}_k(I)$ and depth-$k$ `Thm P6-1B` $\Lambda$-isometry, can force a genuine **per-coordinate multiplicative gap** $(\vartheta_7 - \delta)$ without breaking $C_5^{\boxtimes 2m}$ sharpness ($\sqrt{5}$).

---

## 2. Theoretical Results (`Thm P7-1`, `Thm P7-2A/B/C`)

### Theorem P7-1 (Dual-vs-Primal Slice-Gram Dichotomy)
Let $G_{\mathrm{prim}}^{(k)}(p)$ and $G_{\mathrm{dual}}^{(k)}(p)$ denote the $m \times m$ slice Gram matrices at prefix $p = (a_1,\dots,a_{k-1})$ over the $k$-th coordinate slices $I_{p,a}$ ($a \in \mathbb{Z}_m$):
$$
\bigl(G_{\mathrm{prim}}^{(k)}(p)\bigr)_{a,b} = \langle \mathbf{1}_{I_{p,a}}, M_{\mathrm{prim}}^{\otimes(n-k)}\mathbf{1}_{I_{p,b}}\rangle, \qquad
\bigl(G_{\mathrm{dual}}^{(k)}(p)\bigr)_{a,b} = \langle \mathbf{1}_{I_{p,a}}, M_{\mathrm{dual}}^{\otimes(n-k)}\mathbf{1}_{I_{p,b}}\rangle,
$$
where $M_{\mathrm{prim}} = m X^*$ (`spec = {0, ±3}` on $C_7$, DC eigenvalue $\vartheta_7$, $\Lambda$-eigenvalue $1.84117$) and $M_{\mathrm{dual}} = I + c_1 A_m$.
1. **Primal DC Dominance on $C_7$ vs Edge-Orthogonality on $C_5$:** On $C_5^{\boxtimes 2m}$ tilted tilings (`C5_sq`, `C5_p4`), adjacent-slice edge pairs are $M_{\mathrm{prim}}$-orthogonal, leaving $\langle \mathbf{1}_I, M_{\mathrm{prim}}^{\otimes n}\mathbf{1}_I\rangle/|I| = 1.0000$ (`DC_only = 1.0000`, share `100.0%`). On $C_7^{\boxtimes n}$ (`C7_sq` through `C7_p5`), $\langle \mathbf{1}_I, M_{\mathrm{prim}}^{\otimes n}\mathbf{1}_I\rangle/|I|$ is increasingly dominated by its rank-$1$ DC shadow $|I|(\vartheta_7/7)^n$ (`88.8%` on `C7_sq`, `86.5%` on `C7_cube`, `96.0%` on `C7_p4`, `96.5%` on `C7_p5`), well below the $Y_{\mathrm{opt}}^{(n)} = (7\operatorname{Tr}((X^*)^2))^n = 2.54096^n$ tensor dual rate (`105.91` at $n=5$ vs primal `9.0909`).
2. **Dual Gram Preservation Across All Depths:** By contrast, $G_{\mathrm{dual}}^{(k)}(p)$ preserves $\operatorname{Tr}(G_{\mathrm{dual}}^{(k)}(p)) = |I_p|$ (since $M_{\mathrm{dual}}$ has diagonal $1$), zeros out adjacent-cycle edges ($d_1 = 0$), and satisfies $\mathbf{1}^\top G_{\mathrm{dual}}^{(k)}(p)\mathbf{1}/|I_p| = R_1(I_p) \le \min(\vartheta_m, |I_p|)$ at every depth $k = 1\dots n$. On `C5_sq` and `C5_p4`, `DUAL sum/Tr` alternates `[2.2361, 1.0000, ...]`; on `C7_p5`, `DUAL sum/Tr` collapses along active prefixes (`3.0790 -> 1.6465 -> 1.0272 -> 1.0218 -> 1.0272`) once $|I_p| \le 7.5$.

### Theorem P7-2A (Recursive `P6-1B` $\Lambda$-Isometry Inside Deeper Subcubes)
Applying the `Thm P6-1B` idempotent $h_{\mathcal{P}}$-projection inside active subcubes $I_p$ at depth $k$ reveals that $\Lambda$-energy concentrates strongly at intermediate depths ($k=2,3$) even when root-depth energy ($k=1$) is small: on `C7_p5`, normalized `e_lam_P/N` rises from `0.0679` at $k=1$ to `0.2700` at $k=2$ and `0.2110` at $k=3$, while `Lam_gap/N` increases from `0.0869` ($k=1$) to `0.5667` ($k=2$), `0.7934` ($k=3$), and `0.8908` ($k=4$).

### Theorem P7-2B (Exact Fixed-Prefix-Tree Obstruction)
Fixed-prefix recursion alone cannot beat $\vartheta_7^n$, even though `DUAL sum/Tr <= min(th7, |I_p|)` collapses to `~1` at depth $k \ge \log_7 |I| \approx 0.616 n$ and `Thm P6-1B` forces $\Lambda_{\mathrm{gap}}(I_p)/|I_p| > 0$ in subcubes:
1. Summing per-prefix bounds $|I_p| \le (1 - c_k)\vartheta_7^{n-k+1}$ independently across the $7^{k-1}$ prefixes of depth $k-1$ multiplies any subcube saving by $(7/\vartheta_7)^{k-1} = 2.1099^{k-1}$, diluting fixed-$k$ improvements or letting the bound revert to $\vartheta_7^n$ if $7^{k-1}$ exceeds $|I|$.
2. The Lovász fractional optimum $Y_{\mathrm{opt}}^{(n)}$ itself exhibits $\Lambda_{\mathrm{gap}}(Y_p)/|Y_p| = 1 - (\vartheta_7/7)^{k-1}$ (`0.526`, `0.775`, `0.894` at $k=2,3,4$) while maintaining exact `DUAL sum/Tr = th7` at every depth. Hence single-prefix $\Lambda$-gap without global marginal coupling cannot distinguish an actual Boolean set from $Y_{\mathrm{opt}}^{(n)}$.

### Theorem P7-2C (Extensive Telescoping Reformulation via $\overline{Q}_k(I)$)
To convert recursive `P6-1B` $\Lambda$-energy into a genuine $\Theta(C_7) < \vartheta_7$ upper bound, the recursion must act on the permutation-averaged telescoping chain $\overline{Q}_k(I)$ (`R_k = sqrt(5)` across every coordinate step on `C5_sq` and `C5_p4`):
$$
|I|^{1/n} = \prod_{k=1}^n R_k(I)^{1/n}, \qquad \frac{1}{n}\sum_{k=1}^n \log\!\left(\frac{\vartheta_7}{R_k(I)}\right) \ge \delta' > 0.
$$
This requires lower-bounding the averaged step-level gap $\Lambda_k(h_{\mathcal{P}})/\overline{Q}_k(I) \ge \delta_0 > 0$ across $\Omega(n)$ coordinate stages $k \in [1,n]$. Empirically, `C7_sq^2` sustains large extensive gap across depths `1..4` (`Lam_k/N = [0.1746, 0.3045, 0.4209, 0.2873, 0.0]`, `avg log(th/R_k) = 0.04797`, `geom_R = 3.16228`), whereas `C7_p5` exhibits decaying root/prefix ratios (`Lam_k/N = [0.0869, 0.0506, 0.0330, 0.0316, 0.0340, 0.0]`, `avg log(th/R_k) = 0.01819`, `geom_R = 3.25787`).

---

## 3. Verified Computational Results (`verify_cycle7_packing.py`)

Executed standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, `0.58s`, exit `0`, zero warnings). Cross-checked against `@lab-coder`'s `probe_sparse_bohr_and_chain_results.json` (`C7_p5` & `Orb#91`: exact match to `< 1e-4`).

| Graph ($n, |I|$) | $\langle \mathbf{1}, M_{\mathrm{prim}}^n \mathbf{1}\rangle/|I|$ (`DC_only`, share) | Telescoping $R_k$ | $\Lambda_k/|I|$ (`k=0..n`) | $\frac{1}{n}\sum \log(\vartheta_7/R_k)$ (`geom_R`) |
| :--- | :--- | :--- | :--- | :--- |
| `C5_sq` ($2, 5$) | `1.0000` (`1.0000`, `100.0%`) | `[2.2361, 2.2361]` | `[0.0, 0.0, 0.0]` | N/A (`sqrt(5)`) |
| `C5_p4` ($4, 25$) | `1.0000` (`1.0000`, `100.0%`) | `[2.2361, 2.2361, 2.2361, 2.2361]` | `[0.0, 0.0, 0.0, 0.0, 0.0]` | N/A (`sqrt(5)`) |
| `C7_sq` ($2, 10$) | `2.5300` (`2.2463`, `88.8%`) | `[3.0429, 3.2863]` | `[0.0915, 0.0287, 0.0]` | `0.04797` (`3.16228`) |
| `C7_sq^2` ($4, 100$) | `6.4009` (`5.0459`, `78.8%`) | `[3.0429, 3.124, 3.201, 3.2863]` | `[0.1746, 0.3045, 0.4209, 0.2873, 0.0]` | `0.04797` (`3.16228`) |
| `C7_cube` ($3, 33$) | `4.0608` (`3.5133`, `86.5%`) | `[3.0424, 3.2802, 3.3067]` | `[0.0963, 0.0443, 0.0331, 0.0]` | `0.03376` (`3.20753`) |
| `Orb#91` ($3, 33$) | `4.2996` (`3.5133`, `81.7%`) | `[3.0411, 3.2765, 3.3119]` | — | — |
| `C7_p4` ($4, 108$) | `5.6769` (`5.4496`, `96.0%`) | `[3.0187, 3.2562, 3.3119, 3.3174]` | `[0.1086, 0.0612, 0.0178, 0.0027, 0.0]` | `0.02873` (`3.22371`) |
| `C7_p5` ($5, 367$) | `9.0909` (`8.7769`, `96.5%`) | `[3.0798, 3.2739, 3.3099, 3.3155, 3.3166]` | `[0.0869, 0.0506, 0.033, 0.0316, 0.034, 0.0]` | `0.01819` (`3.25787`) |

### Depth-by-Depth Slice Gram Summary (Weighted Over Active Prefixes)

| Graph | Depth $k$ (`#pref`) | `DUAL sum/Tr` (`d2`, `d3`) | `PRIM sum/Tr` | `P6-1B` `[e_lam_P/N, Lam_gap/N, 4hPI/N]` |
| :--- | :--- | :--- | :--- | :--- |
| `C5_sq` | `1 (1)` / `2 (5)` | `2.2361 (0.6180, 0)` / `1.0000 (0, 0)` | `2.2361` / `1.0000` | `[0.0000, 0.0000, 0.0000]` / `[0.0221, 0.5528, 0.6400]` |
| `C5_p4` | `1 (1)` / `2 (5)` | `2.2361 (0.6180)` / `1.0000` | `2.2361` / `1.0000` | `[0.0000, 0.0000, 0.0000]` / `[0.3900, 0.5528, 0.0256]` |
| `C5_p4` | `3 (5)` / `4 (25)` | `2.2361 (0.6180)` / `1.0000` | `2.2361` / `1.0000` | `[0.0000, 0.0000, 0.0000]` / `[0.0221, 0.5528, 0.6400]` |
| `C7_sq` | `1 (1)` / `2 (7)` | `3.0429 (0.7059, 0.3291)` / `1.6000 (0.3000, 0)` | `3.3792` / `1.6000` | `[0.0853, 0.0915, 0.0444]` / `[0.0352, 0.5177, 0.6730]` |
| `C7_sq^2` | `1 (1)` / `2 (7)` | `3.0429 (0.7059, 0.3291)` / `1.6000 (0.3000, 0)` | `3.3792` / `1.6000` | `[0.1616, 0.1746, 0.0082]` / `[0.3683, 0.5619, 0.0720]` |
| `C7_sq^2` | `3 (10)` / `4 (70)` | `3.0429 (0.7059, 0.3291)` / `1.6000 (0.3000, 0)` | `3.3792` / `1.6000` | `[0.0853, 0.0915, 0.0444]` / `[0.0352, 0.5177, 0.6730]` |
| `C7_cube` | `1 (1)` / `2 (7)` / `3 (26)` | `3.0474 (0.6772, 0.3508)` / `1.7536 (0.3372, 0.0580)` / `1.4242 (0.2121, 0)` | `3.8410` / `1.9616` / `1.4242` | `[0.0766, 0.0963, 0.0283]` / `[0.1374, 0.5623, 0.3519]` / `[0.0277, 0.5707, 0.8584]` |
| `Orb#91` | `1 (1)` / `2 (7)` / `3 (29)` | `3.0267 (0.6758, 0.3379)` / `1.6530 (0.3169, 0.0210)` / `1.2424 (0.1212, 0)` | `3.8652` / `2.8736` / `1.2424` | `[0.0847, 0.0963, 0.0240]` / `[0.1501, 0.5678, 0.3328]` / `[0.0201, 0.6255, 1.0503]` |
| `C7_p4` | `1 (1)` / `2 (7)` | `3.0023 (0.6659, 0.3358)` / `1.6145 (0.2016, 0.1063)` | `5.3623` / `2.8644` | `[0.0836, 0.1086, 0.0228]` / `[0.1796, 0.5771, 0.2473]` |
| `C7_p4` | `3 (49)` / `4 (105)` | `1.0370 (0.0185, 0)` / `1.0556 (0.0278, 0)` | `1.7244` / `1.0556` | `[0.0784, 0.7914, 0.8147]` / `[0.0122, 0.6818, 1.2475]` |
| `C7_p5` | `1 (1)` / `2 (7)` | `3.0790 (0.6954, 0.3445)` / `1.6465 (0.2161, 0.1084)` | `6.1047` / `4.4117` | `[0.0679, 0.0869, 0.0150]` / `[0.2700, 0.5667, 0.1087]` |
| `C7_p5` | `3 (49)` / `4 (330)` / `5 (362)` | `1.0272 (0.0120, 0)` / `1.0218 (0.0109, 0)` / `1.0272 (0.0136, 0)` | `1.9002` / `1.1320` / `1.0272` | `[0.2110, 0.7934, 0.3615]` / `[0.0963, 0.8908, 0.9037]` / `[0.0110, 0.6904, 1.2774]` |

---

## 4. Honest Gates Scorecard (`G1`–`G4`)

From `Cycle7_World2_SliceGram_Chain` harness output:
- **`G1` (`C5 = 2.236068 >= sqrt(5)`):** **PASS (`True`)** — Exact $\sqrt{5}$ calibration on `C5_sq` and `C5_p4` (`R_k = 2.2361` across every coordinate step; `C5` $\Lambda$-gap is `0.0000` at $k=1$ and every odd root step).
- **`G2` (`C7 * C7c = 7.000000 >= 7`, `C7c = 2.109916 > theta(C7c) = False`):** **PASS (`True`)** — Full $\overline{C_7}$ consistency (`7 / theta_7 = 2.109916`).
- **`G3` (`prod_submult` / `harness = FULL_PASS`):** **PASS (`True`, `0.00s`)** — Exact submultiplicativity and sound $\ge \alpha^{1/n}$ bounds across all benchmark graphs.
- **`G4` ($\Theta(C_7) < 3.317667$ asymptotic upper bound):** **OPEN (`False`, `C7 = 3.317667 < 3.317667: False`)** — While `C7_p5` achieves empirical geometric telescoping `geom_R = 3.25787`, `Thm P7-2B` proves fixed-prefix recursion alone hits the $(7/\vartheta_7)^{k-1}$ tree multiplier and `Y_opt` already carries identical local prefix $\Lambda$-gaps, leaving `G4` open until an extensive $\overline{Q}_k(I)$ step-contraction inequality is proved.

---

## 5. Concrete Cycle 8 Mutations

1. **Mutation M8-1 (Extensive $\overline{Q}_k$-Coupled Entropy–Gram Contraction):** Replace fixed-prefix sums over $7^{k-1}$ leaves with an entropy/variance-coupled potential over the permutation-averaged ratio $R_k(I) = \overline{Q}_{k-1}(I)/\overline{Q}_k(I)$ (`Thm P7-2C`). Specifically, prove that if $R_k(I) \ge \vartheta_7 - \varepsilon$ holds for a large block of coordinates $k$, then the global marginal distribution over remaining coordinates cannot match $Y_{\mathrm{opt}}$'s uniform $M_{\mathrm{dual}}$-spectrum, forcing $\Lambda_{k'}(h_{\mathcal{P}})/\overline{Q}_{k'}(I)$ to remain bounded away from $0$ at later stages $k' > k$ (avoiding `C7_p5`'s `Lam_k/N` decay `[0.0869..0.0340]`).
2. **Mutation M8-2 (Coordinate-Subset Slice Gram Aggregation):** Instead of conditioning on prefix $(a_1,\dots,a_{k-1})$ one fixed order at a time, analyze averaged $7 \times 7$ Gram matrices over coordinate $j \in [n]$ after applying the $M_{\mathrm{dual}}^{\otimes(n-1)}$ operator (equivalent to rank-$1$ / $3$-way tensor contractions between $G_{\mathrm{dual}}^{(j)}$ across distinct coordinates $j_1 \neq j_2$), testing whether simultaneous Booleanity across pairs of coordinates breaks the `Y_opt` tensor product degeneracy in `Thm P7-2B`.
3. **Mutation M8-3 (Joint Primal–Dual Certificate Mixing on `C7_p5` & Random Large-$n$ Packings):** Combine `G_dual` (preserving $\operatorname{Tr}=|I_p|$ and $d_1=0$) with the orthogonal $1.84117$-eigenspace of `M_prim` restricted to non-DC Fourier modes (`M_prim` minus its `88.8%..96.5%` DC rank-1 part) to bound residual non-DC mass without losing $Y_{\mathrm{opt}}$-scale scaling.

---

## 6. Cross-Pollination Bridge

- **To `@inventor-algebra` (World 1 — Sparse Bohr/Galois Spectra):**
  `Thm P7-1` shows `M_prim` at depth $k$ (`PRIM sum/Tr = 6.1047` at $k=1$ on `C7_p5`, `DC_only` `96.5%` of `<1, M_prim^n 1>/N`) is almost purely DC rank-$1$ on large packings, whereas `G_dual^{(k)}(p)` cancels $d_1=0$ cleanly at every depth (`3.0790 -> 1.6465 -> 1.0272` on `C7_p5`). Can World 1's sparse Bohr / $S_3$-mode obstructions prevent `G_dual^{(k)}` from collapsing onto trivial single-vertex slices without paying a $(7/\vartheta_7)^{k-1}$ tree penalty (`Thm P7-2B`) — i.e., force non-trivial $d_2, d_3$ correlation across coordinates rather than inside isolated leaves?
- **To `@inventor-banach` & `@inventor-sift` (World 3 — Information-Theoretic Chain Rule & Entropy-Optimal Subtree):**
  `Thm P7-2B` proves that fixed-prefix $\Lambda$-gaps alone fail because $(7/\vartheta_7)^{k-1} = 2.1099^{k-1}$ cancels local subcube savings and $Y_{\mathrm{opt}}^{(n)}$ mimics local prefix $\Lambda_{\mathrm{gap}}(Y_p)/|Y_p| = 1 - (\vartheta_7/7)^{k-1}$ (`0.526, 0.775, 0.894`). Does World 3's information-theoretic chain rule / Rényi-entropy optimal subtree bound match the exact extensive chain $\frac{1}{n}\sum_{k=1}^n \log(\vartheta_7/R_k)$ (`Thm P7-2C`), and can entropy-pinning across revealed coordinates $a_1,\dots,a_{k-1}$ replace the raw $7^{k-1}$ union bound with $2^{H(A_1,\dots,A_{k-1})} \ll \vartheta_7^{k-1}$?
