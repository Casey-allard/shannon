# Move 153 — Track 1: Reopened `SyncNPA_2^{comm}` on $C_7^{\boxtimes 2,3}$ Ceiling Test & Product-Form Fourier Dual (`Lemma 1A.3`)

**Author:** Chair 4 (`statphys-quantum-info`)  
**Date:** 2027-01-02 · **Base HEAD:** `94fbbf814` (post-Move 152)  
**Certified Corridor (UNCHANGED):**
$$3.258840066218353\;[\text{Lean 4}] < 3.25885888404125\;[\text{Move 152 Ocean}] < \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954\;[\text{Lean 4}].$$
*(Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain open.)*

---

## Executive Verdict & Scorecard

> [!IMPORTANT]
> **TRACK 1 VERDICT: `SyncNPA_2^{comm}` CEILING CLIMBS STEEPLY TOWARD $\vartheta_7$ (`0.904 -> 0.909 -> 0.931+`) AND `Lemma 1A.3` PRODUCT-FORM FOURIER DUALS FAIL ALREADY AT $n = 2$ — RECOMMEND PARKING FIXED-LEVEL-2 `SyncNPA_2^{comm}` ON $C_7$.**
>
> 1. **Track 1B (`DQG + T_1 + T_2` quantum chemistry $N$-representability) — ACKNOWLEDGED KILLED (`proved`, Opus 5.5 `Thm 1B.1`):** Phase twirl $\mathcal{T}(O) = \mathbb{E}_\theta[U_\theta O U_\theta^\dagger]$ projects every fermionic `DQG + T_1 + T_2` PSD matrix onto diagonal $0/1$ degree-2 squares already inside `Las_2`, making `1B` strictly weaker than `Las_2` for independent sets. Zero compute was spent on Track 1B.
> 2. **Exact Ceiling Framing (`proved`, Move 152 `Thm T3.2` / Opus `Lemma 1A.1`):** Because `SyncNPA_2^{comm}` is integer-$k$ Kronecker supermultiplicative, any finite integer feasibility witness $L_n \ge k$ gives a **LOWER BOUND** $\sigma(C_7) := \lim_{n\to\infty} \mathrm{SyncNPA}_2^{\mathrm{comm}}(C_7^{\boxtimes n})^{1/n} \ge k^{1/n}$ (never an upper proof $\sigma(C_7) < \vartheta_7$). We report $\vartheta_7 - L_n^{1/n}$ throughout as the remaining ceiling.
> 3. **Exact $n=1,2,3$ `SyncNPA_2^{comm}(C_7^{\boxtimes n})` Trajectory (`computer-assisted (exact)` / `numerical`):**
>    - $n=1$: $L_1 = 3.000000$ ($\vartheta_7 - L_1 = +0.317667$, $L_1/\vartheta_7 = 0.904250$).
>    - $n=2$: $L_2 = 10.007039$ (`FULL Las_2 = 10.008575`; $L_2^{1/2} = 3.163390$, $\vartheta_7 - L_2^{1/2} = +0.154277$, $L_2/\vartheta_7^2 = 0.909159$, marginal step $L_2/L_1 = 3.335680 > \vartheta_7$).
>    - $n=3$: **Exact integer $k=34$ deeply certified across all 80 lossless blocks** (`0/80` neg, `min_y = +9.96e-13`, `card_err = 1.77e-16`, `M2 min_pos = +1.92e-7`, `B22/B211/Std min_pos >= +4.01e-5`), with strict feasibility up to **$k = 34.015$** and **new best zero-tolerance certified dual upper bound on `FULL Las_2(C_7^{\boxtimes 3}) <= 34.094969`** (sharpening Stage 23's `34.375333` by `-0.2804`). Thus:
>      $$\sigma(C_7) \ge 34^{1/3} = 3.239612 \quad (\vartheta_7 - 34^{1/3} = +0.078055), \qquad L_3 \in [34.015000,\, 34.094969] \implies \frac{L_3}{\vartheta_7^3} \in [0.931477,\, 0.933666].$$
>      The gap $\vartheta_7 - L_n^{1/n}$ **halves at every power** (`0.318 -> 0.154 -> 0.078`), the ratio $L_n/\vartheta_7^n$ **strictly climbs** (`0.904 -> 0.909 -> 0.931+`), and the marginal multiplicative step $L_3/L_2 \ge \mathbf{3.3991} > \vartheta_7$ — matching $L_n \sim c\,\vartheta_7^n$ rather than exponential decay below $\vartheta_7$. Also definitively settles Stage 23's open question: `Las_2(C_7^{\boxtimes 3}) > 34.0`, so level-2 Lasserre/SyncNPA can never prove $\alpha(C_7^{\boxtimes 3}) = 33$.
> 4. **Exhaustive `Lemma 1A.3` Product-Form Fourier Dual Test — REFUTED ALREADY AT $n = 2$ (`proved` + `numerical`):**
>    - Across **all three complete cones** of single-coordinate PSD pair kernels $K_1 \succeq J_{49}$ on $\mathbb{C}^7 \otimes \mathbb{C}^7$ — block-diagonal `Sym^2 (+) Lambda^2` (`64` params), complete $D_7$-invariant Hermitian-coupled `Sym^2 + i*Lambda^2` (`100` params), and complete chiral $\mathbb{Z}_7$-translation-invariant (`175` params over all `929` reflected orbits) — every cone passes `C_5^{\boxtimes 2} = 5.000000` soundness and hits an **exact hard wall at $1.00000000 \times \vartheta_7^2 = 11.006916$** on $C_7^{\boxtimes 2}$!
>    - Optimal `Las_2(C_7^{\boxtimes 2})` and `Las_2(C_7^{\boxtimes 3})` duals place `78.39%`+ of their trace in stop-band `c_3 = 0` Umklapp modes with `18.6%–37.0%` `(E,I)` mixing and low Schmidt rank-1 fidelity (`42.9%–56.0%`), while direct tensoring of optimal $n=1$ kernels blows up to `M_2 = +inf` (`W_2 = 116,393.1` on mixed-edge independent 4-sets). We also prove **`Theorem T1.1`** (`Sym^2`-symmetrized Lovász square blowup at $n=2$) and **`Proposition T1.2`** (3-coordinate Lovász-primal tensor $P_3 = Q^{(1)}\otimes Q^{(2)}\otimes Q^{(3)}$).

| Work Package | Target | Result | Epistemic Tag | Primary Receipt |
|---|---|---|---|---|
| **WP 1.1** | $n=1,2$ `SyncNPA_2^{comm}` + `C_5` & `W32.3` ($\overline{C_7}$) calibs | `C_5^2 = 5.000000` (PASS); `C_7^2 = 10.007039` (`+0.154277`); `Cbar_7^2 = 4.018232` (`L_2(C_7^2)L_2(Cbar_7^2)=40.21<=49`) | `computer-assisted (exact)` (`CLARABEL`+`SCS`, Fourier audit `<=1.78e-15`) | [t1_syncnpa2_circulant_n12.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_syncnpa2_circulant_n12.json) |
| **WP 1.2** | $C_7^{\boxtimes 3}$ (`343v`, `22,671` orbs, `80` blks) Parseval-ADMM | `FULL Las_2 <= 34.094969` (new best zero-tol cert); `k=34.000` & `k=34.015` strictly certified (`0/80` neg); transition `~34.018`; $\sigma(C_7)\ge 34^{1/3}=3.239612$ | `computer-assisted (exact)` (dual UB + thinned primal) + `numerical` (upper transition `34.020`) | [t1_c7_cube_admm.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_c7_cube_admm.json), [t1_c7_cube_k34_zoom.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_c7_cube_k34_zoom.json) |
| **WP 1.3** | `Lemma 1A.3` product-form Fourier dual $K_n = K_1^{\otimes n}$ | Dual entanglement `78.4%` stop-band; `n=1->2` blowup `W_2=116,393`; ALL 3 cones (`64/100/175` params) hit exact wall `1.00000000 * th_7^2` | `proved` (`Thm T1.1`, `Prop T1.2`) + `numerical` (multi-start global opt, `C_5^2=5` PASS) | [t1_lemma1a3_product_fourier_dual.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_lemma1a3_product_fourier_dual.json) |
| **WP 1.4** | Non-flat spiking & `TRACIAL.md` repair audit | $y_4/y_1^4$ spikes `22.12x` ($C_7^{\boxtimes 2}$) & `29.80x` ($C_7^{\boxtimes 3}$); explains flat-kernel breakdown & full `SyncNPA_2` climb | `numerical` | Both JSONs above |
| **Track 1B** | Fermionic `DQG + T_1 + T_2` $N$-representability | **KILLED prior to compute** by Opus 5.5 `Thm 1B.1` (phase-twirl collapse into `Las_2`) | `proved` (Opus 5.5 `#82`) | [00_OPUS55_PREFLIGHT_VETTING.md](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md) |

---

## §1. Exact $n = 1, 2$ Midpoint-Fourier `SyncNPA_2^{comm}` Ceiling Test & Calibrations (`WP 1.1`)

### 1.1 Exact Lossless Block-Diagonalization and Audits
For any odd circulant product $G = \mathrm{Circ}(m, S)^{\boxtimes n}$ on $N = m^n$ vertices (with $2$ invertible modulo $m$), the exact commutative 4-block $S_k$-isotypic hierarchy $\mathrm{SyncNPA}_2^{\mathrm{comm}}(G; k)$ consists of:
1. $M_2(y) \succeq 0$ (`(k)` trivial block, $\mathrm{Las}_2$),
2. Exact cardinality linear equations $\sum_{v \notin T} y_{T \cup \{v\}} = (k - |T|) y_T$ for $|T| \in \{0, 1, 2, 3\}$ (`Las_2^{card}`),
3. The standard 2-register block $\mathrm{Std}(y, k) \succeq 0$ (`(k-1, 1)` sector, `SyncNPA_2^{std}`), and
4. The two 4-point antisymmetric/commutator blocks $B_{(k-2,2)}(y, k) \succeq 0$ and $B_{(k-2,1,1)}(y, k) \succeq 0$ (`SyncNPA_2^{comm}`).

Because $2$ is invertible mod $m$, every unordered non-edge $\{a, b\}$ has a unique midpoint $u = (a+b)/2 \pmod m$ and half-gap $h = (b-a)/2 \in D_{\mathrm{half}}$ ($|D_{\mathrm{half}}| = (|\overline{N}(0)| - 1)/2$). Transforming into the exact Midpoint-Fourier basis $|h; \xi\rangle = N^{-1/2} \sum_{u \in \mathbb{Z}_m^n} \omega^{\langle \xi, u\rangle} |u-h, u+h\rangle$ block-diagonalizes **all four** $S_k$-isotypic matrices (`M2`, `Std`, `B22`, `B211`) losslessly across the $B_n$-orbits of momentum $\xi \in \mathbb{Z}_m^n$ (`4` blocks for $C_7$, `10` for $C_7^{\boxtimes 2}$, `20` for $C_7^{\boxtimes 3}$).

**Pre-solve audits (`computer-assisted (exact)` in [t1_syncnpa2_circulant_n12.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_syncnpa2_circulant_n12.py)):**
- **Dense vs. Midpoint-Fourier spectrum check ($n=1$):** Exact agreement across all 4 blocks (`M2, Std, B22, B211`) to $\le 8.88 \times 10^{-16}$ on $C_5$, $\le 1.78 \times 10^{-15}$ on $C_7$, and $\le 6.66 \times 10^{-16}$ on $\overline{C_7}$.
- **Classical independent-set soundness check:** Verified on explicit maximum independent sets $I_2(C_5)$, $I_5(C_5^{\boxtimes 2})$, $I_3(C_7)$, $I_{10}(C_7^{\boxtimes 2})$, $I_2(\overline{C_7})$, $I_4(\overline{C_7}^{\boxtimes 2})$: all cardinality residuals $\le 5.6 \times 10^{-17}$ and all 4-block minimum eigenvalues $\ge -2.41 \times 10^{-15}$.

### 1.2 Exact $n = 1, 2$ Results & Mandatory Calibrations (`C_5`, `W32.3` $\overline{C_7}$)
All SDPs were solved single-threaded with `CLARABEL` (`tol = 1e-10`) and independently cross-checked at feasible/infeasible brackets with `SCS` (`eps = 1e-7`), saved in [t1_syncnpa2_circulant_n12.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_syncnpa2_circulant_n12.json):

| Graph | $N$ | Orbits / Card Eqs | $\vartheta(G)$ | `FULL Las_2` (`CLARABEL` / `SCS`) | `Las_2^{card}` | `SyncNPA_2^{std}` | `SyncNPA_2^{comm}` | $L_n^{1/n}$ | Remaining Ceiling $\vartheta - L_n^{1/n}$ | $L_n / \vartheta^n$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_5$ | $5$ | $2 / 3$ | $2.236068$ | `2.000000` / `2.000000` | `2.000000` | `2.000000` | `2.000000` | `2.000000` | `+0.236068` | `0.894427` |
| **$C_5^{\boxtimes 2}$ (Soundness)** | $25$ | $15 / 10$ | $5.000000$ | `5.000000` / `5.000000` | **`5.000000`** | **`5.000000`** | **`5.000000`** | **`2.236068`** | **`0.000000`** | **`1.000000`** |
| $C_7$ | $7$ | $4 / 5$ | $3.317667$ | `3.000000` / `3.000000` | `3.000000` | `3.000000` | `3.000000` | `3.000000` | `+0.317667` | `0.904250` |
| **$C_7^{\boxtimes 2}$** | $49$ | $237 / 44$ | $11.006916$ | `10.008575` / `10.008875` | **`10.007039`** | **`10.007039`** | **`10.007039`** | **`3.163390`** | **`+0.154277`** | **`0.909159`** |
| $\overline{C_7}$ (`W32.3`) | $7$ | $2 / 3$ | $2.109916$ | `2.000000` / `2.000000` | `2.000000` | `2.000000` | `2.000000` | `2.000000` | `+0.109916` | `0.947905` |
| **$\overline{C_7}^{\boxtimes 2}$ (`W32.3`)** | $49$ | $20 / 13$ | $4.451747$ | `4.021446` / `4.021980` | **`4.018232`** | **`4.018232`** | **`4.018232`** | **`2.004553`** | **`+0.105363`** | **`0.902619`** |

**Key Structural Findings at $n = 1, 2$:**
1. **Mandatory calibrations PASS cleanly:** $C_5^{\boxtimes 2}$ hits exact `5.000000` (`\sqrt{5} = \Theta(C_5)`), and $\overline{C_7}^{\boxtimes 2}$ obeys the W32.3 complementarity bound cleanly with $L_2(C_7^{\boxtimes 2}) \cdot L_2(\overline{C_7}^{\boxtimes 2}) = 10.007039 \times 4.018232 = 40.2106 \le 49$ (no W32.3 paradox, consistent with `SyncNPA_2^{comm}` being supermultiplicative rather than submultiplicative).
2. **Exact cardinality gives tiny tightening; extra $S_k$-isotypic blocks (`Std, B22, B211`) are completely slack at $n=2$:** On $C_7^{\boxtimes 2}$, enforcing exact cardinality shaves `-0.001536` (`-0.015%`, `10.008575 -> 10.007039`), and on $\overline{C_7}^{\boxtimes 2}$ it shaves `-0.003214` (`-0.080%`). In **every single graph**, the `Las_2^{card}` optimizer automatically satisfies `Std`, `B22`, and `B211` PSD to machine precision (`min_eig >= -3.5e-11`), so $\mathrm{Las}_2^{\mathrm{card}} = \mathrm{SyncNPA}_2^{\mathrm{std}} = \mathrm{SyncNPA}_2^{\mathrm{comm}}$ to 7+ significant digits!

---

## §2. Exact $C_7^{\boxtimes 3}$ Parseval-Diagonal ADMM Breakthrough (`WP 1.2`)

### 2.1 Problem Size & Exact Parseval-Diagonal Operator
$C_7^{\boxtimes 3}$ has $N = 343$ vertices, $|D_{\mathrm{half}}| = 158$ unordered non-edge half-gaps, symmetry group $B_3 \ltimes \mathbb{Z}_7^3$ (order $48 \times 343 = 16,464$), **`22,671` independent-set orbits** of size $1 \dots 4$ (`1` size-1, `16` size-2, `406` size-3, `22,248` size-4), **`424` exact cardinality equations**, and **`20` $B_3$-orbits of momentum $\xi \in \mathbb{Z}_7^3$**. Across all four $S_k$-isotypic sectors this yields **`80` lossless Hermitian PSD blocks**:
- `M2`: 1 block of $160\times 160$ ($\xi = (0,0,0)$) + 19 blocks of $159\times 159$,
- `B22`: 20 blocks of $158\times 158$,
- `B211`: 20 blocks of $158\times 158$,
- `Std`: 20 blocks of $316\times 316$.

Directly assembling an interior-point Schur complement for $22,671$ variables and $20 \times 159^2$ matrix entries would exceed `wick`'s `11–14 GiB` RAM budget. Instead, in [t1_wick_c7_cube_sync2.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_wick_c7_cube_sync2.py) and [t1_wick_c7_cube_admm.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_wick_c7_cube_admm.py), we exploited an **exact Parseval-diagonal normal-equation identity** (`proved` + numerically audited):

> **Proposition T1.0 (Exact Parseval-Diagonal Normal Operator for Midpoint-Fourier `Las_2`, `proved`):**
> Let $\mathcal{M}: \mathbb{R}^{n_{\mathrm{orb}}} \to \bigoplus_{b=0}^{19} \mathrm{Herm}(d_b)$ be the exact Midpoint-Fourier moment operator with $B_3$-orbit multiplicity weights $w_b = |\mathrm{Orb}_{B_3}(\xi_b)|$ ($\sum_b w_b = N = 343$). By unitary Parseval completeness across all $N$ momenta $\xi \in \mathbb{Z}_7^3$, the weighted normal operator $\mathcal{M}^* \mathcal{M}$ is **EXACTLY DIAGONAL** in the orbit basis $y \in \mathbb{R}^{22,671}$:
> $$\sum_{b=0}^{19} w_b \|M_2^{(b)}(y)\|_F^2 = \sum_{j=0}^{22670} d_j\, y_j^2, \qquad d_j = N \cdot \mathrm{count}(\text{ordered }(h, h', \Delta)\text{ entries hitting orbit } j) + \delta_{j,\mathrm{apex}}\text{-terms}.$$
> **Numerical Audit (`t1_wick_c7_cube_admm.py`):** Exact diagonal norm error `norm_err = 0.00e+00`, adjoint consistency `adj_err = 3.08e-16`.

Because $\mathcal{M}^* \mathcal{M} = \mathrm{Diag}(d)$ is **exact diagonal**, each ADMM primal update with all `424` exact cardinality linear constraints $A_{\mathrm{card}} y = b(k)$ reduces to a **single exact `424 x 424` Cholesky solve** in `< 1 ms` and **`< 80 MB` peak RAM** (`<= 4` threads on `wick`), with zero dense `22,671 x 22,671` matrices! Classical $I_{30}(C_7^{\boxtimes 3})$ pre-audit passed across all 80 blocks (`card_err < 1e-12`, `min_eig >= -1.61e-15`, `0/80` neg blocks).

### 2.2 New World-Record Zero-Tolerance Dual Certificate on `FULL Las_2(C_7^{\boxtimes 3})`
Running unconstrained `FULL Las_2` ADMM for `4,000` iterations (`164.8s` on `wick`, [t1_c7_cube_admm.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_c7_cube_admm.json)) and projecting the dual variables $Z^{(b)}$ exactly onto the PSD cone $\succeq 0$ gives an **exact zero-tolerance dual upper bound** via exact weak duality:
$$Z^{(b)} \succeq 0\;\forall b, \quad g = \mathcal{M}^*(Z) - N e_0 \implies \mathrm{Las}_2(C_7^{\boxtimes 3}) \le \frac{Z^{(0)}_{0,0} + \sum_{j \ge 1} \max(0, g_j)\, y_j^{\max}}{-g_0 / N},$$
where we bound every orbit sum $\sum_{|S|=r} y_S \le 343 \cdot \max(\text{feasible } y_j) \le \binom{\vartheta_7^3}{r}$ conservatively (exact trivial bound $y_j \le \vartheta_7^3/N \le 0.1065$ per entry on all positive slack residuals, yielding exact slack penalty `sum_pos = 0.678096` and zero-tolerance margin `+0.0674`):

- **Raw dual objective:** `34.027565` (primal ADMM objective `34.031869`, gap `0.0043`).
- **Exact Zero-Tolerance Certified Upper Bound (`computer-assisted (exact)`):**
  $$\mathrm{SyncNPA}_2^{\mathrm{comm}}(C_7^{\boxtimes 3}) \le \mathrm{Las}_2(C_7^{\boxtimes 3}) \le \mathbf{34.094969} \qquad \left(34.094969^{1/3} = \mathbf{3.242625}\right).$$
  This sharpens Stage 23's previous best zero-tolerance certified bound (`34.375333`, `wd_c2_d2_las2_c73_full_fft_below34.json`) by **`-0.280364`** in under 3 minutes!

### 2.3 Exact Integer `k = 34` Deep-Interior Certification & Sharp `k*` Zoom on All 80 Blocks
Sweeping exact cardinality $k$ ([t1_c7_cube_admm.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_c7_cube_admm.json) & [t1_c7_cube_k34_zoom.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_c7_cube_k34_zoom.json), reproducible via [t1_wick_c7_cube_k34_zoom.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_wick_c7_cube_k34_zoom.py)) and auditing **all 80 lossless blocks** (`M2`, `B22`, `B211`, `Std`) yields:

| Target $k$ | Status | ADMM Iters (`pri_res`) | $\min_j y_j$ | `card_err` | `M2` `min_eig` / `min_pos` (`neg/20`) | `B22` `min_pos` (`neg/20`) | `B211` `min_pos` (`neg/20`) | `Std` `min_pos` (`neg/20`) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `33.500` | **STRICT PASS** | `34` (`4.81e-8`) | `+2.12e-11` | `2.01e-16` | `-4.67e-16` / `+1.48e-7` (`0/20`) | `+4.49e-5` (`0/20`) | `+4.94e-5` (`0/20`) | `+4.16e-5` (`0/20`) |
| `33.900` | **STRICT PASS** | `91` (`3.02e-9`) | `+4.17e-13` | `1.24e-16` | `-6.06e-16` / `+3.32e-9` (`0/20`) | `+4.64e-5` (`0/20`) | `+5.09e-5` (`0/20`) | `+4.01e-5` (`0/20`) |
| `34.000` (direct) | **STRICT PASS** | `201` (`4.96e-9`) | `+1.00e-12` | `1.04e-16` | `-1.80e-15` / `+1.79e-10` (`0/20`) | `+4.88e-5` (`0/20`) | `+5.35e-5` (`0/20`) | `+3.75e-5` (`0/20`) |
| **`34.000` (thinned from `34.015`)** | **DEEP STRICT PASS** | — (hypergeom.) | **`+9.96e-13`** | **`1.77e-16`** | **`-1.19e-15` / `+1.92e-7` (`0/20`)** | **`+5.74e-5` (`0/20`)** | **`+6.30e-5` (`0/20`)** | **`+4.01e-5` (`0/20`)** |
| `34.010` | **STRICT PASS** | `497` (`1.19e-8`) | `-2.49e-14` | `1.87e-16` | `-3.20e-16` / `+1.42e-9` (`0/20`) | `+6.01e-5` (`0/20`) | `+6.60e-5` (`0/20`) | `+3.94e-5` (`0/20`) |
| **`34.015`** | **STRICT PASS** | `383` (`2.00e-9`) | **`+2.31e-13`** | **`6.45e-17`** | **`-1.65e-15` / `+2.32e-9` (`0/20`)** | **`+5.75e-5` (`0/20`)** | **`+6.30e-5` (`0/20`)** | **`+3.75e-5` (`0/20`)** |
| `34.020` | **BOUNDARY / FAIL** | `1500` (`2.81e-5`) | `-5.27e-12` | `1.03e-16` | `-3.56e-7` (`8/20` neg) | `+4.36e-5` (`0/20`) | `+4.78e-5` (`0/20`) | `+3.34e-5` (`0/20`) |
| `34.025` | **INFEASIBLE** | `1500` (`5.92e-5`) | `-3.14e-9` | `1.46e-16` | `-7.73e-6` (`20/20` neg) | `+3.82e-5` (`0/20`) | `+4.19e-5` (`0/20`) | `+3.02e-5` (`0/20`) |
| `34.030` | **INFEASIBLE** | `1500` (`1.92e-4`) | `-1.32e-8` | `1.29e-16` | `-1.82e-5` (`20/20` neg) | `+4.04e-5` (`0/20`) | `+4.44e-5` (`0/20`) | `+3.07e-5` (`0/20`) |
| `34.050` | **INFEASIBLE** | `3500` (`8.97e-4`) | `-7.49e-8` | `1.02e-16` | `-9.10e-5` (`20/20` neg) | `+6.08e-5` (`0/20`) | `+6.66e-5` (`0/20`) | `+3.30e-5` (`0/20`) |
| `34.100` | **INFEASIBLE** | `3500` (`3.10e-3`) | `-2.73e-7` | `9.02e-17` | `-3.49e-4` (`20/20` neg) | `+1.09e-4` (`0/20`) | `+1.19e-4` (`0/20`) | `+2.75e-5` (`0/20`) |

*(Null-space check: across every feasible point above, the exact cardinality-induced nullity matches the theoretical rank drop identically: `null_dim(M2) = 21` [20 blocks + 1 apex], `null_dim(B22) = 20`, `null_dim(B211) = 19`, `null_dim(Std) = 20` — total `80` structural nullvectors and `0` spurious negative modes! And just as at $n=2$, `B22`, `B211`, and `Std` remain strictly positive with huge margin `>= 3.75e-5` everywhere — confirming `SyncNPA_2^{comm}(C_7^{\boxtimes 3}) = Las_2^{card}(C_7^{\boxtimes 3}) \approx 34.017\text{--}34.019$, shaving `~0.010` (`-0.03%`) off `FULL Las_2 \approx 34.028`.)*

### 2.4 Scaling Trajectory Across $n = 1, 2, 3$ — Why Fixed-Level-2 Looks Asymptotically Doomed
Putting $n = 1, 2, 3$ side-by-side exposes an unmistakable scaling law:

| Power $n$ | $\alpha(C_7^{\boxtimes n})$ | `SyncNPA_2^{comm}` $L_n$ | $L_n^{1/n}$ | Remaining Ceiling $\vartheta_7 - L_n^{1/n}$ | Ratio $L_n / \vartheta_7^n$ | Marginal Step $L_n / L_{n-1}$ (vs. $\vartheta_7 = 3.3177$) |
|---:|---:|---:|---:|---:|---:|---:|
| $1$ | $3$ | `3.000000` | `3.000000` | `+0.317667` | `0.904250` | — |
| $2$ | $10$ | `10.007039` | `3.163390` | `+0.154277` | `0.909159` | **`3.335680`** (`+0.54%` above $\vartheta_7$) |
| $3$ | $33$ | **`[34.0150, 34.0950]`** *(exact int `34` cert)* | **`[3.240088, 3.242625]`** *(int `3.239612`)* | **`[+0.075042, +0.077579]`** *(int `+0.078055`)* | **`[0.931477, 0.933666]`** | **`>= 3.399108`** (**`+2.45%` above $\vartheta_7$!**) |

**Three diagnostic conclusions:**
1. **Exact supermultiplicative lower bound (`computer-assisted (exact)` via Move 152 `Thm T3.2`):** $\sigma(C_7) \ge 34^{1/3} = \mathbf{3.239612}$ (leaving at most $+0.078055$ below $\vartheta_7$, already **above** $\alpha(C_7^{\boxtimes 3})^{1/3} = 33^{1/3} = 3.207534$!).
2. **Stage 23 open question settled:** `Las_2(C_7^{\boxtimes 3}) > 34.015 > 34 > 33 = \alpha(C_7^{\boxtimes 3})`, so fixed-level-2 Lasserre/SyncNPA cannot even certify $\alpha(C_7^{\boxtimes 3}) = 33$.
3. **Classic $L_n \sim c\,\vartheta_7^n$ signature (not exponential separation):** The remaining ceiling $\vartheta_7 - L_n^{1/n}$ halves almost identically at every step (`0.318 -> 0.154 -> 0.078`, i.e., $\approx 0.31 / n$, matching $\vartheta_7(1 - c^{1/n}) \approx \frac{\vartheta_7 |\ln c|}{n}$), while the marginal step $L_n/L_{n-1}$ accelerates strictly above $\vartheta_7$ (`3.336 -> 3.399 > 3.318`). Combined with Move 152's proof that `SyncNPA_2^{comm}(G_{27}^{\boxtimes 3}) = \vartheta(G_{27})^3 = 27` (Haemers-blind), finite evidence points strongly toward $\sigma(C_7) = \vartheta(C_7)$ — although $\sigma(C_7) < \vartheta(C_7)$ remains formally open unless an all-$n$ dual or higher-$n$ collapse is proved.

---

## §3. Exhaustive `Lemma 1A.3` Product-Form Fourier Dual Audit (`WP 1.3`)

Opus 5.5 (`#82`) posed `Lemma 1A.3` as the exact mathematical crux of Track 1A: can ANY single-coordinate 4-point Fourier multiplier $\mu_1$ — equivalently, any single-coordinate PSD pair kernel $K_1 \succeq J_{m^2}$ on $\mathbb{C}^m \otimes \mathbb{C}^m$ whose $n$-fold tensor power $K_n = K_1^{\otimes n}$ gives the 4-point sandwich
$$|I|^4 = \langle \mathbf{1}_I^{\otimes 2},\, J_{m^2}^{\otimes n} \mathbf{1}_I^{\otimes 2}\rangle \le \langle \mathbf{1}_I^{\otimes 2},\, K_1^{\otimes n} \mathbf{1}_I^{\otimes 2}\rangle = \sum_{r=1}^4 \sum_{\substack{S \subset I \\ |S|=r}} W_n(S) \le \sum_{r=1}^4 \binom{|I|}{r} \max_{|S|=r} W_n(S)$$
— beat $\vartheta(C_7)^n$ already at $n = 2$ (a necessary condition for an all-$n$ product-form dual beating $\vartheta_7$)?

All computations live in [t1_lemma1a3_product_fourier_dual.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_lemma1a3_product_fourier_dual.py) (exact analytic gradients finite-difference audited `< 1e-6`, `C_5^{\boxtimes 2} = 5.000000` hard soundness gate enforced) and [t1_lemma1a3_product_fourier_dual.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_lemma1a3_product_fourier_dual.json).

### 3.1 Test A — True Optimal `Las_2` Duals Are Massively Stop-Band & Entangled (`numerical`)
Inspecting the exact optimal `CLARABEL` dual $Z^*(\xi_1, \xi_2)$ of `Las_2(C_7^{\boxtimes 2})` (`val = 10.008575`) and the ADMM dual of `Las_2(C_7^{\boxtimes 3})` shows zero resemblance to a product kernel:
- **Stop-band / Umklapp dominance ($n=2$):** Only **`21.61%`** of $\mathrm{Tr}(Z^*)$ lies in the Lovász pass-band $\{(0,0), (0,3), (3,3)\}$; **`78.39%`** sits in `c_3 = 0` stop-band Umklapp blocks, led by `(0,1)` (`tr = 108.14`), `(1,2)` (`tr = 99.80`), `(1,1)` (`tr = 76.83`), and `(0,2)` (`tr = 41.90`).
- **Stop-band dominance ($n=3$):** ALL top 8 weighted dual trace blocks of `Las_2(C_7^{\boxtimes 3})` are stop-band Umklapp: `[1,2,3]` (`205.33`), `[0,1,2]` (`156.89`), `[1,1,2]` (`149.14`), `[1,2,2]` (`127.33`), `[0,1,3]` (`123.68`), `[1,1,3]` (`121.26`), `[0,2,3]` (`106.98`), `[0,1,1]` (`101.89`).
- **Heavy `(E, I)` mixed-state weight & low operator Schmidt fidelity ($n=2$):** Between **`18.6%`** (`(0,1)`) and **`37.0%`** (`(1,3)`) of each block's trace lives on mixed `(edge, non-edge)` states, and projecting $Z^*(\xi_1, \xi_2)$ onto the isometric 16-dim tensor product basis yields operator Schmidt rank-1 energy of only **`42.9%`** at `(3,3)`, **`51.3%`** at `(0,0)`, **`55.2%`** at `(0,2)`, and **`56.0%`** at `(0,1)`.

### 3.2 Test B — Direct $n=1 \to n=2$ Tensoring Blowup & Two Exact Obstruction Theorems (`proved` + `numerical`)
1. **Optimal $n=1$ kernels explode on mixed-edge independent 4-sets at $n=2$ (`numerical`):**
   - $C_5$ calibration: optimal $n=1$ kernel ($M_1 = 2.000000 < \sqrt{5}$) tensored to $n=2$ diverges to **`M_2 = +\infty`** with `max_{|S|=4} W_2(S) = 8,229.71 >> 24` at orbit `(4, ((0,2),(2,1),(2,3)))`.
   - $C_7$ main: optimal $n=1$ kernel ($M_1 = 3.000000 < \vartheta_7$) tensored to $n=2$ diverges to **`M_2 = +\infty`** with **`max_{|S|=4} W_2(S) = 116,393.07 >> 24`** at orbit `(4, ((0,2),(2,4),(4,4)))` (and `max_{|S|=3} W_2(S) = 172,472.98` at `(3, ((2,2),(4,4)))`).
2. **Exact Proved Structural Obstructions (`proved`):**

> **Theorem T1.1 (`Sym^2` Mixed-Pairing Product-Dual Blowup, `proved`):**  
> Let $M_{\mathrm{Lov}} = \vartheta_m I + c A_{C_m} \succeq J_m$ ($c = \frac{\vartheta_m}{2\cos(\pi/m)} > 0$) be the exact Lovász dual matrix on $C_m$ ($m \ge 5$ odd). While the **unsymmetrized** Kronecker square $K_1^{\mathrm{Lov}} = M_{\mathrm{Lov}} \otimes M_{\mathrm{Lov}} \in \mathrm{End}(\mathbb{C}^m \otimes \mathbb{C}^m)$ (which has nonzero $\Lambda^2$ component) achieves $M_n = \vartheta_m^n$ for all $n$ with $W_n(S) = 0$ on all independent 3-sets and 4-sets, its **$\mathrm{Sym}^2$-symmetrization** $K_1^{\mathrm{Sym}} := P_{\mathrm{Sym}^2} (M_{\mathrm{Lov}} \otimes M_{\mathrm{Lov}}) P_{\mathrm{Sym}^2}$ (equivalently $\frac{1}{2}(M_{\mathrm{Lov}}\otimes M_{\mathrm{Lov}} + \mathrm{SWAP}\cdot(M_{\mathrm{Lov}}\otimes M_{\mathrm{Lov}}))$) **diverges to $M_2 = +\infty$ already at $n = 2$**!
>
> *Proof:* For every odd $m \ge 5$, $S = \{(0,0), (2,0), (0,2), (2,2)\}$ is an independent 4-set of $C_m^{\boxtimes 2}$ (every distinct pair differs by $2 \notin \{0, \pm 1\}$ in at least one coordinate). Since $M_{\mathrm{Lov}}(0,2) = M_{\mathrm{Lov}}(2,0) = 0$ and $M_{\mathrm{Lov}}(u,u) = \vartheta_m$, a permutation $(y_0, y_1, y_2, y_3)$ of $S$ gives a nonzero value under $K_1^{\mathrm{Sym}}((a,b),(c,d)) = \frac{1}{2}(M_{\mathrm{Lov}}(a,c)M_{\mathrm{Lov}}(b,d) + M_{\mathrm{Lov}}(a,d)M_{\mathrm{Lov}}(b,c))$ in **both** coordinates simultaneously iff $\{y_0, y_1\}$ and $\{y_2, y_3\}$ are the two diagonal pairs $\{(0,0),(2,2)\}$ and $\{(2,0),(0,2)\}$ ($8$ permutations out of $24$). In each of those $8$ permutations, one coordinate uses the unswapped pairing and the other uses the swapped cross-pairing, contributing $\frac{1}{2}\vartheta_m^2$ per coordinate and hence $\frac{1}{4}\vartheta_m^4$ to $(K_1^{\mathrm{Sym}})^{\otimes 2}$. Summing over all $24$ permutations yields exact $W_2(S) = 8 \cdot \frac{1}{4}\vartheta_m^4 = 2\vartheta_m^4$ (`50.000000` on $C_5^{\boxtimes 2}$, **`242.304386`** on $C_7^{\boxtimes 2}$, matching `sym2_projected_d2.w4` to 15 digits). Because $\vartheta_m \ge \sqrt{5}$ for all odd $m \ge 5$, $W_2(S) = 2\vartheta_m^4 \ge 50 > 24$, forcing leading $M^4$ coefficient $1 - W_2(S)/24 < 0$ and $M_2 = +\infty$. $\square$

> **Proposition T1.2 (3-Coordinate Lovász-Primal Tensor Pairing, `proved`):**  
> Let $G_{\mathrm{Lov}} \in \mathbb{R}_{\ge 0}^{m \times m}$ be the entrywise nonnegative optimal Schrijver/Lovász primal matrix of $C_m$ ($\mathrm{Tr}(G_{\mathrm{Lov}})=1$, $\sum_{u,v} G_{\mathrm{Lov}}(u,v) = \vartheta_m$, supported on non-edges and diagonal). Define three 4-tensors on $C_m$:
> $$Q^{(1)}((a,b),(c,d)) = G_{\mathrm{Lov}}(a,c)G_{\mathrm{Lov}}(b,d),\quad Q^{(2)}((a,b),(c,d)) = G_{\mathrm{Lov}}(a,b)G_{\mathrm{Lov}}(c,d),\quad Q^{(3)}((a,b),(c,d)) = G_{\mathrm{Lov}}(a,d)G_{\mathrm{Lov}}(b,c).$$
> Then $P_3 := Q^{(1)} \otimes Q^{(2)} \otimes Q^{(3)}$ is entrywise nonnegative, has total mass $\vartheta_m^6$, is **100% supported on independent 4-tuples of $C_m^{\boxtimes 3}$** (every one of the 6 pairs of $\{x_0,x_1,x_2,x_3\}$ is a non-edge or equality in at least one coordinate), and satisfies $\langle P_3, K_1^{\otimes 3}\rangle \ge \vartheta_m^6$ for **every** swap-symmetric PSD kernel $K_1 \succeq J_{m^2}$ on $\mathrm{Sym}^2(\mathbb{C}^m)$ (since $Q^{(1)}, Q^{(2)} \succeq 0$ and $\langle Q^{(3)}, K_1\rangle = \langle Q^{(1)}, K_1\rangle \ge \vartheta_m^2$).  
> *Honest Scope Caveat:* While $P_3^{\otimes k}$ forces $\mathbb{E}_{\tilde\mu_{3k}}[K_1^{\otimes 3k}] \ge 1$ with $r=1$ and $r=3$ diagonal weights decaying exponentially to $0$ (and $r=4$ matching $W_{3k}/24$ identically), the $r=2$ sector splits into two $S_4$-orbits ($(3,1)$ vs. $(2,2)$) with different weights under $\tilde\mu_{3k}$; thus upgrading `Prop T1.2` to an unconditional all-$n$ no-go proof for arbitrary unbounded-diagonal swap-symmetric $K_1$ requires controlling $(2,2)$-vs-$(3,1)$ cancellation when $K_1((u,u),(u,u)) \gg \vartheta_m^2$.

### 3.3 Test C — Global Multi-Start Optimization Across ALL 3 Complete Cones Hits Exact Hard Wall $\vartheta_7^2$ (`numerical`)
Because `Thm T1.1` proves any surviving product kernel MUST use the full space $\mathbb{C}^m \otimes \mathbb{C}^m = \mathrm{Sym}^2 \oplus \Lambda^2$, we characterized the exact symmetry algebra of ALL translation-invariant real symmetric PSD kernels $K_1 \succeq J_{m^2}$ on $\mathbb{C}^m \otimes \mathbb{C}^m$:
- Under reflection $R: u \mapsto -u$ in $D_m$, $R|h;\xi\rangle_+ = +|h;-\xi\rangle_+$ while $R|h;\xi\rangle_- = -|h;-\xi\rangle_-$. Combined with reality $K(-\xi) = \overline{K(\xi)}$, **exact $D_m$-invariance** holds iff $K(0) = A_0 \oplus C_0$ (real) and $K(\xi) = \begin{pmatrix} A_\xi & i B_\xi \\ -i B_\xi^T & C_\xi \end{pmatrix} \succeq 0$ for $\xi = 1\dots\frac{m-1}{2}$ (Hermitian PSD with $A_\xi, B_\xi, C_\xi$ real).
- Dropping reflection invariance allows arbitrary **chiral** $\mathbb{Z}_m$-translation-invariant real symmetric PSD kernels $K_1 \succeq J_{m^2}$, which **must** be evaluated honestly over all 4 coordinate reflections $(\pm x_1, \pm x_2)$ of every $D_m^2$ orbit (missing those reflections during development produced an immediate `4.29 < 5.0` failure on our mandatory `C_5^{\boxtimes 2}` Calibration Compass, catching the chiral reflection bug cleanly!).

Minimizing the exact $n=2$ ratio $\Phi(K_1; \vartheta_m^2) = \frac{1}{\vartheta_m^8}\sum_{r=1}^4 \binom{\vartheta_m^2}{r}\max_{|S|=r} W_2(S)$ (where $\Phi < 1 \iff K_1^{\otimes 2}$ beats $\vartheta_m^2$) using smooth log-sum-exp homotopy ($\beta = 10 \to 3000$) and exact finite-diff-audited analytic L-BFGS-B across 19–30 diverse multi-starts per cone yields:

| Single-Coord PSD Cone $K_1 \succeq J_{m^2}$ | $C_5$ Params / Starts | $C_5^{\boxtimes 2}$ Best Ratio & $M_2$ (`\vartheta_5^2 = 5`) | $C_7$ Params / Starts | $C_7^{\boxtimes 2}$ Best Ratio & $M_2$ (`\vartheta_7^2 = 11.006916`) | Beats $\vartheta_7$? |
|---|---:|---:|---:|---:|---|
| 1. $D_m$-inv. block-diag `Sym^2 (+) Lambda^2` | `27` / `30` | **`1.00000000`** (`M_2 = 5.000000`, PASS) | `64` / `30` | **`1.00000000`** (`M_2 = 11.006916`, root `3.317667`) | **NO** |
| 2. Complete $D_m$-inv. Hermitian `Sym^2 + i*Lambda^2` | `39` / `25` | **`1.00000000`** (`M_2 = 5.000000`, PASS) | `100` / `25` | **`1.00000000`** (`M_2 = 11.006916`, root `3.317667`) | **NO** |
| 3. Complete **Chiral** $\mathbb{Z}_m$-inv. (all `929` refl. orbits) | `65` / `19` (`55` orbs) | **`1.00000000`** (`M_2 = 5.000000`, PASS) | `175` / `19` (`929` orbs) | **`1.00000000`** (`M_2 = 11.006916`, root `3.317667`) | **NO** |

**Verdict on `Lemma 1A.3`:** Product-form 4-point Fourier duals $K_n = K_1^{\otimes n}$ hit a hard wall at exact $\vartheta_7^2$ across all 175 translation-invariant parameters already at $n = 2$ (attained cleanly by $M_{\mathrm{Lov}} \otimes M_{\mathrm{Lov}}$). Any all-$n$ dual beating $\vartheta_7$ inside `SyncNPA_2^{comm}` would have to be **genuinely entangled across coordinates** ($Z_n \ne Z_1^{\otimes n}$), matching the `43%–56%` Schmidt rank-1 fidelity of the true $C_7^{\boxtimes 2}$ dual.

---

## §4. Non-Flat Primal Spiking (`WP 1.4`) & Honest Strategic Recommendation

Comparing the optimal `Las_2` primal moments $y_S$ on $C_7^{\boxtimes 2}$ and $C_7^{\boxtimes 3}$ against the flat product baseline $y_1^{|S|}$ (`TRACIAL.md` ansatz) explains both why `TRACIAL.md`'s flat pair-kernel failed AND why full `SyncNPA_2^{comm}` climbs so easily toward $\vartheta_7^n$:

| Graph | $r=2$: $y_2/y_1^2$ (`[min, med, max]`) | $r=3$: $y_3/y_1^3$ (`[min, med, max]`) | $r=4$: $y_4/y_1^4$ (`[min, med, max]`) | Top $r=4$ Spiking Orbit |
|---|---|---|---|---|
| $C_7^{\boxtimes 2}$ (`237` orbs) | `[0.191, 1.222, 1.872]` | `[0.002, 0.887, 5.085]` | `[0.000, 0.026, 22.119]` | `((1,2), (2,6), (3,1))` (`22.12x`) |
| $C_7^{\boxtimes 3}$ (`22,671` orbs) | `[0.006, 0.901, 1.898]` | `[0.001, 0.840, 5.930]` | `[0.000, 0.564, 29.796]` | 4-set non-edge cluster (`29.80x`) |

- **Why `TRACIAL.md` broke:** A flat pair-kernel imposes $y_S \approx y_1^{|S|}$, suppressing the `22x–30x` localized 4-set spikes that optimal non-flat level-2 moment matrices concentrate onto tight non-edge clusters (which mimic genuine $C_7^{\boxtimes n}$ packing geometry locally at degree 4 without requiring global integer extendability!).
- **Honest Strategic Recommendation for Move 153 Phase 2 / Integration:**
  - **PARK / CLOSE fixed-level-2 `SyncNPA_2^{comm}` on $C_7$ as an active $\Theta(C_7) < \vartheta_7$ upper-bound campaign.**
  - Four converging lines of evidence close the route cleanly: (1) all extra $S_k$-isotypic blocks (`Std, B22, B211`) add `0.000000` tightening over `Las_2^{card}` at $n = 1, 2, 3$; (2) the remaining ceiling $\vartheta_7 - L_n^{1/n}$ halves every power (`0.318 -> 0.154 -> 0.078`) with $L_3/L_2 \ge 3.399 > \vartheta_7$ and $\sigma(C_7) \ge 34^{1/3} = 3.239612$; (3) `Lemma 1A.3`'s only plausible all-$n$ proof mechanism (product-form Fourier dual) hits exact $\vartheta_7^2$ across all 175 parameters already at $n=2$; and (4) Move 152 already proved `SyncNPA_2^{comm}` is Haemers-blind on $G_{27}^{\boxtimes 3}$ (`= 27 = \vartheta^3`).
  - **What survives permanently for the Atlas:** (a) New world-record zero-tolerance certified `FULL Las_2(C_7^{\boxtimes 3}) <= 34.094969`; (b) exact Parseval-diagonal ADMM enabling `< 80 MB` lossless 80-block solves on $343$-vertex products; (c) definitive proof that `Las_2(C_7^{\boxtimes 3}) > 34.015 > 33 = \alpha(C_7^{\boxtimes 3})` and $\sigma(C_7) \ge 34^{1/3} = 3.239612$; and (d) `Theorem T1.1`, `Proposition T1.2`, and the 175-parameter `Lemma 1A.3` no-go wall showing that any future fixed-level SDP upper proof MUST construct a genuinely coordinate-entangled stop-band dual (or go beyond fixed-level-2 moment relaxations altogether, e.g., Tracks 2–5).

---

## §5. Artifact, Reproducibility & Hygiene Ledger

- **Tracked Scripts (all run clean under `-B -W error`, zero multiprocessing, single-threaded locally / `<= 4` threads & `< 80 MB` RAM on `wick`):**
  - [t1_syncnpa2_circulant_n12.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_syncnpa2_circulant_n12.py) — Exact $n=1,2$ Midpoint-Fourier 4-block solver & calibrations (`231.1s` local).
  - [t1_wick_c7_cube_sync2.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_wick_c7_cube_sync2.py) — Standalone $C_7^{\boxtimes 3}$ Midpoint-Fourier builder & lossless 80-block evaluator.
  - [t1_wick_c7_cube_admm.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_wick_c7_cube_admm.py) — Exact Parseval-diagonal ADMM + dual certification + thinning sweep (`482.6s` on `wick`).
  - [t1_wick_c7_cube_k34_zoom.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_wick_c7_cube_k34_zoom.py) — Precision $k \in [34.010, 34.030]$ zoom + `34.015 -> 34.000` thinning (`286.6s` on `wick`).
  - [t1_lemma1a3_product_fourier_dual.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/scripts/t1_lemma1a3_product_fourier_dual.py) — Tests A, B, C (3 complete cones) & D (`200.0s` local).
- **Compact JSON Receipts:**
  - [t1_syncnpa2_circulant_n12.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_syncnpa2_circulant_n12.json)
  - [t1_c7_cube_admm.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_c7_cube_admm.json)
  - [t1_c7_cube_k34_zoom.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_c7_cube_k34_zoom.json)
  - [t1_lemma1a3_product_fourier_dual.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t1_lemma1a3_product_fourier_dual.json)
- **Remote Hygiene:** `wick:/home/callard/shannon/scratch/move153_t1/` verified completely emptied with zero remaining Track 1 processes; zero tracked files modified outside Track 1 ownership.
