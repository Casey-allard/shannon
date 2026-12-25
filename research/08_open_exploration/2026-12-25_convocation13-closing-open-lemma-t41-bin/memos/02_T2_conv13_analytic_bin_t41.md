# Convocation 13 — Chair T2 Memo (Analytic Fourier Theorist): General-`T` Parseval Duality, `doth` Reclassification, Exact `r_1^{\otimes n}` Ceiling, and Slice-Coupled Move 53 Falsifiers

- **Date:** 2026-12-25
- **Role:** Chair T2 — Analytic Fourier Theorist (`Casey-allard/shannon`)
- **Anchor:** `origin/main` `65c6a1a9b` (post-Move 52)
- **Corridor (unchanged — both `<` and `=` remain open):** `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`d=700` `C23`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`u_1 = 0.554958132`, `c_2 = 0.801937736`, `c_3 = 0.356895868`, `log-gap = 0.0178903522`).
- **Obstruction matrix count:** `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51` (`docs/OBSTRUCTION_MATRIX.json`).
- **Scope & hygiene:** This file only. All local verification checks ran single-threaded (`OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 python3 -B`), strictly zero-matmul, zero stray files or binaries.
- **Forbidden items respected:** Zero resurrection of 1-point Galois norm (`T1-C3-U` / `B50` / `17-B3`), fixed-level `P_0`-loc `m_n^{qc}` (`52-C`), `S4-PIVOT-1/2` (`51-A/B`), naive `W_B0_frac -> 0`, `M-T4-2 >= 80% w_2/n`, `49B W(y)/U^3`, `T4-KILL-1`, `k=1` saturation (`51-C`), `RLT-3 A2`, `Track M`, `Cay(S_7)`, `IDel`, `H_9^4/H_12^3`, or `B16/B38/B39`.

---

## 0. Mandatory Prior-Art Query Receipts (`AGENTS.md` Rule 2)

Executed **before** proposing any mechanism:

| Query (`PYTHONDONTWRITEBYTECODE=1 python3 -B`) | Exact Hits Surfaced |
| :--- | :--- |
| `scripts/atlas_query.py --open-seams` | 6 open seams `S1`–`S6` (`S1`: all-$n$ `u_1`-face / `R_phi` / `s > u_1`; `S2`: `alpha_qc`; `S3`: non-PSD/pos-map/rank Vrana; `S4`: `Q_H` one-way; `S5`: coupled $\vartheta_3^{S_3}$; `S6`: Track M/W). |
| `scripts/atlas_query.py --search` (single primitives: `Fourier`, `hypercontractivity`, `Parseval`, `entropy`, `uncertainty`, `additive`, `binary`, `shift`, `tiling`) | `Fourier` → 9 buckets (`B09, B12, B17–19, B35, B45, B50, B51`) + `S1`; `hypercontractivity` → `B09` + `S1`; `Parseval` → `B09, B21`; `entropy` → 10 buckets (`B07, B20, ...`) + 2 seams; `uncertainty` → `S1`; `additive` → 7 buckets (`B09, B12, ...`); `shift` → `B36`; `binary` / `tiling` → 0 buckets. (Combined multi-word query returned 0.) |
| `scripts/archive_search.py "Fourier filter hypercontractive uncertainty principle Parseval"` | 8 hits incl. `Conv 10/12 T2`, `Conv 7 T2`, `2026-12-23 T2-3`, `PHASE12_SYNTHESIS.md` (`H_2(p)+H_2(q) >= n ln 7` direction & `p1^{otimes n}` Fourier-width kill at `0.7861523`). |
| `scripts/archive_search.py "doth daneg M-T4-1 S87 u_1 binary indicator I+T"` | 8 hits incl. `PROOF_NOTE_BIN_T41.md`, `move52/README.md`, `00_BLACKBOARD_BRIEF.md`, `move51/README.md`, `Conv 12 A1`. |
| `scripts/archive_search.py "Bonami Beckner hypercontractivity Fourier majorization"` | 8 hits incl. `Stage 26 Trap HC-1` (`rho_HC(7,4) <= 0.5091`), `Stage 33` bimodal junta anti-BB, `Stage 29` global hypercontractivity (`KLLM`), `Stage 36` (`6.97` single-step BB kill). |
| `scripts/archive_search.py "reverse hypercontractivity Bhattacharyya R_phi entropy"` | 8 hits incl. `Stage 26 Cycle 2` Bhattacharyya midpoint KL–Shearer (`c_KL^*`), `Stage 28 C3` chiral fiber Bhattacharyya (`0.788217^n`). |
| `scripts/archive_search.py "S87 W6_B3 C_1 KKT fluid"` | 8 hits incl. `WAVE6/W6_B3.md`, `move51/PROOF_NOTE_T41.md` (`m_* = 2218112/77998197`). |
| `scripts/archive_search.py "17-B3 subcube packing period-2 S_x"` | 8 hits incl. `CYCLE17_FRONTIER_REPORT.md` §3 (`S_x^{(2m)}` exact construction) and `FORENSIC_RECOVERY_AUDIT.md` (notes 1-point vs multi-observer distinction). |
| `scripts/archive_search.py "non-product shift T subset additive energy"` | 8 hits incl. `S33_B` (`G_27^2` supermultiplicativity), `upper_attack_v6/gen1` (`C_5` nonlinear codes kill additive-energy bounds). |
| `scripts/archive_search.py "Gowers U2 binary indicator spectral concentration"` | 8 hits incl. `Stage 29` (`U^2/U^3` scaling), `Stage 22 wedge_d_c1` (true IS sits between Bernoulli and linear code in `U^2/U^3`), `Stage 25` (`BSG + F_7-PFR`). |

**One-sentence broken-assumption statement for each new element proposed here:**
- **Thm `T2-1` (General-`T` Parseval Identity & `doth` Reclassification):** Escapes `Move 52-B`'s product-only $T$ assumption and corrects Move 52's mislabeling of `S_2` (`|xi_j| = 2`) as "negative-sign mixed modes" by exposing the exact partition of $\mathbb{Z}_7^n$ into $S_{\mathrm{dc}}, S_1, S_2, S_{\mathrm{neg,odd}}, S_{\mathrm{neg,even}}, S_{\mathrm{null}}$.
- **Thm `T2-2` (`r_1^{\otimes n}` Adversarial Counter-Model & Sign-Reversal Law):** Escapes `B09` (pure Parseval/`T_rho`) and `B12` (`U^2` energy) diagnostic blindness by exhibiting the exact non-binary autocorrelation $r_1^{\otimes n}$ that defeats **every** shift set $T \subseteq \{0,1\}^n$ and **every** weighted $\tau \in \Delta(\{0,1\}^n)$ at **all** $\mathbf{s} \ge u_1^n$ — proving binary integrality $\mathbf{1}_I \in \{0,1\}^{7^n}$ is mathematically indispensable.
- **Thm `T2-3` (Unconditional `Psi(J; s) <= vt_7^n` Ceiling & Binary KKT):** Corrects `PROOF_NOTE_BIN_T41.md` §3's literal tension with $\varepsilon_n \to 0$ (replacing it with the non-circular contradiction inequality $c_0 - C\varepsilon_n$) and avoids `B50` / `T4-KILL-1` by deriving exact binary single-flip KKT inequalities at $s_0 > u_1$.
- **Thm `T2-4` & `T2-SLICE-m` (Unconditional Slice Spectral Floors):** Escapes `r_1^{\otimes n}` (and `B09`'s missing binary integrality hypothesis) by invoking $\mathbf{1}_I(x) \in \{0,1\}$ and $\alpha(C_7^{\boxtimes m}) < \vartheta_7^m$ on $m$-coordinate slices, while honestly flagging that slice marginals alone do not force joint $B_0^n \setminus \{0\}$ mass.
- **Move 53 Falsifiers (`M53-T2-A/B/C`):** Escape `52-B`'s product-only $T$ and $u_1$-only ceiling by measuring (A) exact non-product/weighted shift optimization $C_{I,\gamma_k(s_0)}$, (B) `s_0 > u_1` `T_right` active-edge penalty $\Delta_{\mathrm{act}}$ and `C_7^5..C_7^8` `k = n-2..n` transition against binary KKT, and (C) `M53` joint-vs-marginal `B_0` leakage across $C_7^{2..8}$ vs `C_5` controls and `q_1^{\otimes n}`.

---

## 1. Q1 — Analytic/Fourier Attack on `Open Lemma T4-1-BIN` Strictly at $s_0 > u_1$

### 1.1 Notation & Normalized Spectral Probability Measure

Set $c_j := \cos(2\pi j/7)$ ($c_1 = 0.623490, c_2 = -0.222521, c_3 = -0.900969$), $u_1 = -1/(2c_3) = 1/(2\cos(\pi/7)) = 0.5549581321$, $\vartheta_7 = 7/(1 + 2u_1) = 3.3176672074$, and $\lambda_s(\xi) := 1 + 2s\cos(2\pi\xi/7)$, $\Lambda_{\mathbf{s}}(\xi) := \prod_{j=1}^n \lambda_{s_j}(\xi_j)$. At $s = u_1$:
$$\lambda_{u_1}(0) = 2.109916, \quad \lambda_{u_1}(\pm 1) = 1.692021, \quad \lambda_{u_1}(\pm 2) = 0.753020, \quad \lambda_{u_1}(\pm 3) = 0.$$
At $s_0 = 0.580$: $\lambda_{0.58}(0) = 2.160000, \lambda_{0.58}(\pm 1) = 1.723248, \lambda_{0.58}(\pm 2) = 0.741876, \lambda_{0.58}(\pm 3) = -0.045124 < 0$. Define the DC-excess rate $\beta(s_0) := \ln\bigl(\frac{1+2s_0}{1+2u_1}\bigr)$ ($\beta(0.580) = 0.0234599$, $\beta(0.600) = 0.0418091$, $\beta(1.000) = 0.3519639$).

Using Move 52-B's DFT convention $\hat f(\xi) = \sum_{x \in \mathbb{Z}_q^n} f(x)\omega^{-\xi\cdot x}$ ($\omega = e^{2\pi i/q}$), define for any nonempty $J \subseteq \mathbb{Z}_q^n$ its **Fourier probability measure**:
$$q_J(\xi) := \frac{|\widehat{\mathbf{1}_J}(\xi)|^2}{q^n |J|} \in \Delta(\mathbb{Z}_q^n), \qquad q_J(0) = \frac{|J|}{q^n} =: \rho_J, \qquad q_J(\xi) \le q_J(0).$$
By Parseval, $\frac{|J|}{\Psi(J; \mathbf{s})} = \frac{\mathbf{1}_J^\top W_{\mathbf{s}} \mathbf{1}_J}{|J|} = \mathbb{E}_{\xi \sim q_J}[\Lambda_{\mathbf{s}}(\xi)]$. For **every** independent set $I \subseteq C_q^{\boxtimes n}$:
$$\mathbb{E}_{\xi \sim q_I}[\Lambda_{\mathbf{s}}(\xi)] = 1 \qquad \forall\, \mathbf{s} \in \mathbb{R}^n.$$

### 1.2 **PROVED** — Theorem `T2-1`: General-`T` (Product & Non-Product & Weighted) Convolution Identity and Exact `doth` vs `daneg` Mechanism

For **every** independent set $I \subseteq C_q^{\boxtimes n}$, **every** nonempty subset $T \subseteq \{0, 1\}^n$ (product **or** non-product), and **every** probability measure $\tau \in \Delta(\{0, 1\}^n)$ (weighted/convex shift invasion $u_{I, \tau} := \frac{1}{|I|}\mathbf{1}_I * \tau$):

1. Disjointness $\{I + t : t \in \{0,1\}^n\}$ gives $\widehat{u_{I,\tau}}(\xi) = \frac{1}{|I|}\widehat{\mathbf{1}_I}(\xi)\hat\tau(\xi)$ (with $\tau = u_T$ giving binary $J = I + T$ of exact size $|I|\cdot|T|$). Defining $d_\tau(\xi) := |\hat\tau(\xi)|^2 \in [0, 1]$ ($d_\tau(0) = 1$, $d_T := d_{u_T}$):
   $$\frac{1}{g(I, \tau; \mathbf{s})} := \frac{|I|}{\Psi(I, \tau; \mathbf{s})} = \mathbb{E}_{\xi \sim q_I}\!\bigl[\Lambda_{\mathbf{s}}(\xi)\, d_\tau(\xi)\bigr] = 1 - \mathbb{E}_{\xi \sim q_I}\!\Bigl[\Lambda_{\mathbf{s}}(\xi)\,\bigl(1 - d_\tau(\xi)\bigr)\Bigr] = \tau^\top C_{I,\mathbf{s}}\,\tau,$$
   where $(C_{I,\mathbf{s}})_{t,t'} := \mathbb{E}_{x \in I}[d_{\mathbf{s}}(x + t - t')]$ is a $2^n \times 2^n$ translation-invariant kernel on $\{0, 1\}^n$ ($C_{I, u_1} \succeq 0$, diag $= 1$).

2. **Exact label correction on Move 52-B (`doth` is NOT negative-sign mixed modes!):**
   In `m52b_binary_inflation_wick.py` line 269, `is_b0` checked `xi != 0 && xi != 1 && xi != 6` — i.e., the **adjacency ball** $S_1 := \{0, \pm 1\}^n \setminus \{0\}$, **NOT** the Lovász positive-eigenvalue support $B_0^{\mathrm{Lov}} := \{0, \pm 1, \pm 2\}^n$. Partitioning $\mathbb{Z}_7^n$ at $\gamma_k(s_0) = (s_0^k, u_1^{n-k})$ ($s_0 > u_1$) into six exact disjoint classes:
   - $S_{\mathrm{dc}} = \{0\}$ (weight $> 0$, $d_T = 1$, $\Delta = 0$);
   - $S_1 = \{0, \pm 1\}^n \setminus \{0\}$ (`m52b`'s `B0`, weight $> 0$);
   - $S_2 = \{0, \pm 1, \pm 2\}^n \setminus \{0, \pm 1\}^n$ (`m52b`'s **`oth`**, **100% strictly positive $\Lambda$**, containing at least one coordinate with $|\xi_j| = 2$!);
   - $S_{\mathrm{neg,odd}} = \{\xi : \xi_P \in \{0, \pm 1, \pm 2\}^{n-k},\; r(\xi_A) \text{ odd}\}$ (strictly negative $\Lambda$);
   - $S_{\mathrm{neg,even}} = \{\xi : \xi_P \in \{0, \pm 1, \pm 2\}^{n-k},\; r(\xi_A) \ge 2 \text{ even}\}$ (strictly positive $\Lambda$);
   - $S_{\mathrm{null}} = \{\xi : \exists j > k,\; |\xi_j| = 3\}$ (exact $\Lambda = 0$).

   Here $r(\xi_A) := \#\{j \le k : |\xi_j| = 3\}$ and `daneg` $= \Delta(S_{\mathrm{neg,odd}}) + \Delta(S_{\mathrm{neg,even}})$.

   **Why `doth < 0` and $|\mathrm{doth}| / \mathrm{daneg} \in [2.77, 5.42]$:**
   1. **Sign:** Every mode in $S_2$ has $\Lambda_{\gamma_k(s_0)}(\xi) > 0$, so damping $d_T \le 1$ produces **`doth < 0`** (helps inflation). In contrast, $S_{\mathrm{neg,odd}}$ has $\Lambda < 0$ (dominating $S_{\mathrm{neg,even}}$ by $>300\times$ at $s_0 = 0.580$), so damping produces **`daneg > 0`** (hurts inflation).
   2. **Two-factor magnitude ratio:** (i) **$S_2$ carries `1.8×–3.0×` more $|\Lambda|$-mass than $S_{\mathrm{neg}}$** (at $s_0 = 0.580$, $|\lambda_{0.58}(3)| = 0.045124$ is small while $\lambda_{u_1}(2) = 0.753020$ is large and $S_2$ covers both active and passive coordinates); and (ii) **damping hits $|\xi_j| = 2$ `3.247×` harder than $|\xi_j| = 1$** ($1 - \mathrm{damp}(2) = 0.611260$ vs $1 - \mathrm{damp}(1) = 0.188255$), while `T_right` leaves active $\pm 3$ modes undamped (only damping passive coordinates of `odd`, typically $\approx 49\%$, vs passive $S_2$ modes damped $\approx 80\%$).
   3. **Exact verification (`EMPIRICAL`, re-verified to all digits against `m52b_out.json`):**

| Graph (`s_0=0.58, k=n//2, T_right`) | $E(S_1)\cdot M$ | $E(S_2)\cdot M$ (`S2_a/S2_p/S2_b`) | $E(\mathrm{odd})\cdot M$ | $E(\mathrm{even})\cdot M$ | `dR(S2)/dR(neg)` (`|doth|/daneg`) | `eff_u1(T_all)` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C_7^2` (`M=10, k=1`) | `+0.02546` | `+0.06651` (`0.0285/0.0295/0.0085`) | `-0.02205` | `0.00000` | **`5.42`** (`-2.782e-3 / +5.132e-4`) | `0.5846` |
| `C_7^3` (`M=33, k=1`) | `+0.01831` | `+0.07847` (`0.0113/0.0364/0.0308`) | `-0.02192` | `0.00000` | **`5.15`** (`-1.500e-3 / +2.913e-4`) | `0.7112` |
| `C_7^4` (`M=108, k=2`) | `+0.02001` | `+0.08979` (`0.0226/0.0219/0.0453`) | `-0.04415` | `+0.00009` | **`3.27`** (`-4.885e-4 / +1.496e-4`) | `0.7797` |
| `C_7^5` (`M=367, k=2`) | `+0.00822` | `+0.07956` (`0.0081/0.0218/0.0496`) | `-0.04479` | `+0.00009` | **`2.77`** (`-1.642e-4 / +5.931e-5`) | `0.8645` |

   *(On `C_7^5`, `S2_p + S2_b = +0.07146` is 90% of `S_2`, damped by `80.4%` (`-0.05742`); `odd` is damped by `48.7%` (`+0.02183`), `even` contributes `-1.81e-7` (`0.30%`), giving `1.78 × 1.56 = 2.77`! On `C_7^6, C_7^7`, `m52b` gives `3.05, 3.04`. Note `m52b`'s `dB0` is only $S_1$ — only `7%–14%` of the true positive-eigenvalue damping `dB0 + doth`!)*

### 1.3 **PROVED** — Theorem `T2-2`: Exact `r_1^{\otimes n}` Adversarial Counter-Model, Passive-Shift Monotonicity, and Why Pure Parseval / Hypercontractivity / Entropy Hit a Wall

Define the exact 1D $\vartheta'(C_7)$ dual autocorrelation on $\mathbb{Z}_7$:
$$r_1 := (1, 0, c_2, c_3, c_3, c_2, 0), \qquad c_2 = 0.801937735805, \quad c_3 = 0.356895867892,$$
with $\sum_{x \in \mathbb{Z}_7} r_1(x) = \vartheta_7$ and exact Fourier pmf:
$$q_1(0) = \frac{\vartheta_7}{7} = 0.47395246, \qquad q_1(\pm 1) = q_1(\pm 2) = 0, \qquad q_1(\pm 3) = \frac{u_1}{1 + 2u_1} = 0.26302377.$$
Set $r_{\mathrm{adv}}^{(n)} := r_1^{\otimes n}$ and $q_{\mathrm{adv}}^{(n)} := q_1^{\otimes n}$. Then:

1. **Exact feasibility as a non-binary independent pseudo-code:** $r_{\mathrm{adv}}^{(n)}(0) = 1$, $r_{\mathrm{adv}}^{(n)}(x) = 0$ on $\{-1,0,1\}^n \setminus \{0\}$, $r_{\mathrm{adv}}^{(n)} \ge 0$, $q_{\mathrm{adv}}^{(n)} \ge 0$, $\sum_x r_{\mathrm{adv}}^{(n)}(x) = \vartheta_7^n$ ($\varepsilon_n \equiv 0$), $\mathbb{E}_{q_{\mathrm{adv}}^{(n)}}[\Lambda_{\mathbf{s}}] = 1$ for all $\mathbf{s}$, $q_{\mathrm{adv}}^{(n)}|_{B_0^n \setminus \{0\}} \equiv 0$, and $H_2(q_1) = 1.01335 > \ln(7/\vartheta_7) = 0.74665$.
2. **Exact universal defeat of ALL shifts $T \subseteq \{0, 1\}^n$ and ALL weights $\tau \in \Delta(\{0, 1\}^n)$ at ALL $\mathbf{s} \ge u_1^n$:**
   Using $1 + 2u_1 c_3 = 0$ and $2u_1(1 - c_3) = 1 + 2u_1$, the 1D factor satisfies $\mathbb{E}_{q_1}[\lambda_s(\xi)\omega^{\xi\Delta}] = (s/u_1)^{|\Delta|}$ for $\Delta \in \{-1, 0, +1\}$. Hence:
   $$\mathbb{E}_{\xi \sim q_1^{\otimes n}}\!\bigl[\Lambda_{\mathbf{s}}(\xi)\, d_\tau(\xi)\bigr] = \sum_{t, t' \in \{0,1\}^n} \tau(t)\tau(t') \prod_{j=1}^n \left(\frac{s_j}{u_1}\right)^{|t_j - t_j'|} \;\ge\; 1 \qquad \forall\, \mathbf{s} \ge u_1^n,$$
   with strict inequality `> 1` (`gain < 1`) whenever $\tau$ varies on any coordinate with $s_j > u_1$.
3. **Exact passive-shift monotonicity & active-coordinate penalty (every real $I_n$):**
   For **every** independent set $I_n \subseteq C_7^{\boxtimes n}$, **every** passive shift $T_P \subseteq \{0\}^k \times \{0,1\}^{n-k}$, and **every** $s_0 > u_1$:
   $$\frac{1}{g(I_n, T_P; \gamma_k(s_0))} = \frac{1}{g(I_n, T_P; u_1^n)} + \underbrace{\frac{1}{|I_n||T_P|^2}\sum_{x,y \in I_n}\sum_{t,t' \in T_P}\bigl(s_0^{a_A(x,y)} - u_1^{a_A(x,y)}\bigr) u_1^{a_P(x+t,y+t')}}_{\Delta_{\mathrm{act}}(s_0, k, T_P) \;\ge\; 0},$$
   so $g(I_n, T_P; \gamma_k(s_0)) \le g(I_n, T_P; u_1^n) \le \vartheta_7^n/|I_n| = e^{\varepsilon_n n}$ — **turning on $s_0 > u_1$ strictly weakens `T_right`**!
   And for any single coordinate shift $t = e_j$, since $x + e_j \notin I_n$ implies every nonzero term in $d_{\mathbf{s}}(x + e_j)$ has $|y_j - (x_j + 1)| = 1$:
   $$d_{(s_j, \mathbf{s}')}(x + e_j) = \frac{s_j}{u_1}\, d_{(u_1, \mathbf{s}')}(x + e_j) \qquad \forall x \in I_n.$$
   Thus $I_n + \{0, e_j\}$ beats $I_n$ at $(s_0, u_1^{n-1})$ **iff** $\mathbb{E}_{x \in I_n}[d_{u_1^n}(x + e_j)] < u_1/s_0$ (`0.95682` at $s_0 = 0.580$).
4. **Honest ceiling verdict for Parseval / Bonami–Beckner / Rényi-2 / Bhattacharyya / reverse-hypercontractivity:**
   - **Bonami–Beckner / $T_{u_1}$ hypercontractivity:** For $T_{u_1} := W_{u_1}/(1+2u_1)$ to force $\alpha^{2/p - 1} \ge \vartheta_7/7$ requires $2/p - 1 \le \ln(1+2u_1)/\ln 7 = 0.383701$ ($p \ge 1.4454$), which **fails** already on the 1D adjacent pair $\mathbf{1}_{\{0,1\}}$ ($\langle \mathbf{1}_{\{0,1\}}, T_{u_1}\mathbf{1}_{\{0,1\}}\rangle / (2^{2/p}/7^{2/p-1}) = 3.1099/2.6094 = 1.1918 > 1$, even failing on $C_5$ at $p = 4/3$). Confirms `B09` / `Trap HC-1`.
   - **Rényi-2 / Donoho–Stark uncertainty:** $H_2(p) + H_2(q) \ge n\ln 7$ reduces on binary $p = u_I$ to $q_I(\xi) \le q_I(0) = |I|/7^n$, which $q_1^{\otimes n}$ satisfies with margin `+0.2667 n`.
   - **Reverse hypercontractivity (Mossel–Oleszkiewicz–Sen):** At $s = u_1$, $P_{T_{u_1}}(I, I) = \mu(I)^2 e^{+\varepsilon_n n} \approx \mu(I)^2$ (already exact on $C_5$!), while for $B = I + \{0,1\}^n$ and $W = B^c$:
     $$\frac{P_{T_{u_1}}(I, B)}{\mu(I)\mu(B)} = \frac{\vartheta_7^n}{\Psi(B; u_1^n)} \ge 1, \qquad \frac{P_{T_{u_1}}(I, W)}{\mu(I)\mu(W)} = 1 - \frac{\mu(B)}{1-\mu(B)}\!\left(\frac{\vartheta_7^n}{\Psi(B; u_1^n)} - 1\right) \le 1.$$
     At $s_0 > u_1$, $W_{s_0}$ is **not** PSD ($\lambda_{0.58}(3) = -0.0451 < 0$), so semigroup reverse hypercontractivity cannot run on $W_{s_0}$ without replacing it by a PSD kernel (which reverts to `u_1`).
   - **Random-subset shift averaging:** Including each $t \in \{0,1\}^n$ i.i.d. with probability $p$ yields $\mathbb{E}_T[d_T(\xi)] \approx \frac{1-p}{p 2^n} + d_{\{0,1\}^n}(\xi)$, strictly worse than $T_{\mathrm{all}}$ in expectation; **non-product** tests (`T_even`, `T_odd`, `T_wt1`, `T_diag`, `T_slice(w)`) on $C_7^{2..5}$ (`EMPIRICAL`) **all** track below or match `T_all` at $u_1$ and `T_right` at `0.58^{n//2}` (at `k=n, s_0=0.580` on `C_7^5`: `T_all=0.96438, T_wt1=0.97379, T_slice(2)=0.96702`, vs `r_1^5 wt=2: 0.89823`; note `T_even` boosts $|\xi_j|=3$ via $\sin^2(3\pi/7)=0.9505$ yet only helps even-$r$ / paired-nonzero modes).
   - **EXACT DC-shift law observed empirically (`EMPIRICAL`):** On $C_7^5$ (`I_367`, $\varepsilon_5 = 0.01819$), `T_all` at $\gamma_k(0.580)$ scales as:
     $$k = 0..5:\quad g(T_{\mathrm{all}}) = [1.08127,\, 1.05681,\, 1.03290,\, 1.00955,\, 0.98671,\, 0.96438],$$
     multiplying by $e^{-\beta(0.580)} = e^{-0.023460} = 0.97681$ per active coordinate to within `0.0005` — crossing below `1.0` precisely at $k = \lceil \varepsilon_5 \cdot 5 / \beta(0.580)\rceil = \lceil 3.88\rceil = 4$! Meanwhile `T_right` stays $\ge 1$: `[1.08127, 1.06029, 1.04291, 1.02682, 1.01199, 1.00000]`.
   - **Non-product `T_slice(w)` verified (`EMPIRICAL`, `C_7^4 / C_7^5`):**
     - `C_7^4`: `wt=1` (`|T|=4`): `u1=1.0765, hk58=1.0350, f58=0.9984, f100=0.3161`; `wt=2` (`|T|=6`): `u1=1.0852, hk58=1.0383, f58=0.9961, f100=0.2842`. (`T_even=1.0894@u1, 1.0420@hk58`; `T_diag=1.0585@u1, 1.0385@hk58`.)
     - `C_7^5`: `wt=1` (`|T|=5`): `u1=1.0675, hk58=1.0271, f58=0.9738, f100=0.2351`; `wt=2` (`|T|=10`): `u1=1.0781, hk58=1.0312, f58=0.9670, f100=0.1995`. (`T_even=1.0806@u1, 1.0324@hk58`; `T_diag=1.0440@u1, 1.0200@hk58`.)

   *(Note on `r_1^{\otimes n}`: Even convex shift invasion $u_\eta = (1-\eta)u_I + \eta u_{I}* \tau$ obeys $u_\eta^\top W_{u_1} u_\eta \ge \vartheta_7^{-n}$ unconditionally, and at $\gamma_k(s_0)$ obeys $\mu^\top W_{\gamma_k(s_0)}\mu \ge \mu^\top W_{u_1^n}\mu \ge \vartheta_7^{-n}$. **No** shift-only functional escapes `r_1^{\otimes n}`!)*

### 1.4 **PROVED** — Theorem `T2-3`: Unconditional `Psi(J; s) <= vt_7^n` Ceiling (Fixing `PROOF_NOTE` §3) and Exact Binary KKT at $s_0 > u_1$

1. **Exact logical fix to `PROOF_NOTE_BIN_T41.md` §3:** Because $\mathbf{1}_J \ge 0$ and $A \ge 0$, for **every** nonempty $J \subseteq V^n$ and **every** $\mathbf{s} \ge u_1^n$:
   $$\Psi(J; \mathbf{s}) \le \Psi(J; u_1^n) \le \vartheta_7^n \implies \frac{1}{n}\ln\frac{\Psi(J; \mathbf{s})}{|I_n|} \le \varepsilon_n.$$
   Thus a non-vanishing rate $\frac{1}{n}\ln(\Psi(I_n + T_n; \gamma_k(s_0))/|I_n|) \ge c > 0$ literally contradicts $\varepsilon_n \to 0$. The **non-circular** contradiction form is:
   $$\text{Prove } \exists\, c_0 > 0, C \ge 0:\; \frac{1}{n}\ln\frac{\Psi(J_n; \gamma_k(s_0))}{|I_n|} \ge c_0 - C\,\varepsilon_n \qquad (\text{or } \bar{\mu}_{n,k}^{\mathrm{bin}}(s_0) \ge c_0 - C\,\varepsilon_n)$$
   for every binary independent set sequence $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ (with $c_0 = 0$ on $C_5$). Note: at $s_0 = 0.580$, `PROOF_NOTE` §3's empirical target really lives in the **expanded binary fluid** $J^*$ (`C_7^5 k=4`: $|J^*| = 3{,}770 = 10.3|I_5|, \mu = 0.3530, \Psi = 376.41$; `C_7^6 k=3`: $|J^*| = 29{,}494 = 26.3|I_6|, \mu = 0.3418$ vs `I_6 + T_100111` $|J| = 17{,}920, \mu = 0.3457$ — `1.1%` match!).
2. **Exact Binary First-Order KKT Inequalities** (any $J^* \in \operatorname{Argmin} M_n^{\mathrm{bin}}(\gamma_k(s_0))$, writing $d(v) := (W_{\gamma_k(s_0)}\mathbf{1}_{J^*})(v)$ and $\Psi := \Psi(J^*; \gamma_k(s_0))$):
   - **Inside ($x \in J^*$):** $d(x) \le \frac{|J^*|}{\Psi} + \frac{1}{2} - \frac{1}{2\Psi}$.
   - **Outside ($v \notin J^*$):** $d(v) \ge \frac{|J^*|}{\Psi} - \frac{1}{2} + \frac{1}{2\Psi}$.
   - **Exact active-edge size & passive comparison:** With $e_{r_A, r_P}(J^*)$ the average degree at active/passive Hamming distance $(r_A, r_P)$ ($e_{0,0} = 1$):
     $$|J^*| = \Psi\Bigl(1 + \sum_{(r_A, r_P)\neq(0,0)} s_0^{r_A} u_1^{r_P} e_{r_A, r_P}(J^*)\Bigr) \ge \vartheta_7^n e^{-\varepsilon_n n},$$
     and $k\,\bar{\mu}_k(\gamma_k(s_0); u_{J^*}) = \mathbb{E}_{\mathrm{edge}}[r_A]$. Under $\varepsilon_n \to 0$, $M_n^{\mathrm{bin}}(\gamma_k(s_0)) \le \vartheta_7^{-n} e^{\varepsilon_n n}$ and $M_n^{\mathrm{bin}}(u_1^n) \ge \vartheta_7^{-n}$ squeeze:
     $$1 + \sum s_0^{r_A} u_1^{r_P} e_{r_A, r_P}(J^*) \le e^{\varepsilon_n n}\Bigl(1 + \sum u_1^{r_A + r_P} e_{r_A, r_P}(J^*)\Bigr).$$
   - **Why single-flip KKT misses `I_n + T`:** At $I_n$ and $k = 0$, $d_{u_1}(x + e_j) \ge u_1 = 0.554958 > 0.5 = 1 - \frac{1}{2}$, so adding a *single* vertex $x + e_j$ fails even though adding the *batch* $I_n + \{0, e_j\}$ succeeds iff $\mathbb{E}_{x\in I_n}[d_{u_1}(x+e_j)] < 1$.
3. **Critical Regime-2 Warning ($\varepsilon_n = n^{-1/2}$):** Here $1 - |I_n|/\vartheta_7^n = 1 - e^{-\sqrt{n}} \to \mathbf{1}$ (NOT $0$!), so even an ideal filter $d_T = \mathbf{1}_{\xi=0}$ at $s = u_1$ only achieves $\frac{1}{n}\ln g = n^{-1/2} \to 0$, and $q_I(B_0^n \setminus \{0\}) \to 0$ is NOT implied.

### 1.5 **PROVED** — Theorem `T2-4` & `T2-SLICE-m`: Exact Binary-Integrality Slice Spectral Floors (What Kills `q_1^{\otimes n}` — and Its Honest Gap!)

Using binary integrality $\mathbf{1}_I \in \{0, 1\}^{7^n}$ and slicing along any subset $A \subset [n]$ of size $m$ ($h_{x_{-A}}(x_A) := \mathbf{1}_I(x_A, x_{-A})$ is an independent set of $C_7^{\boxtimes m}$, so $|S_{x_{-A}}| \le \alpha(C_7^{\boxtimes m})$):

1. **Theorem `T2-4` (Unconditional 1D `S_1 \cup S_2` Slice Floor — PROVED, zero $\varepsilon_n$ assumption!):**
   On $C_7$, every nonempty independent set $S$ is translation/reflection-equivalent to $\{0\}$, $\{0,2\}$, $\{0,3\}$, or $\{0,2,4\}$, with exact $q_S(\{\pm 1, \pm 2\}) = \{0.57143, 0.25043, 0.49215, 0.09058\}$. By Parseval on $\mathbb{Z}_7^{n-1}$, for **every** independent set $I \subseteq C_7^{\boxtimes n}$ and **every** $j \in [n]$:
   $$\mathbb{P}_{\xi \sim q_I}\!\bigl(|\xi_j| \in \{1, 2\}\bigr) \ge \gamma_{\min}(C_7) = 0.09058, \qquad \mathbb{E}_{\xi \sim q_I}\!\bigl[w_1(\xi) + w_2(\xi)\bigr] \ge 0.09058\, n.$$
   *(Exact on $C_7^1$ `{0,2,4}`! **Kills `q_1^{\otimes n}` unconditionally**, which has $w_1 + w_2 \equiv 0$! Note: also true on $C_5$ with $\gamma_{\min}(C_5) = q_{\{0,2\}}(\{\pm 1\}) = 0.07639$; observed `0.4000` on `I_5, KF_chiral, I_3^{ch}(f)`.)*
2. **Theorem `T2-SLICE-m` (Unconditional $m$-Coordinate Marginal $B_0^m$-Energy Floor — PROVED):**
   With $q_I^{(A)}(\xi_A) := \sum_{\xi_{-A}} q_I(\xi_A, \xi_{-A})$:
   $$\sum_{\xi_A \in B_0^m \setminus \{0\}} \Lambda_{u_1^m}(\xi_A)\, q_I^{(A)}(\xi_A) \ge 1 - \frac{\alpha(C_7^{\boxtimes m})}{\vartheta_7^m} \qquad (\ge 0.09575\text{ at }m=1,\; 0.09148\text{ at }m=2,\; 0.09632\text{ at }m=3).$$
   *(Also note exact 1-coord fiber identity: $\sum_{\xi_{-j}} q_I(0, \xi_{-j}) = \frac{1}{7}\mathbb{E}_{x \in I}[k(x_{-j})]$. Empirically `avg_slice_k` drops `1.6000 → 1.2424 → 1.1250 → 1.0229` on `C_7^{2..5}`, forcing $(E[w_0, w_1, w_2, w_3]/n) \to (1/7, 2/7, 2/7, 2/7) = (0.1429, 0.2857, 0.2857, 0.2857)$ — observed `(0.1461, 0.2843, 0.2798, 0.2898)` at `C_7^5`! On `C_5`: `I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)` ALL have exact `avg_slice_k = 1.0000` and exact `(E[w_0, w_1, w_2]/n) = (0.2000, 0.4000, 0.4000)` even as $H_2(q_I)/n$ jumps `0.8047 → 1.0834 → 1.1971`!)*
3. **Exact binary idempotence corollary:** No binary $I \neq \emptyset, V^n$ can have $\mathrm{supp}(\widehat{\mathbf{1}_I}) \subseteq \{0, \pm 3\}^n$ (every 1D slice would be a binary cosine on $\mathbb{Z}_7$ supported on $\{0,\pm 3\}$, hence constant).
4. **Honest open gap (`OPEN SUB-LEMMA T2-OPEN-1`):** `T2-4` and `T2-SLICE-m` **cannot** alone close `Open Lemma T4-1-BIN`, because marginal mass on $\xi_A \in B_0^m \setminus \{0\}$ can be paired with $\xi_{-A} \notin B_0^{n-m}$ (exactly what happens on `C_5^4 KF_chiral` and `C_5^6 I_3^{ch}(f)`!). Closing `T4-1-BIN` requires proving a **$C_7$-specific joint coupling** ruling out $\sum_{\xi \in B_0^n \setminus \{0\}} \Lambda_{u_1^n}(\xi) q_{I_n}(\xi) \approx 0$ (or equivalently proving that every binary $I_n$ of size $\vartheta_7^n e^{-\varepsilon_n n}$ forces a macroscopic expanded binary fluid $J^*$ with $\bar\mu_{n,k}^{\mathrm{bin}}(s_0) \ge c_0 - C\varepsilon_n$ on a linear fraction of $k$ at $s_0 \in (u_1, 0.58]$ — exploiting the arithmetic fact that $\lambda_{u_1}(\xi_j) = 0 \iff |\xi_j| = 3$, whereas $1 + 2u_1^{(5)} c_1 + \dots$ permits $p=1$ nonlinear codes on $C_5$!).
   - **Honest verdict on `I + T`:** Standalone `I + T` (product or non-product, at $s = u_1$ or $s_0 > u_1$) does **not** prove `Open Lemma T4-1-BIN` without this binary-integrality coupling lemma; however, `I + T` explains Move 52-A's `k = n-2` fluid collapse quantitatively (`C_7^6` `0.58^3` `mu = 0.3457` vs `0.3418`!).

---

## 2. Q2 — Adversarial Counter-Models & Full 7-Target Calibration Table

**Answer to Q2:** **Yes (non-binary) & yes (with defect on $C_5$):**
- **Non-binary adversarial counter-model:** $r_1^{\otimes n}$ (`T2-2`) achieves $\varepsilon_n \equiv 0$, defeats **every** $T \subseteq \{0,1\}^n$ and $\tau \in \Delta(\{0,1\}^n)$ at **every** $\mathbf{s} \ge u_1^n$ (`gain <= 1`), satisfies $H_2(q_1) = 1.013 > 0.747$, and drives continuous $\bar\mu \equiv 0$.
- **Real binary adversarial counter-model on $C_5$:** `C_5^{2k} × {0, 2}^{m_n}` with $m_n = \lfloor\sqrt{n}\rfloor$ gives $\varepsilon_n = 0.111572\,m_n/n \to 0$, `gain(I_n, T_def; u_1) = 1.037855^{m_n}` (exact `33.3%` recovery of $\varepsilon_n$, yet $\frac{1}{n}\ln g \to 0$!), and $\bar\mu_{n,r}^{\mathrm{bin}}(s_0) = O(m_n/n) \to 0$ for **all** $r \in \{1,\dots,n\}$.
- **Whether a non-periodic binary family on $C_7$ with $|I_n| = \vartheta_7^n e^{-o(n)}$ exists remains OPEN** (that is literally $\Theta(C_7) = \vartheta(C_7)$!). Any proof on $C_7$ must explicitly break both `r_1^{\otimes n}` AND `C_5^{2k}×{0,2}^{m_n}` AND `p=1 KF_chiral / I_3^{ch}(f)`.

| Calibration Target | `T2-1` (`I + T`, all $T$ & `doth` split) | `T2-2` (`r_1^{\otimes n}` / `T_right` mono.) | `T2-3` (`M_n^{bin}` KKT & ceiling) | `T2-4` / `T2-SLICE-m` (binary slice floor) |
| :--- | :--- | :--- | :--- | :--- |
| **1. `C_5^2 I_5`** (`p=5, M=5, vt^2=5`) | `gain == 1.000000` for all $T, \mathbf{s}$; $E_{u_1,\mathrm{nonDC}} = -1.2\times 10^{-16}$, `q(B_0\0) = 0`. | Exact `(s/u_1)^{|t-t'|}` match; `avg_slice_k = 1.0`, `E[w]=(0.2,0.4,0.4)`. | `J* = I_5`, `bar_mu = 0`, `d_{u_1}(v)=u_1+u_1^2=1`, `d_{0.7}(v)=1.19`. | `w_1 = 0.400 >= 0.0764`; `m=2` `B_0^2` RHS `= 0` (exact). |
| **2. `p=1 KF_chiral`** (`C_5^4, M=25`) | `gain == 1.000000` for all $T, \mathbf{s}$; $E_{u_1,\mathrm{nonDC}} = -2.5\times 10^{-16}$, `q(B_0\0) = 0`. | `avg_slice_k = 1.0`, `E[w]=(0.2,0.4,0.4)` invariant; $H_2(q)/n = 1.0834$ (kills $E_+$-only bounds!). | `J* = KF_ch`, `bar_mu = 0`, `Psi = 25.0`. | `w_1 = 0.400 >= 0.0764`; marginal `B_0^2` nonzero, joint `B_0^4\0 = 0`. |
| **3. `p=1 I_3^{ch}(f)`** (`C_5^6, M=125`) | `gain == 1.000000` for all $T, \mathbf{s}$; $E_{u_1,\mathrm{nonDC}} = -3.7\times 10^{-16}$, `q(B_0\0) = 0`. | `avg_slice_k = 1.0`, `E[w]=(0.2,0.4,0.4)` invariant; $H_2(q)/n = 1.1971$ (monotone growth!). | `J* = I_3^{ch}`, `bar_mu = 0`, `Psi = 125.0`. | `w_1 = 0.400 >= 0.0764`; joint `B_0^6\0 = 0` (flags `T2-SLICE-m` gap!). |
| **4. `C_5^{2k}×{0,2}^{m_n}` defect** | Exact `psi({0,1,2,3}; u_1) = 16/(4+6u_1) = 2.07571`, `gain = 1.037855^{m_n}` (`33.30%` of $\varepsilon_n$; `ln g/n -> 0` for $m_n = o(n)$!). | Product factors cleanly: $C_5^{2k}$ locked at `1.0`; defect block carries entire gain. | `bar_mu = O(m_n/n) -> 0` if $m_n = o(n)$ (and $\Theta(1)$ if $m_n = \delta n$). | `C_5^3` def: `w_1=0.292, w_2=0.441`, `q(B_0\0)=0.0153`, `E_{u_1,nonDC}=0.1056`. |
| **5. Anisotropic `Cbar_7`** (`c_2=0.801938, c_3=0.356896`) | Valid shift set is $T \subseteq \{0,2\}^n$ (NOT $\{0,1\}^n$! Since $0\sim 2$ in $\overline{C_7}$); optimal $W = I + c_2 A_2 + c_3 A_3$ gives eigs `[3.3177, 0, 0, 1.8412]`, `vt = 2.109916`; `{0,1}+{0,2}` gives `gain = 1.00990`, `damp_{0,2}(1)=0.3887, (2)=0.0495, (3)=0.8117` (inverted vs $C_7$!). | Dual is $C_7$'s $W_{u_1}$ (`r_1 = (1, u_1, 0, 0, 0, 0, u_1)`). | Valid binary staircase (`m52a`: `4.4517 -> 4.0000` on $\overline{C_7}^2$); `u_1`-ceiling holds with `vt = 2.109916`. | `T2-4` holds for $S \in \{\{0\}, \{0,1\}\}$ on $\overline{C_7}$ with inverted spectrum (`±1, ±2` vs `±3`). |
| **6. Haemers `G_27`** (`vt=9, alpha=6`) | Non-circulant (cyclic radix-7 DFT N/A); translation shifts N/A without abelian group structure. | PSD Lovász dual exists with `vt = 9 > 7 >= Theta(G_27)` — confirms pure 2-point PSD/Parseval fails `G_27`. | Valid binary staircase (`m52a`: `9.0 -> 7.4074 (|J|=10) -> 6.0`); KKT holds verbatim. | Slice version requires product graph factors (applies on $G_{27}^{\boxtimes n}$ with $1 - 6/9 = 1/3$ at $m=1$!). |
| **7. `CYCLE17 17-B3` `S_x^{(2m)}`** | Not a global code (`|S_x| = m+1`); $P_x(u_1) \uparrow 1$ (`1 - 0.44504·0.55496^{2m}`). | **At $s_0 = 0.580$:** $P_x(0.58) \to 1.08693$, $\mathbb{E}_{\mathrm{wt}}[R] \to 2.1078$ (`1.8412` at $u_1$) — vs global code $\mathbb{E}_{x\notin I}[d_{0.58}] \approx 1.02374^n$, $\mathbb{E}[R] = 0.52605 n$. *(Note: a different wt-$n$ packing $|S_x|=\lfloor u_1^{-n}\rfloor$ matches both, so 1-pt `P_x` stays dead!)* | Fails global KKT (no global support $I$ with all $x \notin I$ having $S_x^{(2m)}$). | `T2-4` & `T2-SLICE-m` do not apply to single-observer $S_x^{(2m)}$ (confirms multi-vertex requirement; zero Galois resurrection!). |

---

## 3. Q3 — Strictly Zero-Matmul Move 53 Analytic Falsifiers (`wick` 32c CPU)

**`S4` Equality Direction Check:** After Move 51-A/B killed both `S4-PIVOT-1` (`Q_26` rotating lines) and `S4-PIVOT-2` (`p=1` nonlinear chiral `S_add` foliations), **NO genuinely non-retired `S4` equality direction remains** (note `Q_H` is one-way and `H_9^4 / H_12^3` polish is halted). Therefore **100% of Move 53 should target closing the $\Theta(C_7) < \vartheta(C_7)$ contradiction proof** (`Open Lemma T4-1-BIN`).

All probes below use **strictly zero-matmul** C99/OpenMP (`AST = 0` — zero banned ops/tokens), `CUDA_VISIBLE_DEVICES=""`, `uint64` bitsets/popcount, `uint8 Z/256Z`, 1D cyclic stencils, and radix-7 DFT (memory note: on `C_7^8`, `N = 5{,}764{,}801`, radix-7 DFT in `float64` `re/im` is `2 × 46 MB = 92 MB`, trivial on `wick`!).

### `M53-T2-A` — Exact Binary/Weighted Shift-Kernel Optimizer on `C_7^{3..8}` at $s_0 = 0.580$ (Testing Whether ANY Non-Product $T \subseteq \{0,1\}^n$ Breaks `T_right` / `T_all` Scaling!)
- **Method:** Compute $C_{I,\mathbf{s}}(t, t') = \mathbb{E}_{x\in I}[d_{\mathbf{s}}(x + t - t')]$ directly via 1D stencil evaluation of $W_{\mathbf{s}}\mathbf{1}_I$ once (cost $O(n \cdot 7^n)$!), then evaluate $C_{I,\mathbf{s}}$ over all $\Delta \in \{-1, 0, +1\}^n$ (`3^n = 6{,}561` at $n = 8$!) using `uint64` index lookup. Optimize both **binary** $T \subseteq \{0,1\}^n$ (zero-matmul bit-flip ILS in `uint64`!) and **continuous** $\tau \in \Delta(\{0,1\}^n)$ (projected scalar exponentiated-gradient using 1D convolution/sums, zero matmul!) at `s_0 = u_1, 0.580, 0.600` across $k \in \{0, \lfloor n/2\rfloor, n-2, n-1, n\}$. Also run all 3 exact `C_5` controls (`I_5`, `KF_chiral`, `I_3^{ch}(f)`) and `C_5^5` defect.
- **Binary `PASS` / `KILL` thresholds:**
  - `PASS` (new non-product shift mechanism found): `max_T gain(I_n, T; gamma_k(0.58))` strictly beats `max(T_all, T_right)` by `>= +0.02` at `k = n - 2` or `k = n - 1` on `C_7^{6,7,8}` **AND** keeps `ln(g_best)/n` **non-decreasing** (within `-0.001`) from `n = 6 -> 7 -> 8` **AND** gives `max_gain <= 1.0 + 1e-11` on all 3 exact `C_5` controls.
  - `KILL` (retire standalone `I + T` shift search; move fully to `J*` fluid proof): `best non-product T` fails to beat `max(T_all, T_right)` by `>= +0.005` on `C_7^{7,8}` at `k >= n/2` (confirming `T_right` + `T2-2` monotonicity is asymptotically optimal over `{0, 1}^n`).

### `M53-T2-B` — Exact Radix-7 DFT & True 6-Class Decomposition of `M-T4-1-BIN` Global Minimizers $J^*$ on `C_7^{5..7}` (`k = n-3..n`, $s_0 = 0.580$) + `C_7^8` `I_12143`
- **Method:** Fix `m52b`'s `B0` label by outputting all 6 exact classes ($S_{\mathrm{dc}}, S_1, S_2, S_{\mathrm{neg,odd}}, S_{\mathrm{neg,even}}, S_{\mathrm{null}}$), exact `H_2(q)`, exact marginal weights `E[w_0..w_3]/n`, exact `T2-SLICE-m` ($m = 1, 2, 3$), exact single-flip KKT slack histograms inside/outside $J^*$ (`d(x) - |J^*|/\Psi`), and exact radix-7 DFT of **Move 52-A's binary fluid minimizers `J*`** (not just `I_n`!) at $s_0 = 0.580, k \in \{n-2, n-1, n\}$ on `C_7^{5..7}`. Check `I_12143` (`C_7^8`) DFT + `k = 6, 7` `I_8 + T` fluid jump + batch-invasion `I_n + {0, e_j}` test (`E[d_{u_1}(x+e_j)] < u_1/0.580 = 0.95682`).
- **Binary `PASS` / `KILL` thresholds:**
  - `PASS` (sharp structural signature for the open contradiction lemma):
    1. All 3 exact `C_5` controls satisfy `E_{u_1}(S_1 + S_2) <= 1e-12` and `E[w] == (0.2, 0.4, 0.4) ± 1e-12`;
    2. On `C_7^{5..7}`, `J*` at `k = n - 2` retains `bar_mu >= 0.30` AND `E_{u_1}(S_2) / E_{u_1}(S_1 + S_2) >= 0.70` AND `min_{v notin J*} d(v)` approaches `|J*|/Psi - 0.5` (tight outside KKT);
    3. On `C_7^{5..8}` `I_n`, `E[d_{u_1}(x + e_j)] < 0.95682` for at least one axis `j` **AND** `E[w_1 + w_2]/n` trends `>= 0.50` while `q_I(B_0^n \ {0})` (unweighted!) vs `E_{u_1}(S_1 + S_2)` separates `C_7` cleanly from `C_5^5` defect.
  - `KILL` (refutes `S_2`-driven fluid hypothesis): `C_7^7` or `C_7^8` `I_n` drops `E_{u_1}(S_2) / E_{u_1}(S_1 + S_2) < 0.50`, OR `J*` at `k = n - 2` collapses to `bar_mu < 0.10` (low-activity halo instead of bulk fluid).

### `M53-T2-C` — Joint-vs-Marginal `B_0` Leakage & Binary-Idempotence Defect Test ($\widehat{\mathbf{1}_I} * \widehat{\mathbf{1}_I} - \widehat{\mathbf{1}_I}$)
- **Method:** On `C_7^{2..7}` `I_n` (and `C_7^{5..7}` `J*`), compare the exact **joint** `u_1`-energy $E_{u_1}^{\mathrm{joint}} = 1 - |I|/\vartheta_7^n$ against `T2-SLICE-m`'s marginal $E_{u_1}^{(A)}$ ($m = 1, 2, 3$), AND measure the **exact** Fourier-space mass of $\mathbf{1}_I$ shifted from $B_0^c \times B_0^c$ into $B_0^n \setminus \{0\}$ by binary squaring $\mathbf{1}_I^2 = \mathbf{1}_I$ (computed in physical space as `f_B0 = IFFT(1_{B_0} * FFT(1_I))`, then measuring `sum_{x} (f_Q(x) - round(f_Q(x)))^2` for $Q = \mathbb{Z}_7^n \setminus (B_0^n \setminus \{0\})$ — i.e., **the exact $L^2$ distance from $\mathbf{1}_I$ to the linear subspace $V_Q$ of `B_0`-free functions!**).
  - *Exact mathematical note:* `dist_{L^2}(1_I, {0,1} cap V_Q)^2` is bounded below by `dist_{L^2}(1_I, V_Q)^2 = rho * sum_{xi in B_0^n \ {0}} q_I(xi)`, which is **0 identically** on `C_5^2 I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)` (and on non-binary `r_1^{\otimes n}`!), and **strictly positive** whenever `1_I` is binary and fails $B_0$-freeness. Measure its **normalized scaling** $\mathrm{dist}_{L^2}(\mathbf{1}_I, V_Q)^2 / \rho$ and $\mathrm{dist}_{L^2}(\mathbf{1}_I, V_Q \cap \{0,1\}^N)^2 / \rho$ (via exact nearest-binary rounding of `P_Q(1_I)` and `P_Q`-projection error **weighted by** $\Lambda_{u_1}$ vs unweighted!) on `C_7^{2..8}` vs `C_5` controls and `C_5^{3,5}` defects.
- **Binary `PASS` / `KILL` thresholds:**
  - `PASS` (empirically supports a quantitative `B_0`-idempotence theorem in Regime 2): `E_{u_1}(B_0^n \ {0})` normalized by `q_I(B_0^n \ {0})` **AND** the nearest-binary violation of `P_Q(1_I)` stay bounded away from `0` with **flat or increasing** per-coordinate rate as $n: 4 \to 5 \to 6 \to 7 \to 8$ (while `== 0.0` on all 3 exact `C_5` controls and dropping strictly as `m_n / n` on `C_5` defects!).
  - `KILL` (rules out `L^2`-distance-to-$V_Q$ as a Regime-2 lever): `dist_{L^2}(1_I, V_Q)^2 / |I|` decays exponentially toward `0` faster than `0.85^n` on `C_7^{4..8}` (showing `1_I` can sit exponentially close in unweighted $L^2$ to the linear subspace $V_Q$ despite `1 - |I|/vt_7^n` staying $\Theta(1)$!).

---

## 4. Explicit Weak Points for Chair `A1` to Attack

1. **`T2-2` (`r_1^{\otimes n}`) is non-binary:** `A1` should check whether a *binary-approximable* rounding of $r_1^{\otimes n}$ (or a small perturbation of $I_n$ on `C_7^7` / `C_7^8`) actually approaches `gain -> 1.0` at $k = n/2$ — note `C_7^5` `I_367` already gave `gain(T_all) = 1.081 (n=5)` vs `1.092 (n=4)` and `1.063 (n=8, T_right@0.58^4)` (`ln/n = 0.0076` vs `eps_8 = 0.0237`), so test whether `ln(g)/n` at `s_0 = 0.580` decays as $1/n$ or stabilizes $> 0$!
2. **`T2-4` & `T2-SLICE-m` do NOT block `C_5`:** `A1` should verify explicitly that no step leaks from *marginal* $B_0^m$-mass ($\xi_A \in B_0^m \setminus \{0\}$) to *joint* $B_0^n$-mass ($\xi \in B_0^n \setminus \{0\}$) — that coupling is the exact missing lemma `T2-OPEN-1`.
3. **Check `M53-T2-B`'s `C_7^6` vs `C_7^5` comparison:** `I_6 = 1,120` is looser ($\varepsilon_6 = 0.0291$) than `I_5 = 367` ($\varepsilon_5 = 0.0182$) and `I_8 = 12,143` ($\varepsilon_8 = 0.0237$). `A1` should avoid being fooled by `I_6`'s extra slack (`eps_6 - eps_5 = 0.011`) when judging `k = n - 2` transitions; compare `I_5` (`367`), `I_7` (`3,686`, $\varepsilon_7 = 0.0226$), and `I_8` (`12,143`, $\varepsilon_8 = 0.0237$) side by side!
4. **Check `M53-T2-C` rounding trap:** `P_Q(1_I)` being close to `{0, 1}^N` in *normalized* $L^2 / |I|$ does NOT imply a valid *independent set* near $P_Q(1_I)$ (it could introduce edges!). Conversely, `P_Q(1_I)` can be far from $\{0, 1\}^N$ simply because `1 - |I|/vt_7^n` is nonzero in `Lambda_{u_1}` norm — test whether `dist^2 / |I|` stays flat or decays as $n$ increases!
5. **Verify `T2-1` exact arithmetic on `C_7^6, C_7^7`:** Our local Python re-verification ran `C_7^{2..5}` directly (`m52b` match to every printed digit!) and cross-checked `C_7^{6,7}` via `m52b_out.json`. `A1` should independently verify the 6-class split on `C_7^{6,7,8}` on `wick` (especially `S_2` vs `S_1` and `even` vs `odd`!).
6. **Check `C_7^5` `T_even` bug-free value:** During drafting, an initial typo (`m_i = 1.0`) was caught and fixed (`m_i = 0.0`), giving `T_even = 1.08058 @ u1` and `1.03235 @ hk58` on `C_7^5`; `f58` for `T_even` was not re-printed separately in that run (`T_all = 0.96438`, `T_wt1 = 0.97379`, `T_slice(2) = 0.96702`), so `M53-T2-A` should confirm `T_even@f58` directly without relying on an estimate.
