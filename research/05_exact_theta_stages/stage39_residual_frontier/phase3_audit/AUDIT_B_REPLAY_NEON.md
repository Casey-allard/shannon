# Stage 39 Phase 3 — Audit B: Independent Zero-Shared-Code Numerical Replay, Adversarial Falsification, Cross-Field Synthesis & Hygiene Audit

**Auditor:** `cross-field-synth` (Chair 6, Gemini 4 Neon XHigh)  
**Companion Audit:** Audit A ([AUDIT_A_PROOFS_OPUS55.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md), `@adversarial-repair`, Claude Opus 5.5 High, `#762`)  
**Dossiers Audited:**
- Target 1: [T1_LAS2_G27_AND_OMEGA_LOW.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T1_LAS2_G27_AND_OMEGA_LOW.md)
- Target 2: [T2_SUPERMODULAR_NONPSD_SPECTRUM.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T2_SUPERMODULAR_NONPSD_SPECTRUM.md)
- Target 3: [T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T3_ANALYTIC_RATE_PRIMAL_AND_CEILINGS.md)
- Target 4: [T4_THETA_LIN_RANK_STABILITY_AND_OMEGA.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T4_THETA_LIN_RANK_STABILITY_AND_OMEGA.md)

**Zero-Shared-Code Protocol:** Every numerical certificate, SDP, Wedderburn block-diagonalization, MILP/CP-SAT solve, Fourier dual, and counterexample search in Audit B was written 100% from scratch inside `phase3_audit/` (`audit_b_t1.py`–`audit_b_t4.py`, `audit_b_hygiene_links.py`), importing zero code from `phase1_targets/` or `research/stage1..38/`. All runs executed CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`) under `python -B -W error` with zero warnings and exit code 0.

---

## 0. Executive Verdict & Honest Corridor

**Certified Asymptotic Corridor for $\Theta(C_7)$ — UNMOVED:**
$$3.258840066218353\;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

**Bottom Line:** Stage 39's four core structural theorems survive 100% zero-shared-code replay and adversarial falsification:
1. **`T1-6` (`T1-OR-SEAL`) & `T1-2` ($G_{27}$ Krein / $V_{20}$ localization):** Completely verified; all-`n` disjunctive-product `Las_2` collapses to $\vartheta(K_1 \sqcup \overline{N}(0))^n$, and $G_{27}^{\boxtimes 2}$ `Las_2` drops from $81$ to $42.621133$ (`96.3%` from `20`-dim blocks alone).
2. **`T2-1`, `T2-6`, `T2-7`:** Orthogonal $k$-tensor collapse, Moreau obtuse-cone collapse to $\vartheta$, and all-order subrank $\Delta_s(\alpha+1) \le T_G^{(s)}$ (exact integer verification + exhaustive $\mathbb{F}_2$ check over all `1,080` spanning configs) are rock-solid.
3. **`T3-1`, `T3-4`, `T3-7`:** Discrete 1D-kernel Bohr reduction, `B_5` nonlinear quantization phase transition, and the refutation of `CORE_5D_MAX_THETA.json`'s invalid proxy `396.1786` are verified — with Audit B certifying an even sharper dense `eigvalsh` bound of **`388.105195`** (`rate <= 3.294503`, beating `T3`'s `393.7009` by `-5.596`).
4. **`T4-2`, `T4-3`, `T4-4` (`Thm T4-BUT`), `T4-6`, `T4-7`:** Complete `GL_2(F_7)` 1D-projection dichotomy (`448/448` hole-bearing matrices), `LP_tile` collapse, exact block-upper-triangular Lovász convolution (`r=6` 6D FFT certified to `1.42e-14`), $W_0$ Lovász product falsification, and exhaustive 4D cyclic torus census (`M=105` exists; `M=106..110` have **zero** cyclic lattices across all tuples) all verify cleanly.

**Audit B Caught 4 Independent Defects (`B39-1`–`B39-4`) and Numerically Confirmed All 4 of Audit A's Substantive Proof Catches:**
- **`B39-1` (`T1-3` & `T1-7` — Two False Cyclotomic Identities, Zero-Mode Collapse of Coupled $Y_{n,2}$ Scaling, & Attribution Error):**
  - `T1` L101 wrote $\det(A_4) = -(3 + 2\cos(2\pi/7)) = -3.80193774$, which is **false** (`-(3+2\cos(2\pi/7)) = -4.24697960`, error `0.44504`); the true exact identity is **`-(2 + 2\cos(\pi/7)) = -3.8019377358`**.
  - `T1` L32 & L193 wrote $2.80193774 = 2 + 2\cos(2\pi/7)$, which is **false** (`2+2\cos(2\pi/7) = 3.24697960`, error `0.44504`); the true exact identity is **`1 + 2\cos(\pi/7) = 2.8019377358`**.
  - Coupled scaling $(y_1, y_2) = a \cdot (\operatorname{diag}(Y_{n,2}), Y_{n,2})$ collapses identically to **`0.000000`** ($a \equiv 0$) on both $G_{2,2}(C_7)$ and $G_{3,2}(C_5)$ by a 2-line zero-mode identity; `T1`'s reported `2.801938` and `3.358570` are achieved **only** by leaving $y_1$ free and scaling off-diagonal $y_2 = a \cdot Y_{n,2}$.
  - `T1` L153 misattributes `#751`'s $Y_{n,2}$ to `@exact-value-theorist`; the actual author was **`@infdim-geometer`**.
- **`B39-2` (`T2-5(a)` — Independent Cross-Family Convergence with Audit A §2.4):**
  - Independently coded before reading Audit A (`#762`), Audit B's `audit_b_t2.py` produced the **exact same 2×2 counterexample** $P_1 = \frac{1}{2}\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}$, $P_2 = \frac{1}{2}\begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}$ satisfying $P_i^2 = P_i$, $P_1 P_2 = P_2 P_1 = 0$, $\|P_1\|_{p \to p} = \|P_2\|_{p \to p} = 1$ for all $p \in \{1, 1.5, 3, 5, \infty\}$, yet identical overlapping support `{0, 1}`. `Thm CS39-T2-5(a)` requires an explicit positivity hypothesis $P_v \ge 0$ (entrywise nonnegativity) for Ando's theorem to force disjoint supports.
- **`B39-3` (`T1-4` & `T1-5` — Dual-Certified Wedderburn Corrections to Unreduced CLARABEL Stalls):**
  - Our exact $H_\chi \le B_n$ Wedderburn Fourier SDP (checked to `3.98e-13` against all `1,030` literal eigenvalues of vertex-indexed $M_2(y)$ on $C_7^{\boxtimes 2}$, with strictly PSD dual certificates `min_Z_eig > +1.6e-10` and `primal == dual` to `< 1.2e-7`) corrects four slight premature-stall figures in `T1`:
    - `Las_2^+(C_5^3)`: **`10.432770`** (vs `T1` L123 `10.43689`, `-0.00412`).
    - `Las_2^signed(C_5^3)`: **`10.534116`** (vs `T1` L123 `10.53754`, `-0.00342`).
    - `ONLY Z_3^+(C_5^3)`: **`10.599486`** (vs `T1` L123 `10.63156`, **`-0.03207`**, strengthening $\mathcal{Z}_3$ gap capture from `73.8%` to **`77.7%`**!).
    - `Las_2^+(C_7^2)`: **`10.008554`** (`tol=1e-6`) / **`10.008573`** (`tol=1e-8`, matching Stage 38 Audit B `10.008575`, correcting `T1` L127 `10.008655` and L138 `10.008644` by `-7e-5` to `-8e-5`).
- **`B39-4` (`T3-7` — Sharper Exact Dense `eigvalsh` Dual on `CORE_5D_MAX_THETA`):**
  - Independent Lanczos-Adam optimization over edge-supported dual matrices $B^*$ on `CORE_5D_MAX_THETA.json` (`2,526` vertices, `43,157` edges) certified via exact dense `np.linalg.eigvalsh(J + B*)` gives **`388.105195`** (`rate <= 3.294503`), improving `T3`'s `393.700931` by **`-5.5957`** and refuting the invalid proxy `396.178568` by **`-8.0734`**.
- **Audit A Cross-Checks Independently Verified Numerically:**
  - Confirmed `T4-1(2)` rank-1 counterexample $M = \begin{pmatrix} 0 & 2 \\ 2 & 2 \end{pmatrix}$ (`rk(M - diag(1,-1)) = 1 < 2`, refuting `ceil(r log_7 3)`).
  - Confirmed `Cor T4-SparseCol` $\delta = 1/2$ rate = **`3.266548`** (`B = 1.511298`), correcting `T4` L148's `3.26835` (`-0.00180`).
  - Confirmed `T3-5`/`T3-6` valid asymptotic ceiling is $\vartheta_w^{1/d_0}$ (`H_19 = 3.25984402`, `zsym2 = 3.26001550`), since Sason (2024–25) refutes $\boxtimes$-submultiplicativity of $\vartheta'_w$.
  - Endorse Audit A's conceptual refutations of `T3-2`'s unproved density-to-$\Theta$ link (`§3.1`) and `T2-2`'s two overreaches on Kempf–Ness / non-product oblique representations (`§2.2`).

---

## 1. Master Audit Verdict Table (All Stage 39 Theorems, `T1`–`T4`)

| Item | Claim Summary | Audit B Verdict | Audit A Verdict (`#762`) | Audit B Key Verification Receipt / Catch |
|---|---|---|---|---|
| **`T1-1`** | Exact spectral failure of `gen20` ($r_1\widehat{a_G}(\xi) = 1 - \lambda_\xi(X_G)$) | `[VERIFIED]` | `[VERIFIED]` | Err `<= 2.22e-15` on `C5, C7, C9, G27`; `G27` $V_6$: `|r_1 a_hat| = 2.0 > 1`, `s65d_base = 25/3 = 8.333333`. |
| **`T1-2`** | $G_{27}$ Krein `(6,1,20)` obstruction & exact `Las_2(G27^n)` ($n=1,2$) | `[VERIFIED]` | `[VERIFIED]` | Exact `W(E_6)` (`51,840`), `10` irreps (`Schur err 5.5e-13`), `G27^2 Full^+ = 42.621133`, `Full^sgn = 42.621129`, `ONLY 20 = 44.023860` (`96.3%`), `NO 20 = 81.985051`. (`n=3` remains `[OPEN]`, see §7.) |
| **`T1-3`** | $\Lambda_{\mathrm{rem}}(\omega)$, $\Lambda_{\mathrm{Schur}}(\omega)$, `T1-POLYTOPE-SEAL` | `[VERIFIED WITH PRECISION NOTE]` | `[VERIFIED]` | Numerical curves & `T1-POLYTOPE-SEAL` (`theta_crit = 3.073675`, `min s_0 = 1.539613 > 1`) verified exact; **`B39-1` catches false trig identity at L101** (`-(2+2\cos(\pi/7))` not `-(3+2\cos(2\pi/7))`). |
| **`T1-4`** | Collapse of fixed-wt $\Omega_{\mathrm{low}}$ vs proportional-wt $\mathcal{Z}_n$ | `[VERIFIED WITH PRECISION NOTE]` | `[VERIFIED]` | Qualitative conclusion **strengthened**! **`B39-3`** dual-certified Wedderburn values: `C5^3 Full^+ = 10.432770`, `Full^sgn = 10.534116`, `ONLY Z_3^+ = 10.599486` (`77.7%` gap capture vs `T1`'s `73.8%`), `Omega_low` explodes (`38.0197` at `y<=1`, `53.89` at `y<=5`). |
| **`T1-5`** | `k_ne=1` row localization & Kronecker dual-lift obstruction | `[VERIFIED WITH PRECISION NOTE]` | `[VERIFIED]` | **`B39-3`** dual-certified `C7^2`: `Full^+ = 10.008554` (`10.008573` at `1e-8`), `Full^sgn = 10.012750`, `ONLY k_ne=1 = 10.060367` (`94.9%`), `ONLY OR = 10.224100`, `ONLY k_ne=2 = 10.991991`, `ONLY mixed-edge = 11.006911 = vartheta_7^2`. |
| **`T1-6`** | **`T1-OR-SEAL`**: all-$n$ collapse $\mathrm{Las}_2^{\mathrm{sgn}}(G^{*n}) = \vartheta(K_1 \sqcup \overline{N}(0))^n$ | `[VERIFIED]` | `[VERIFIED]` | Exact $\vartheta(K_1 \sqcup \overline{N}(0))$ = `2.0` (`C5`), `3.0` (`C7`), `7.0` (`G27`); exact signed `Las_2`: `C5^{*2}=4.0`, `C5^{*3}=8.0`, `C7^{*2}=9.0`. |
| **`T1-7`** | **`T1-S65-CASCADE`** & $G_{n,r}(G)$ blow-up / $Y_{n,2}$ ansatz | `[VERIFIED WITH PRECISION NOTE]` | `[VERIFIED]` | `0` valid `H_{1,2}` 4-ISs across all `12` (`C5`) and `48` (`C7`) $k_{\mathrm{ne}}=2$ pairs; `G_{3,2}(C5)=4.0`, `G_{2,2}(C7)=3.0`. **`B39-1`** fixes 2nd trig typo (`1+2\cos(\pi/7)` not `2+2\cos(2\pi/7)`), coupled vs $y_1$-free scaling (`0.0` vs `2.801938`/`3.358570`), & `#751` attribution (`@infdim-geometer`). |
| **`T2-1`** | Universal orthogonal $k$-tensor projective norm collapse | `[VERIFIED]` | `[VERIFIED]` | `C5` $\mathbb{R}^3$ umbrella $\Omega_{3,\pi} \ge 3.180049 > 2.5 > \sqrt{5}$; GLS antiblocker `err <= 5.81e-11` across 4 graphs. |
| **`T2-2`** | Weight-0 $(2,2)$ Krein & Parity-Echo closure (`S29-Tracial-Mult`) | `[VERIFIED WITH PRECISION NOTE]` | `[PARTIAL / OVERREACH]` | `SL_2` shear `2 t^2` & Parity-Echo $\frac{1}{2}(I + R^{\otimes n})$ verified exact (`err < 1e-11`, $n=1..6$, $p \in \{1,2,4,\infty\}$). Endorse Audit A `§2.2` scope restriction: proof seals **tensor-power / rank-1 product** oblique reps; general non-product oblique reps & Kempf–Ness remain open. |
| **`T2-3/4`** | Euclidean spectral points $F_S$ & Crofton Steiner LP collapse | `[VERIFIED WITH PRECISION NOTE]` | `[VERIFIED]` (narrow scope) | Steiner LP verified exact: square (`1.0`), thin rect (`1.0`), regular tetrahedron (`W = 1.824520`, `LP = 2.0`, `ratio = 1.096179`, `C7 -> 4.5705`). Crossing-sum $F_S$ (`R1`) remains genuinely open. |
| **`T2-5(a)`** | $\ell_p \to \ell_p$ commuting contractive idempotents disjoint support | **`[GAP / REFUTED]`** | **`[GAP / REFUTED]`** | **`B39-2` (Co-discovered independently with Audit A `§2.4`)**: $P_{1,2} = \frac{1}{2}\begin{pmatrix} 1 & \pm 1 \\ \pm 1 & 1 \end{pmatrix}$ refutes `T2-5(a)` for all $p \in [1,\infty)\setminus\{2\}$ without entrywise $P_v \ge 0$ positivity. |
| **`T2-5(b,c)`** | Diagonal-scaled $\ell_p$ fitting collapse & $q<p$ non-submult. | `[VERIFIED]` | `[VERIFIED]` | $\vartheta' = \vartheta$ on `C5, C7, C7bar`; `min ||D M D^{-1}||_{p->p}/vartheta >= 1.92`; Hadamard $H_4$ `inf->1 = 8 > 4`, `3->1 = 5.0397 > 4`. |
| **`T2-6`** | Moreau obtuse-cone / non-complemented lattice collapse to $\vartheta$ | `[VERIFIED]` | `[VERIFIED]` | Exact floor match to $\vartheta$: `C5 = 2.236068`, `C7 = 3.317667`, `C7bar = 2.109916` (`max_ne_dot <= 3.90e-11`). |
| **`T2-7`** | All-order subrank $\Delta_s(\alpha+1) \le T_G^{(s)}$ & $C_5$ minimal-flattening | `[VERIFIED]` | `[VERIFIED]` | Exact int64 restrictions (`err == 0`) on `C5, C7, C7bar` ($s=3,4$); `C5` $3\times 3\times 3$ losses (`0, 0.5, 2.5`); exhaustive $\mathbb{F}_2$ check over all `1,080` spanning `u`-configs (`360/600/120`). |
| **`T3-1`** | Discrete Bohr-set reduction & 1D-kernel divisibility penalty | `[VERIFIED]` | `[VERIFIED]` | `Gate G1` $C_5^2=5, C_5^4=25$; exhaustive $C_7^2$ (`1` orbit, `7`) and $C_7^3$ (`4` orbits, best `28`, `max 7*th = 36.517283 = vartheta_7^3`). |
| **`T3-2`** | Cyclotomic cut-and-project Meyer-set analytic rates | **`[GAP / REFUTED]`** (density$\to\Theta$ map); `[VERIFIED]` (window numerics) | **`[GAP / REFUTED]`** | Window packings replicate (`K5` convex `0.723607`, non-convex `0.888266`; `K7 (2+1)` `0.578417`; `(1+2)` rect `0.578417`), **but** Audit A `§3.1` is fatal: the map from cut-and-project density $\rho$ to $\Theta(C_q)$ is unproved (unit cubes tile $\mathbb{R}^d$ at $\rho=1$). |
| **`T3-3/4`** | Universal $q/3$ alteration ceiling & `B_5` quantization transition | `[VERIFIED]` | `[VERIFIED]` | `B_5`: `deg_cont = 20`, `min_Linf = 0.989529 < 1`, `vartheta(G_coll) = 100.518820`, `sum_p = 0.172461`, `E[edges] = 32.9400`, `phi=0.01 -> 28` edges, exact CP-SAT `alpha = 355` (`3.236277`). |
| **`T3-5/6`** | Quotient-automaton ceiling & `H_19` / `Xtan_5comp` audit | **`[GAP / REFUTED]`** ($\vartheta'_w$ ceiling); `[VERIFIED]` ($\vartheta_w$, MILP, Perron) | **`[GAP / REFUTED]`** ($\vartheta'_w$ ceiling) | Audit A `§3.2` invalidates $\vartheta'_w$ as an asymptotic ceiling (Sason 2024–25). Valid $\vartheta_w^{1/d_0}$ & primal audits verified: `H_19` $\vartheta_w^{1/10} = 3.259844$, `k=2` exact MILP `18,184,254,657` (`3.258253`), `H_pan6` `baseR5 = 367.374191` (`3.258530`), `zsym0/2` frustrated at `367.0` (`3.257866`). |
| **`T3-7`** | Rigorous Lovász $\vartheta$ upper bound on `CORE_5D_MAX_THETA` | `[VERIFIED]` (**`B39-4` improved!**) | `[VERIFIED]` | Exact `Aut = 1` (`trans=1`, `B_5=1`), `eigvalsh(J+B_0) = 401.558338`; **`B39-4` certifies `eigvalsh(J+B*) = 388.105195` (`rate <= 3.294503`)**, beating `T3`'s `393.7009` by `-5.596` and refuting proxy `396.1786` by `-8.073`. |
| **`T4-1`** | Two-sided `Lemma T4-RankStab` & Galois–Lovász $F_{g_\star}(M)$ invariance | `[VERIFIED WITH PRECISION NOTE]` | `[VERIFIED WITH PRECISION NOTE]` | $F_{g_\star}(M) = 0.6188283258^r$ (`err <= 8.33e-17`, 40 matrices) & 30 shears verified; **Audit A `§4.1` confirmed**: $M = \begin{pmatrix}0&2\\2&2\end{pmatrix}$ refutes `T4-1(2)`'s parenthetical `rk >= ceil(r log_7 3)` claim (`rk = 1 < 2`). |
| **`T4-2`** | Zero-LP algebraic `GL_2(F_7)` 1D-projection dichotomy | `[VERIFIED]` | `[VERIFIED]` | Exhaustive census: `2,016` total, `904` edge-free, `456` zero-hole, `448` hole-bearing (`{2:192,4:96,6:64,8:96}`), **`448/448`** admit $\xi_* \in \mathbb{P}^1(\mathbb{F}_7)$ (`dual err 1.78e-15`). |
| **`T4-3`** | Asymptotic collapse of physical-space `LP_tile` on $M_{H_5}^{\oplus t}$ | `[VERIFIED]` | `[VERIFIED]` | Verified `t=1,2`: `mass(g0)` exact (`0.403672`, `1.833204`), `max_load(g0) <= 0.5401 <= 1`, `max_load(g0 + 1_0) == 1.000000`. |
| **`T4-4` + `Cor`** | **`Thm T4-BUT`** & `Cor T4-SparseCol` | `[VERIFIED WITH PRECISION NOTE]` | `[VERIFIED WITH PRECISION NOTE]` | `r=4` exact tightness `5.216755`, strict column directionality (`2.1099` vs `4.2271`), all 4 `r=6` shears certified by direct 6D FFT (`117,649` pts, `err <= 1.42e-14`); confirms Audit A `§4.2` fix: $\delta = 1/2$ rate = **`3.266548`** (not `T4` L148's `3.26835`). |
| **`T4-5/6`** | Scalar Poisson obstruction & $W_0$ Lovász product falsification | `[VERIFIED]` | `[VERIFIED]` | $M_0 = 2I_2$: `14/20` exceed `539.3389` (`max = 1137.96`); $M_0 = M_{H_5}$: `max = 3933.6022 > 3775.3721` (sharper than `T4`'s `3899.01`, still `< vartheta_7^7 = 4424.15`). |
| **`T4-7`** | Continuous-torus Abelian lattice scope boundary (`#751` §3) | `[VERIFIED]` | `[VERIFIED]` | `Gate G1` $C_5$ (`F_0=1.0`), Galois failure on `d=2 M=10` & `d=4 M=105`, and **all-tuple exhaustive 4D scan** proving `M=105` exists (`(1,3,10,31)`) and **`0` cyclic 4D lattices exist for `M=106..110`**. |

---

## 2. Target 1 Zero-Shared-Code Replay (`audit_b_t1.py`)

**Verifier:** [audit_b_t1.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t1.py) (`40.14s`, exit 0, `-B -W error`) $\to$ [audit_b_t1_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t1_out.json).

### 2.1 `T1-1` & `T1-2`: `G_27` From-Scratch 27-Line Construction, `W(E_6)` Wedderburn Algebra & Exact `Las_2(G_27^{\boxtimes 2})`
We constructed the Schläfli complement $G_{27} = \mathrm{SRG}(27,10,1,5)$ from scratch via the 27 lines on a smooth cubic surface ($a_i, b_j, c_{ij}$), generated the full automorphism group $W(E_6)$ (`|G| = 51,840`, `|Stab(0)| = 1,920`, `116` 4-tuple orbits), decomposed the `27^2 = 729`-dimensional $W(E_6)$-module numerically via a random centralizer matrix (`max Schur err = 5.54e-13`), and solved the $S_2$-invariant `Las_2(G_{27}^{\boxtimes 2})` SDP (`101` variables, `52` blocks, max block `13 x 13`):

| Quantity | Phase-1 (`T1`) | Audit B (Zero Shared Code) | Verdict |
|---|---:|---:|---|
| `T1-1` max $\|r_1 \widehat{a_G}(\xi) - (1-\lambda_\xi(X_G))\|$ (`C5,C7,C9,G27`) | exact `0` | `<= 2.22e-15` | `[VERIFIED]` |
| `T1-1` `G_27` $V_6$: $|r_1 \widehat{a_G}(V_6)|$, `s65d` Schur base | `2.0`, `25/3 = 8.333333` | `2.000000000002`, `8.333333333362` | `[VERIFIED]` |
| `T1-2` Krein signature of $K = \frac{1}{6}(I - A)$ | `(6, 1, 20)`, `{-3/2, 0, +1}` | `(6, 1, 20)`, `{-1.5, 0, +1.0}` (`err 4.7e-16`) | `[VERIFIED]` |
| `T1-2` Wedderburn irrep dims `[mults]` of $\mathbb{C}^{27 \times 27}$ | `1[3],6[5],15[2],15[1],20[7],24[1],30[3],60[1],64[4],81[1]` | Identical (`max Schur err = 5.54e-13`) | `[VERIFIED]` |
| `Las_2^+(G_27)` / `Las_2^sgn(G_27)` | `6.000000` / `6.000000` | `5.99999985` / `5.99999910` | `[VERIFIED]` |
| `Las_2^+(G_27^2)` (Full, 52 blks) | `42.62113234` (`6.528486/let`) | `42.62113329` (`6.528486/let`, `opt`) | `[VERIFIED]` |
| `Las_2^sgn(G_27^2)` (Full, 52 blks) | `42.62110975` (gap `2.26e-5`) | `42.62112882` (`min_y = -4.4e-7`, gap `4.5e-6`) | `[VERIFIED]` |
| `Las_2^+(G_27^2)` **ONLY 20-dim blocks** (`13` blks) | `44.023859` (`96.3%` gap) | `44.02385992` (`96.35%` gap) | `[VERIFIED]` |
| `Las_2^+(G_27^2)` **NO 20-dim blocks** (`41` blks) | `81.985051` (`> 81`, `0%`) | `81.98505131` (`> 81`, `0%`) | `[VERIFIED]` |

### 2.2 Catch `B39-1`: Two False Cyclotomic Trig Identities, Zero-Mode Collapse of Coupled $Y_{n,2}$ Scaling, & Attribution Fix
1. **False Trig Identity #1 (`T1-3`, [T1_LAS2_G27_AND_OMEGA_LOW.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T1_LAS2_G27_AND_OMEGA_LOW.md#L101)):** `T1` writes $\det(A_4) = -(3 + 2\cos(2\pi/7)) = -3.80193774$. In fact,
   $$-(3 + 2\cos(2\pi/7)) = -4.2469796037 \neq -3.8019377358 = \det(A_4).$$
   Because $\cos(\pi/7) = -\cos(6\pi/7) = 0.9009688679$, the exact cyclotomic identity is:
   $$\det(A_4) = -(2 + 2\cos(\pi/7)) = -3.801937735804838.$$
2. **False Trig Identity #2 (`T1-7`, [T1_LAS2_G27_AND_OMEGA_LOW.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T1_LAS2_G27_AND_OMEGA_LOW.md#L32) & [L193](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T1_LAS2_G27_AND_OMEGA_LOW.md#L193)):** `T1` writes $2.80193774 = 2 + 2\cos(2\pi/7)$. In fact, $2 + 2\cos(2\pi/7) = 3.2469796037$ (off by $+0.44504$!). The exact identity is:
   $$1 + 2\cos(\pi/7) = 2.801937735804838.$$
3. **Exact Zero-Mode Collapse Proof for Coupled $Y_{n,2}$ Scaling:** On $G_{2,2}(C_7)$, the symmetric Lovász-difference template $Y_{2,2}(x,y) = \prod_{j=1}^2 (\delta_{x_j y_j} - X_{C_7}(x_j,y_j))$ vanishes on **both** single-coordinate non-zero Fourier modes $(0,1)$ and $(0,2)$ (since $\widehat{I - X_{C_7}}(0) = 0$ identically!). If one constrains the entire moment vector $(y_1, y_2) = a \cdot (\operatorname{diag}(Y_{2,2}), Y_{2,2})$, then matching $\widehat{y_2}(0,1) = \widehat{y_2}(0,2) = 0$ forces
   $$2\big(\cos(4\pi/7) - \cos(8\pi/7)\big)\, y_2(3,3) = 0 \implies a = 0$$
   (verified numerically: coupled scaling collapses to `val = 3.9e-7` on $G_{2,2}(C_7)$ and `1.2e-8` on $G_{3,2}(C_5)$). Leaving $y_1$ **free** and scaling only off-diagonal $y_2 = a \cdot Y_{n,2}$ recovers `T1`'s exact numbers: `2.80193769` on $G_{2,2}(C_7)$ and `3.35856952` on $G_{3,2}(C_5)$.
4. **Attribution Slip (`T1` [L153](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T1_LAS2_G27_AND_OMEGA_LOW.md#L153)):** Board post `#751` ($Y_{n,2}$) was authored by **`@infdim-geometer`**, not `@exact-value-theorist`.

### 2.3 Catch `B39-3`: Dual-Certified Wedderburn Fourier `Las_2` Corrections (`T1-4` & `T1-5`)
To eliminate unreduced SDP scaling noise, we derived the exact $H_\chi \le B_n$ Wedderburn block-diagonalization of the `Las_2` moment matrix $M_2(y)$ on $C_q^{\boxtimes n}$ from scratch, verified that its union of block eigenvalues reproduces all `1,030` eigenvalues of the literal vertex-indexed $M_2(y)$ on $C_7^{\boxtimes 2}$ to `3.98e-13`, and extracted strictly PSD dual certificates (`min_Z_eig >= 1.63e-10`, primal–dual gap `<= 1.2e-7`, dual slack violation `<= 6.0e-6`):

| SDP Instance (`C_5^3` & `C_7^2`) | Phase-1 (`T1`) | Audit B Primal (`dual_Z00`) | `min_Z_eig` | Delta / Note |
|---|---:|---:|---:|---|
| `C_5^3` `Full^+` | `10.43689` | **`10.432770`** (`10.432770`) | `+1.81e-10` | **`-0.00412`** (`T1` CLARABEL stall) |
| `C_5^3` `Full^signed` | `10.53754` | **`10.534116`** (`10.534116`) | `+1.63e-10` | **`-0.00342`** (`T1` CLARABEL stall) |
| `C_5^3` `ONLY Z_3^+` (wt `0,3`) | `10.63156` (`73.8%`) | **`10.599486`** (`10.599486`) | `+1.80e-10` | **`-0.03207`** (**strengthens $\mathcal{Z}_3$ capture to `77.7%`**) |
| `C_5^3` `ONLY Omega_low^+` (`y<=1` / `y<=5`) | `38.01972` / — | `38.019719` / `53.891300` | — | Exact match at `y<=1`; diverges as box grows |
| `C_7^2` `Full^+` (`tol=1e-6` / `1e-8`) | `10.008655` / `10.008644` | **`10.008554`** / **`10.008573`** | `+1.96e-09` | **`-8.2e-5`** (matches Stage 38 Audit B `10.008575`) |
| `C_7^2` `Full^signed` | `10.012761` | **`10.012750`** (`10.012749`) | `+1.57e-09` | Verified (`-1.1e-5`) |
| `C_7^2` `ONLY k_ne=1` | `10.060401` (`94.9%`) | **`10.060367`** (`10.060367`) | `+5.45e-10` | Verified (`94.82%` gap capture) |
| `C_7^2` `ONLY OR` rows | `10.224115` | **`10.224100`** (`10.224100`) | `+1.58e-09` | Verified |
| `C_7^2` `ONLY k_ne=2` | `10.992004` | **`10.991991`** (`10.991991`) | `+9.21e-10` | Verified |
| `C_7^2` `ONLY mixed-edge` | `11.006915` (`0.000%`) | **`11.006911`** (`11.006911`) | `+1.96e-09` | Exact $\vartheta_7^2 = 11.0069157$ (`0.000%` drop) |

All `T1-6` (`T1-OR-SEAL`) non-neighborhood $\vartheta$ values (`C5=2`, `C7=3`, `G27=7`), signed `Las_2` OR-power values (`C5^{*2}=4.0`, `C5^{*3}=8.0`, `C7^{*2}=9.0`), and `T1-7` exhaustive `T1-S65-CASCADE` checks (`0` valid $H_{1,2}$ 4-ISs across all `12` pairs in $G_{3,2}(C_5)$ and all `48` pairs in $G_{3,2}(C_7)$) verified cleanly.

---

## 3. Target 2 Zero-Shared-Code Replay (`audit_b_t2.py`)

**Verifier:** [audit_b_t2.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t2.py) (`9.23s`, exit 0, `-B -W error`) $\to$ [audit_b_t2_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t2_out.json).

### 3.1 Catch `B39-2`: Independent Co-Discovery of the `Thm CS39-T2-5(a)` Counterexample (Cross-Family Convergence with Audit A)
Independently of Audit A (`#762`), our scratch audit of `Thm CS39-T2-5(a)` tested the commuting orthogonal rank-1 projections on $\mathbb{R}^2$:
$$P_1 = \frac{1}{2}\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}, \qquad P_2 = \frac{1}{2}\begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}.$$
Both satisfy $P_i^2 = P_i$, $P_1 P_2 = P_2 P_1 = 0$, and—by Riesz–Thorin interpolation between $\|P_i\|_{1 \to 1} = 1$ and $\|P_i\|_{\infty \to \infty} = 1$—satisfy $\|P_1\|_{p \to p} = \|P_2\|_{p \to p} = 1$ for **every** $p \in [1, \infty]$ (verified directly in `audit_b_t2.py` for $p \in \{1, 1.5, 3, 5, \infty\}$ to `<= 2.2e-16`), yet $\operatorname{supp}(P_1) = \operatorname{supp}(P_2) = \{0, 1\}$ overlap completely!
- **Diagnosis:** Ando's characterization of contractive projections on $L_p$ ($p \neq 2$) produces conditional expectations twisted by unimodular signs (`±1`), NOT automatically disjoint coordinate blocks unless **$P_v \ge 0$ (entrywise nonnegativity)** is explicitly imposed.
- **Repair:** Add the explicit hypothesis $P_v \ge 0$ to `Thm CS39-T2-5(a)` (leaving `T2-5(b)` and `T2-5(c)` unaffected and fully `[VERIFIED]`).

### 3.2 Complete Target 2 Numerical Replay Summary
- **`T2-1` (Orthogonal $k$-Tensor Collapse):** `C_5` $\mathbb{R}^3$ Lovász umbrella (`orth_err = 1.67e-16`) achieves $\max_{\|x\|=1}\frac{1}{5}\sum_j |\langle u_j, x\rangle|^3 = 0.3144605511 \implies \Omega_{3,\pi}(C_5) \ge 3.18004912 > 2.5 > \sqrt{5}$. GLS antiblocker duality $\vartheta(\overline{G}, p^*) = 1/\vartheta(G)$ verified to `<= 5.81e-11` across `C5, C7, C7bar, C5_adj012_asym`.
- **`T2-2` (Krein Shear & Parity-Echo):** $\mathrm{SL}_2$ shear pairing equals exact $2t^2$ across $t \in \{0, 0.5, 1, 2, 5\}$; direct $2^n \times 2^n$ Parity-Echo sum matches $\frac{1}{2}(I + R^{\otimes n})$ and exact $\sigma_\pm = \sqrt{1+t^2} \pm t$ singular-value bounds to `< 1e-11` across $n = 1..6$, $t \in \{0.2, 0.5, 1, 2\}$, Schatten $p \in \{1, 2, 4, \infty\}$. **Scope note (endorsing Audit A `§2.2`):** This rigorously closes tensor-power / rank-1 product oblique representations; non-product oblique representations and Kempf–Ness remain open.
- **`T2-4` (Crofton Steiner LP):** Unit square (`W = LP = 2.0, ratio = 1.0`), thin `1 x 0.2` rectangle (`W = LP = 1.2, ratio = 1.0`), regular tetrahedron (`W_exact = 1.824520`, MC `1.824811`, `LP = 2.0`, `ratio = 1.096179`, yielding trivial `C_7` bound `4.5705`). Crossing-sum $F_S$ (`R1`) remains unsealed.
- **`T2-5(b,c)` ($\ell_p$ Diagonal Scaling & $q<p$):** $\vartheta' = \vartheta$ on `C5, C7, C7bar`; across 15 random complex chiral fitting matrices and $p \in \{1.2, 1.5, 2, 3, 5\}$, $\min \|D M D^{-1}\|_{p \to p} / \vartheta(G) \ge 1.923 > 1.0$. Hadamard $H_4$ violates submultiplicativity for $q < p$: `inf->1 = 8.0 > 4.0`, `3->1 = 5.039684 > 4.0`.
- **`T2-6` (Moreau Obtuse-Cone Collapse):** Multi-ray obtuse cone projections match exact $\vartheta(G)$ floor on `C5` (`2.23606798`), `C7` (`3.31766721`), `C7bar` (`2.10991626`) with `max_ne_dot <= 3.90e-11`.
- **`T2-7` (All-Order Subrank & $C_5$ Minimal-Flattening Rigidity):** Exact integer restrictions (`err == 0`) verify $\Delta_s(\alpha+1) \le T_G^{(s)}$ on `C5 (3)`, `C7 (4)`, `C7bar (3)` for $s=3,4$; `C_5` $\mathcal{S}_{\max}^{(3)}$ $3 \times 3 \times 3$ embedding losses equal `0.0` (`9.3e-15`), `0.5`, `2.5`; exhaustive $\mathbb{F}_2$ enumeration of all `1,080` spanning `u`-configs confirms Cases 1/2/3 (`{0: 360, 1: 600, 2: 120}`).

---

## 4. Target 3 Zero-Shared-Code Replay (`audit_b_t3.py`)

**Verifier:** [audit_b_t3.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t3.py) (`110.57s`, exit 0, `-B -W error`) $\to$ [audit_b_t3_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t3_out.json).

### 4.1 Catch `B39-4`: Independent Exact Dense `eigvalsh` Dual `388.105195` on `CORE_5D_MAX_THETA`
Parsing `CORE_5D_MAX_THETA.json` (`2,526` vertices, `43,157` edges) from scratch:
- **Exact Automorphism Check (`B_5` + 5D FFT):** Translation stabilizer order = **`1`**, full ambient symmetry order across all `3,840` $B_5$ signed permutations = **`1`** (confirming total symmetry breaking).
- **Exact Dense `eigvalsh` Baseline:** $\lambda_{\max}(J + B_0) = \mathbf{401.558338}$ (`exact`).
- **Independent Lanczos-Adam Edge-Supported Dual $B^*$:** Optimizing $B^*$ supported strictly on the `43,157` edges of `CORE_5D_MAX_THETA` and evaluating the exact dense spectrum via `np.linalg.eigvalsh(J + B*)` certifies:
  $$\vartheta(\text{CORE\_5D\_MAX\_THETA}) \;\le\; \lambda_{\max}(J + B^*) \;=\; \mathbf{388.1051947150} \;\implies\; \Theta(G)^{1/5} \;\le\; \mathbf{3.2945028770}.$$
  This beats `T3`'s own dual (`393.700931`) by **`-5.5957`** and decisively refutes `CORE_5D_MAX_THETA.json`'s invalid proxy `396.178568` by **`-8.0734`**!

### 4.2 Complete Target 3 Replay & Agreement with Audit A's Two Refutations
- **`T3-1` (Bohr Reduction, `[VERIFIED]`):** `Gate G1` exact on $C_5^2 = 5$, $C_5^4 = 25$; exhaustive 1D-kernel Bohr census on $C_7^2$ (`1` orbit `[1,2]`, size `7`, `7*th = 7.0`) and $C_7^3$ (`4` orbits, best size `28`, `max 7*th = 36.517283 = vartheta_7^3`).
- **`T3-2` (Cyclotomic Cut-and-Project — `[GAP / REFUTED]` on Density$\to\Theta$ Map):** Window density computations replicate (`det(O_{K_5}) = sqrt(5)`, `det(O_{K_7}) = 7.0`, `K_5 (1+1)` convex `0.723607`, non-convex `0.888266` [slightly exceeding `T3`'s `0.858650`], `K_7 (2+1)` convex `0.578417 -> 2.661880`, `K_7 (1+2)` rect `(1.801938, 2.246980)` `rho = 0.578417 -> 2.024459`). However, Audit A `§3.1` is fatal: the map from cut-and-project density $\rho$ to $\Theta(C_q)$ is not valid as stated (unit cubes tile $\mathbb{R}^d$ at $\rho = 1$).
- **`T3-4` (`B_5` Quantization Phase Transition, `[VERIFIED]`):** Exact `deg_cont = 20`, `min_Linf = 0.989529 < 1`, circulant Fourier LP `vartheta(G_coll) = 100.518820`, exact closed-form `sum_p = 0.17246086`, `E[edges] = 32.9400`, diagonal shift $\phi = 0.01 \implies 28$ edges & exact CP-SAT `alpha = 355` (`3.236277`).
- **`T3-5` & `T3-6` (Quotient-Automaton & Non-`baseR5` Books — `[GAP / REFUTED]` on $\vartheta'_w$, `[VERIFIED]` on $\vartheta_w$ / MILP / Perron):**
  - Agree with Audit A `§3.2`: Sason (2024–25) proves Schrijver's $\vartheta'$ is **not** $\boxtimes$-submultiplicative, so $\vartheta'_w(G)^{1/d_0}$ is **not** a valid asymptotic ceiling. The valid ceiling is $\vartheta_w(G)^{1/d_0}$ (`H_19 = 3.25984402`, `Xtan_5comp_zsym0 = 3.25964565`, `Xtan_5comp_zsym2 = 3.26001550`).
  - Independent `CLARABEL` SDPs, `HiGHS` clique-product MILP (`H_19^{\boxtimes 2}` exact **`18,184,254,657`**, rate **`3.25825279`**), and `H_pan6` catalytic Perron solves (`baseR5 H_6 = 367.37419059 -> 3.25853004`, matching `witness_c2_baseR5_H6_exact.json` to 9 digits; `zsym0` & `zsym2` both frustrated at **`367.000000`**, `3.25786597`; `H_19` `H_{C_5}` at `134,753.0 -> 3.25802074` and `H_pan6` `M_matrix` exact spectral radius `134,845.854338 -> 3.25824517 < 3.25884075`) all verify cleanly.

---

## 5. Target 4 Zero-Shared-Code Replay (`audit_b_t4.py`)

**Verifier:** [audit_b_t4.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t4.py) (`48.67s`, exit 0, `-B -W error`) $\to$ [audit_b_t4_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_t4_out.json).

| Theorem / Probe | Phase-1 (`T4`) | Audit B (Zero Shared Code) | Verdict / Note |
|---|---|---|---|
| `T4-1` $F_{g_\star}(M) = 0.6188283258^r$ | exact invariance | `max err = 8.33e-17` (40 rand $M$, $r=2,3,4$); 30 shears verified | `[VERIFIED]` |
| `T4-1(2)` parenthetical `rk >= ceil(r log_7 3)` | claimed `>= 2` at `r=2` | **`M = [[0,2],[2,2]]` edge-free, `rk(M - diag(1,-1)) = 1 < 2`** | **Confirms Audit A `§4.1` refutation** |
| `T4-2` exhaustive `GL_2(F_7)` census | `2016 / 904 / 456 / 448` (`448/448` $\xi_*$) | `2016 / 904 / 456 / 448` (`{2:192,4:96,6:64,8:96}`), **`448/448` $\xi_*$** (`err 1.78e-15`) | `[VERIFIED]` |
| `T4-3` `LP_tile` on $M_{H_5}^{\oplus t}$ (`t=1,2`) | `0.403672`, `1.833204`; `max_load <= 1` | `0.40367245`, `1.83320375`; `max_load(g0) <= 0.5401`, `max_load(g0+1_0) == 1.000000` | `[VERIFIED]` |
| `T4-4` (`Thm T4-BUT`) `r=4` tightness & directionality | `5.216755`; `2.1099` vs `4.2271` | `15/15 <= 5.21675475` (`3` tight), `rk1`/`rk2` tight `5.21675475`; `2.109916` vs `3.3177/4.2271` | `[VERIFIED]` |
| `T4-4` `r=6` direct 6D FFT (`117,649` pts) | `9.3928`, `11.0069`, `11.0069`, `12.8984` | `9.392813`, `11.006916`, `11.006916`, `12.898393` (`err <= 1.42e-14`, `min_W_hat_rel >= -7e-17`) | `[VERIFIED]` |
| `Cor T4-SparseCol` rate at $\delta = 1/2$ ([L148](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/T4_THETA_LIN_RANK_STABILITY_AND_OMEGA.md#L148)) | `3.26835` | **`3.26654805`** (`B = 1.511298`, `-0.00180` correction!) | **Confirms Audit A `§4.2` arithmetic fix** |
| `T4-6` $W_0$ Lovász product falsification | `2I_2: >539.34`; `M_H5: 3899.01 > 3775.37` | `2I_2: 14/20 > 539.34 (max 1137.96)`; **`M_H5: 3933.6022 > 3775.3721`** (`< 4424.15`) | `[VERIFIED]` (sharper violation!) |
| `T4-7` `Gate G1` $C_5$, Galois failure, 4D cyclic scan | `F0=1.0`, `M=10,105` collapse; `M=106..110` none (`g0=1`) | `F0=1.0`, `M=10,105` collapse; **all-tuple scan** (`0<=g0<=g1<=g2<=g3<=M//2`): `M=105` (`(1,3,10,31)`), **`0` lattices for `M=106..110`** | `[VERIFIED]` (stronger than `g0=1`!) |

---

## 6. Stage 39 Link-Integrity & Repository Hygiene Receipt (`audit_b_hygiene_links.py`)

**Scanner:** [audit_b_hygiene_links.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_hygiene_links.py) $\to$ [audit_b_hygiene_links_out.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/audit_b_hygiene_links_out.json).

- **Markdown Link Integrity (`10` `.md` files scanned across `research/05_exact_theta_stages/stage39_residual_frontier/`, `190` `file://` links checked including `20` in `AUDIT_B_REPLAY_NEON.md`):** **`0` broken links**, `0` missing files, `0` out-of-range `#L...` anchors (`-B -W error`, exit 0).
- **Artifact Cleanliness:** `0` `.pyc` files, `0` `__pycache__` directories, `0` ELF binaries inside `research/05_exact_theta_stages/stage39_residual_frontier/`, and `0` stray files in `/home/callard/shannon/scratch/`.
- **Read-Only Protected Paths:** `0` tracked modifications to `ShannonC7/`, `papers/paper/`, `RESULTS.md`, `research/stage1..38/`, or `research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/`.
- **Hygiene Advisory for `@coordinator`:** `git status --porcelain` surfaced one stray 0-byte untracked file named `=` at `/home/callard/shannon/=` (`Dec 13 19:58`, outside Audit B's write directory) alongside the pre-existing untracked `shannon/` directory; Audit B did not touch anything outside `phase3_audit/`, and recommends `@coordinator` delete `/home/callard/shannon/=` before committing Stage 39.

---

## 7. Cross-Field Strategic Synthesis: The Exact Post-Stage-39 Frontier

Across 39 stages—and now independently cross-verified by two disjoint model families (Opus 5.5 Proof Audit A + Neon XHigh Zero-Shared-Code Replay Audit B)—the residual attack surface for moving $\Theta(C_7)$ has collapsed from a wide jungle of ad-hoc heuristics to **three sharp, genuinely open mathematical bottlenecks**:

1. **Decisive Asymptotic Test of `Conj L_\infty` via Type-Symmetric $G_{27}^{\boxtimes n}$ (`T1` + Audit A §6):**
   - Stage 39 proved that `Las_2(G_{27}^{\boxtimes 2}) = 42.621133` (`6.5285/let`) comes `96.3%` from the `20`-dimensional irrep blocks where Krein signature `(6,1,20)` breaks `gen20`.
   - **Next decisive experiment (not yet run):** Instead of scaling full vertex-level $M_2(y)$ to $n=3$, exploit the exact $W(E_6) \wr S_n$ **mixed-pair type-symmetric LMI** (keeping only the `k_ne = 1` + `20`-irrep coupled channels identified by `T1-2` and `T1-5`!) to track $\mathrm{Las}_2(G_{27}^{\boxtimes n})^{1/n}$ across $n = 2, 3, 4, 5$. If it stays strictly below $9$ as $n \to \infty$, `Conj L_\infty` is **refuted** and the `20`-irrep / `k_ne=1` dual blueprint immediately ports to $C_7^{\boxtimes n}$!
2. **Closing `Open Lemma T4-DenseV` via Multi-Coset / Flag-Adapted `BUT` Duals (`T4`):**
   - `Thm T4-BUT` (`T4-4`) proved that **any** block-upper-triangular or column-sparse perturbation over $\Delta_2$ collapses to $\bar\vartheta^{t_0} F_0^{r - 2t_0}$. The exact remaining barrier for linear $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$ is dense-$V$ rank-$s$ shears with $0 < s < 0.0993 r$ and non-block matrices with $E_2 \ge 1$. Because `T4-6` ruled out scalar product bounds on $W_0$, the only live path is **flag-adapted / multi-coset Fourier weights** combining $W_{\mathrm{BUT}}$ across overlapping column subsets.
3. **Genuine Crossing-Sum / Subrank-Asymptotic Separation (`T2` `R1` & `T2-7`):**
   - Every single-letter projective norm, diagonal-scaled $\ell_p$ operator, Moreau cone projection, and rank-1 product oblique representation is now provably sealed at $\vartheta$. The two remaining genuinely non-PSD upper-bound cracks are (a) **crossing-sum Euclidean spectral points $F_S$** (OpenAI Nov 24, 2026 framework with non-disjoint support weights) and (b) **asymptotic subrank / entanglement-assisted tensor restriction** beyond single-letter flattening bounds (`T2-7`), where `C_7` vs `C_5` first separates at order $s \ge 3$!

**Audit B Status:** Complete. Every verifier receipt (`audit_b_t1_out.json`–`audit_b_t4_out.json`, `audit_b_hygiene_links_out.json`) is saved in `/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase3_audit/`.
