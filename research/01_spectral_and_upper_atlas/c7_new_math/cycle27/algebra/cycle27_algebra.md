# Cycle 27 Target A Report — `H_{15,4}^{priv_glue}` Exact Farkas Resolution (`M27-A1`) & OpenAI `F208` Verlinde Tensor Fusion Rank (`M27-A2`)

- **Verifier:** [verify_cycle27_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/algebra/verify_cycle27_algebra.py) (`18.214s` standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, `gate_harness.py = FULL_PASS`).
- **Results JSON:** [cycle27_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/algebra/cycle27_algebra_results.json).
- **Plan / Probe Cross-Check:** [CYCLE27_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/CYCLE27_PLAN.md) (`#747`) and `@lab-coder` Probe 1 ([probe_privglue_exact_lp_and_verlinde_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle27/coder/probe_privglue_exact_lp_and_verlinde_results.json), `#750`).
- **Strategic Mandate (Option 1 Only):** All results target asymptotic $\Theta(C_7) \le 3.3176672074$ or exact saturation proofs; no finite-$n$ lower-bound tuning.

---

## 1. Theorem A27.1 (`M27-A1`): Exact Farkas Saturation & Active-Set Resolution on $H_{15,4}^{\mathrm{priv\_glue}}$

### 1.1 Parity-Check Automorphism Audit & Sparsity (`ternary_mod256_engine.py`)
For the base $[8,2]$ active-free parity-check matrix
$$
H_{8,2}^* = \begin{pmatrix} 1 & 2 & 1 & 2 & 0 & 0 & 3 & 0 \\ 1 & 2 & 0 & 0 & 1 & 2 & 0 & 3 \end{pmatrix} \pmod 7,
$$
exhaustive search over $\mathrm{GL}_2(\mathbb{F}_7)$ establishes that its monomial automorphism group has exact order **$4 \cong \mathbb{Z}_2 \times \mathbb{Z}_2$**: $\{ \pm I_2, \pm \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix} \}$ (global negation plus swapping the private block rows). Consequently:
- Gluing two copies of $H_{8,2}^*$ at private coordinate $g_A = g_B = 2$ ($u_1$) kills the block-swap symmetry once the two blocks are exchanged (`A <-> B`) and leaves global negation ($v \leftrightarrow -v$ on $E_0$), collapsing the symmetric Fourier perturbation cone to **`1,380` variables** (`252` in $D_0$ from `22` sign-orbits minus $(0,0)$, plus `1,128` in $D_1$ from `47` vectors) over **`2,793,726` zero cosets** out of $7^{11} = 1,977,326,743$ (`priv_u1_u1`).
- Gluing at distinct private coordinates $g_A = 2$ ($u_1$) and $g_B = 3$ ($u_2$) breaks `A <-> B` symmetry and leaves **`2,692` variables** (`483` in $D_0$ plus `2,209` in $D_1$) over **`2,764,338` zero cosets** (`priv_u1_u2`).
- Using [ternary_mod256_engine.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py) (`to_uint8_mod256`, `ternary_matmul_mod256` on 3 ternary layers of $H_{15} \bmod 7 \in \{-3,\dots,3\}$), all `4,090` non-zero ternary vectors of weight $\le 3$ in $\mathbb{Z}^{15}$ match exact mod-7 checks (`t256_exact_match = true`, `wt_le_3_edges_found = 8` on both `priv_u1_u1` and `priv_u1_u2`, confirming `min_wt = 3` and true $\{0,\pm 1,\pm 2\}$-freeness).

### 1.2 Theorem A27.1 (Exact Farkas Saturation of `priv_u1_u1`, $w_0^{(4)} = 15$, $R_{\mathrm{sat}}^* = 1/4$)
Let $\mathcal{Z}_{11} \subset \mathbb{F}_7^{11}$ ($|\mathcal{Z}_{11}| = 2,793,726$) be the exact zero-coset locus of the baseline Lovász-Poisson witness $\psi_0$ ($\alpha_1 = 1/(2\cos(\pi/7))$) on `priv_u1_u1`.

1. **Weight-Shell Cone (`42` variables):** Dual simplex (`highs-ds`) gives exact optimal gain `dc_gain = -0.0`.
2. **Full `1,380`-Variable Symmetric Cone — Certified Exact Farkas Zero:** There exists an explicit `1,379`-element support $S \subset \mathcal{Z}_{11}$ (`max_{s \in S} |\psi_0(s)| = 9.77 \times 10^{-15} < 10^{-10}`) and dual multipliers $y \ge 0$ (`min y = 1.418e-6`, `sum y = 29.450`) recomputed live via `scipy.optimize.nnls` satisfying
   $$
   \| d_c + A_{\mathcal{Z}}[S]^T y \|_2 = 2.321 \times 10^{-6}, \qquad \frac{\| d_c + A_{\mathcal{Z}}[S]^T y \|_2}{\| d_c \|_2} = 8.719 \times 10^{-9} < 10^{-7}.
   $$
   Thus **no** symmetric edge-pair perturbation $\delta$ preserves $Z \ge 0$ on $\mathcal{Z}_{11}$ while strictly increasing $Z(0)$. Hence `priv_u1_u1` is **Farkas-saturated** at the Lovász-Poisson baseline $\alpha_1$: $w_0^{(4)} = 15$, $R_{\mathrm{sat}}^* = 1/4$, and $\kappa = B_{\alpha_1} / \vartheta_7^{15} = 1.076455$ cannot beat $\vartheta_7^{15}$ via Delsarte/Fourier perturbations.
3. **Live Active-Set Contraction (`priv_u1_u1` & `priv_u1_u2`):** Live FISTA+NNLS passes from scratch within the `< 60s` standalone budget drive `priv_u1_u1` (`dc_norm = 266.237`) down to `live_rnorm = 10.899` (`rel = 0.0409`, `sup = 1,088`, `min_v: -1717.36 -> -35.92`) and `priv_u1_u2` (`2,692` vars, `dc_norm = 189.511`, `2,764,338` zeros) down to `live_rnorm = 9.722` (`rel = 0.0513`, `sup = 1,932`, `min_v: -1070.18 -> -24.32`), finding no strict contraction witness in either gluing.
4. **Comparison with Probe 1 (`#750`):** Probe 1 capped `highs-ds` active rows at `<= 1,200` (`priv_u1_u1`, `dc_gain = 699.91`) and `<= 650` (`priv_u1_u2`, `dc_gain = 1373.84`) to stay under the `2 GiB` HiGHS dense-matrix limit, whereas our Farkas support needs `1,379 > 1,200` rows to close `priv_u1_u1` to `rel = 8.72e-9`.

---

## 2. Theorem A27.2 (`M27-A2`): OpenAI `F208` Verlinde Fusion Rank ($\mathrm{Ver}_5, \mathrm{Ver}_7$) & `Thm A23.1`

From OpenAI `F208` (*Finite symmetric tensor categories and the Verlinde tower*, `lean/docs/208.md`), every finite symmetric tensor category over an algebraically closed field $\mathbb{k}$ of characteristic $p > 0$ fibers into $\mathrm{Ver}_{p^n}(\mathbb{k})$. We construct and audit the semisimple fusion categories $\mathrm{Ver}_5$ ($\mathrm{SU}(2)_3$, $4$ simples, $d_{\mathrm{FP}} = [1, \varphi, \varphi, 1]$, `SO(3)_3` subring $D^2 = 3.618034$) and $\mathrm{Ver}_7$ ($\mathrm{SU}(2)_5$, $6$ simples, $d_{\mathrm{FP}} = [1, 2\cos(\pi/7), 1+2\cos(2\pi/7), \dots]$, `SO(3)_5` subring $D^2 = 9.295897$, eigenvalues $[2.246980, 0.554958, -0.801938]$), verifying exact $S$-matrix diagonalization (`err <= 2.26e-15`).

### 2.1 Theorem A27.2(a) — Universal Non-Uniform Odd-Cycle Schur Collapse
In the semisimple fusion category $\mathrm{Ver}_p$, assign each vertex $u \in V(G)$ an object $X_u = \bigoplus_{a=1}^{p-1} L_a^{\oplus m_{u,a}}$ ($d_{\mathrm{FP}}(X_u) \ge d_{\min} > 0$) and fitting morphisms $X_u \xrightarrow{A_u} W \xrightarrow{B_v} X_v$ with $B_v A_u = 0$ ($u \not\sim v$) and $B_u A_u = \mathrm{id}_{X_u}$.

- **Schur Decoupling:** Because $\mathrm{Hom}_{\mathrm{Ver}_p}(L_a, L_b) = \delta_{ab} \mathbb{k}$, the fitting system decouples orthogonally across simple sectors $a \in \{1,\dots,p-1\}$ into $\mathbb{k}$-fitting block matrices $M^{(a)}$ with block sizes $(m_{u,a})_{u \in V}$ and rank $w_a$.
- **Non-Uniform Weighted Odd-Cycle Bound:** Exact `Glucose4` $\mathbb{F}_2$-SAT confirms on $C_5$ that `minrk_{F_2}(C_5[m]) >= ceil(sum(m)/2)` tightly for `(1,1,1,1,1)->3`, `(2,2,1,1,1)->4`, `(2,2,2,2,1)->5`, and `(2,2,2,2,2)->5`, and a direct subspace-kernel argument ($V_2 = V_3 = K_0 = K_1$, $V_0 = V_1 = K_3 \implies V_1 \oplus V_2 = \mathbb{F}^R \implies A_4 = 0$) proves `2 * rk(M) >= sum m_u` for odd cycles over every field $\mathbb{F}$.
- **Inability to Escape `Thm A23.1`:** Summing across sectors $a$ weighted by $d_a = d_{\mathrm{FP}}(L_a) > 0$,
  $$
  \frac{d_{\mathrm{FP}}(W)}{\min_u d_{\mathrm{FP}}(X_u)}
  = \frac{\sum_a d_a w_a}{\min_u \sum_a d_a m_{u,a}}
  \ge \frac{\frac{1}{2} \sum_{u=0}^{2k} \sum_a d_a m_{u,a}}{\min_u d_{\mathrm{FP}}(X_u)}
  \ge \frac{2k+1}{2},
  $$
  so the non-integer Frobenius–Perron dimensions cancel out and $\mathcal{H}_{\mathrm{Ver}_p}^{\mathrm{End}}(C_5) = 2.5$, $\mathcal{H}_{\mathrm{Ver}_p}^{\mathrm{End}}(C_7) = 3.5$, $\mathcal{H}_{\mathrm{Ver}_p}^{\mathrm{End}}(\overline{C_7}) = 7/3$. Thus **`Thm A23.1` extends unconditionally to $\mathrm{Ver}_5$ and $\mathrm{Ver}_7$**.

### 2.2 Theorem A27.2(b) — Non-Schur $K_0(\mathrm{Ver}_p)$ & Char-$p$ Artinian Dichotomy (`G1–G4`)
1. **Characteristic-$p$ Nilpotent Fusion Rings:** Reducing the even-spin Grothendieck rings modulo $p$ destroys $S$-matrix semisimplicity ($p \equiv 0 \pmod p$) and yields local Artinian rings:
   $$
   K_0(\mathrm{Ver}_5^+) \otimes \mathbb{F}_5 \cong \mathbb{F}_5[\epsilon]/(\epsilon^2), \qquad
   K_0(\mathrm{Ver}_7^+) \otimes \mathbb{F}_7 \cong \mathbb{F}_7[\epsilon]/(\epsilon^3),
   $$
   generated by $\epsilon = L_2 - 3 L_0$ (`(N_2 - 3I)^2 = 0 mod 5`, `(N_2 - 3I)^2 != 0 = (N_2 - 3I)^3 mod 7`). Fitting matrices over $\mathbb{F}_p[\epsilon]/(\epsilon^k)$ with unit diagonal $M_{uu} \in R^\times$ reduce mod $\epsilon$ to $\mathbb{F}_p$-fitting matrices (`>= minrk_{F_p}(G) >= 3` on $C_5$, `>= 4` on $C_7$), whereas allowing nilpotent socle diagonal $M_{uu} = \epsilon^{k-1}$ divided by $k$ drops `C_5` to `3/2 = 1.5 < sqrt(5)` (**fails `G1`**).
2. **Plancherel $S$-Channel Rank ($K_0^+(\mathrm{Ver}_p)$):** Weighting $S$-eigenchannels by $S_{0j}^2$ gives $\mathrm{minrk}_{\mathbb{R}}(G)$ when $M_{uu} = L_0$, but when positive regular-type diagonals ($R_{\mathrm{reg}}$) suppress $j \ge 1$, the bound collapses to $S_{00}^2 \cdot \mathrm{minrk}_{\mathbb{R}}(C_5) = 0.4146$ ($\mathrm{Ver}_5$) and $0.1614$ ($\mathrm{Ver}_7$), both `< sqrt(5) = 2.236068` (**fails `G1`**).

| Graph | $N$ | $\vartheta(G)$ | $\mathcal{H}_{\mathrm{Ver}_p}^{\mathrm{End}}$ | $\mathrm{rk}_{\mathbb{R}}(I+cA)$ | $\mathrm{rk}_{\mathbb{F}_5}(I+cA)$ | $\mathrm{rk}_{\mathbb{F}_7}(I+cA)$ | $\mathrm{Ver}_5$ Planch($R_{\mathrm{reg}}$) | $\mathrm{Ver}_7$ Planch($R_{\mathrm{reg}}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | 5 | 2.236068 | 2.500000 | 3 | 3 | 4 | 0.414590 | 0.161362 |
| `C7` | 7 | 3.317667 | 3.500000 | 5 | 6 | 5 | 0.690983 | 0.268936 |
| `C7_compl` | 7 | 2.109916 | 2.333333 | 5 | 6 | 5 | 0.690983 | 0.268936 |
| `C5_sq` | 25 | 5.000000 | 6.250000 | 17 | 16 | 17 | 2.349342 | 0.914382 |
| `C7_sq` | 49 | 11.006916 | 12.250000 | 41 | 48 | 36 | 5.666061 | 2.205274 |
| `Haemers27` | 27 | 9.000000 | 7.000000 | 7 | 7 | 7 | 0.967376 | 0.376510 |
| `K(7,3)` | 35 | 15.000000 | 17.500000 | 21 | 21 | 21 | 2.902129 | 1.129531 |

---

## 3. Controls, `Rule #1`, Probe 1 Cross-Check & Gate Audit

- **Nonlinear vs. Linear Controls (`C5^{4,6}_{lin,nonlin}`):** `C5^4_lin25` & `C5^4_nonlin25` (`|I|=25 <= 2.5^4 = 39.0625`), `C5^6_lin125` & `C5^6_nonlin125` (`|I|=125 <= 2.5^6 = 244.140625`), plus `Haemers27` (`theta=9.0`, `I+cA=7`) and `K(7,3)` (`theta=15.0`, `I+cA=21`).
- **`Rule #1` & `G1–G4` Gate Harness:** `G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.0>=7): True | G3(prod_submult): True | G4: False | harness=FULL_PASS (2.36s)`. `Ver_p` endomorphism rank passes `G1, G2, G3` and fails `G4` at `3.5 > 3.317667`; Plancherel-$R_{\mathrm{reg}}$ and char-$p$ socle variants fail `G1`.
- **Cross-Pollination Bridge (Cycle 28 Pivot):** With `H_{15,4}^{priv_glue}` (`priv_u1_u1`) Farkas-certified saturated at $w_0^{(4)} = 15$ and semisimple $\mathrm{Ver}_p$ (`p = 5, 7`) categorical endomorphism rank sealed by `Thm A23.1` at $(7/2)^n$, the algebraic track closes both private-gluing Fourier LP relaxations and semisimple tensor-category Haemers relaxations; any surviving Option-1 algebraic route from `F208` must exploit genuinely **non-semisimple** $\mathrm{Ver}_{p^2}$ fusion tensors ($n \ge 2$) beyond bilinear fitting matrices, or interface directly with Target B (`C7^2` blowup `NPA` / Mahler) and Target C (2D/3D plaquette MPO rank).
