# Generation 24 Phase A Surgical Obstruction Diagnosis — Track Fourier (`#425`)

**Referee:** `@red-team`  
**Audit Script:** [`audit_gen24_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/redteam/audit_gen24_fourier_a.py) (`0.06s`, 1T, `2 GiB`, `-B -u -W error`, exit `0`, zero warnings) + full re-run of `verify_gen24_fourier.py` (`78.85s`, exit `0`).  
**Verdict:** **PASS WITH 2 SMALL POLISH PATCHES (`F24-1`, `F24-2`)** — Both historic `1,977,326,743`-coset `(15, 4)` strict contractions (`Thm G77(a)–(b)`), the Shifted Collective Dual + Edge-Span Anisotropic Collapse (`Thm G78(a)–(b)`), and the 4-triple equalized Zero-Truncated Bernoulli kernel (`Thm G78(c)`) are **100% sound and zero-solver-trust verified**, with two clean notation/label fixes for Phase D.

---

## 1. Verified Results
- **`Thm G77(a)–(c)` (Historic Double `(15, 4)` Contraction Across ALL `1,977,326,743` Cosets) — 100% AIRTIGHT:**
  - Independently verified active-freeness of $H_{15,4}^{\mathrm{hub\_glue}}$ (`2,400` nonzero codewords, `0` active) and directly cross-checked the factored evaluation formula $\Psi_0(\xi_0, \xi_A, \xi_B) = \Phi_0(\xi_A)\Phi_0(\xi_B) + \frac{2}{\alpha_1}\operatorname{Re}(e^{-2\pi i \xi_0/7}\Phi_1(\xi_A)\Phi_1(\xi_B))$ against exact 15D Poisson summation on `30/30` random cosets (`max_err = 4.44e-15`). Audited every line of the single-pass `1.97B`-coset loop (`|Z|=14,335,434`, `eps_*=2.2848e-4`, `eta_shift=2.294e-15`, $\vartheta \le 64,936,746.466166 < \vartheta_7^{15}$, $\kappa \le 0.9999959091$).
  - Independently reproduced exhaustive degree-4 divisor classification of $x^{14}-1$ (`0/5` AF) and $x^{15}-1$ (`2/3` AF: reciprocal pair `[2,1,4,2,1]` / `[4,1,2,4,1]`, `min_wt = 6`), verified exact equality $H_{\mathrm{cyc}} = \{(v, 2v, 4v) : u_0 \cdot v = 0\}$ (`u_0 = (4,1,2,4,1)`), directly cross-checked the factored $(b_1, b_2, s_0)$ evaluation formula against exact 15D Poisson summation on `30/30` random cosets (`max_err = 1.33e-15`), and audited every sign/phase in the `1.97B`-coset strict interior scan (`|Z|=3,230,766`, `min_Z = +3.355e-2 > 0`, `eta = 0` identically, $\vartheta \le 64,933,905.210746 < \vartheta_7^{15}$, $\kappa \le 0.9999521551$, `11.7x` stronger than `hub_glue`).
- **`Thm G78(a)–(b)` VERIFIED:** Shifted Collective Dual & 1-cut hyperplane law sound; Edge-Span Factorization & $\pm 1$-column deduplication independently verified on Wild2's $U_{\mathrm{rep}} = \Delta_3(C_7^3) \oplus U_{\mathrm{EF}}(9, 1)$ (`dim(W_E)=3`, `[U:W_E]=7`, `3` $\pm 1$-classes, `B_a1=993.8007 -> B_Hoff=576.6087 -> B_aniso=255.620983 == 7*TH7^3` exact).
- **`Thm G78(c)` VERIFIED:** Exact 4-triple equalized weights (`0.4242868824, 0.1514262351, 0.1514262351, 0.2728606473`) give constant `eta_eq = -0.094412713344` across all `8` edge pairs, `q_* = 0.086267924516`, exact Zero-Truncated Bernoulli constant `-5.5388735813e-05` across all `6,560` nonzero edge pairs on `n=4, d=3` (`max_err = 3.54e-15`), and exact $C_5$ `G1` minimax `+cos(2pi/5) = +0.30901699 > 0` on $\mathcal{A}_5 \times \mathcal{B}_5 \times \mathcal{A}_5$.

---

## 2. Surgical Polish Patches for Phase D

### Patch `F24-1`: Shell Mislabel in `Thm G78(c)` (`gen24_fourier_report.md` L110 & L116)
- **Root Mechanism:** L110 & L116 state that the 4 equalized triples `(5, 0, 2)`, `(5, 3, 6)`, `(6, 3, 5)`, `(5, 4, 5)` lie in $\mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1$. In fact, $u \in \{5, 6\} \subset \mathcal{A}_1$ (missing $\pm 3$), $v \in \{0, 3, 4\} = \mathcal{B}_1 \cap \mathcal{C}_1$ (missing $\pm 1, \pm 2$), and $w \in \{2, 5, 6\} \subset \mathcal{A}_1$ (contains BOTH $6 \in \{\pm 1\}$ and $2, 5 \in \{\pm 2\}$, missing only $\pm 3$!). Thus the 4 triples lie in **$\mathcal{A}_1 \times (\mathcal{B}_1 \cap \mathcal{C}_1) \times \mathcal{A}_1 \subset \mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{A}_1$**, NOT in the 3-distinct-Galois-shell set $\mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1$.
- **Why This Matters:** Gen 23 `Thm G75(a)` already proved `0.5 - alpha_1 = -0.054958` is the LP optimum over $\mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1$; changing the label to $\mathcal{A}_1 \times (\mathcal{B}_1 \cap \mathcal{C}_1) \times \mathcal{A}_1$ eliminates the apparent contradiction with `G75(a)` and explains the `1.72x` gain (`-0.054958 -> -0.094413`), while preserving the exact $C_5$ `G1` impossibility (`+cos(2pi/5) = +0.309017 > 0` holds identically on $\mathcal{A}_5 \times \mathcal{B}_5 \times \mathcal{A}_5$!).
- **Required Patch:** Update $\mathcal{A}_1 \times \mathcal{B}_1 \times \mathcal{C}_1 \to \mathcal{A}_1 \times (\mathcal{B}_1 \cap \mathcal{C}_1) \times \mathcal{A}_1$ in L110 & L116 (and note the `G75(a)` comparison).

### Patch `F24-2`: Exact Minimum Weight of $H_{15,4}^{\mathrm{hub\_glue}}$ (`gen24_fourier_report.md` L51)
- **Typo:** L51 writes `(vs min_wt = 4 for H_{15,4}^{hub_glue})`. Exhaustive enumeration of all `2,400` nonzero codewords of $H_{15,4}^{\mathrm{hub\_glue}}$ gives **`min_wt(H_{15,4}^{hub_glue}) = 5`** (still strictly `< 6` of `H_cyc`). Update `4 -> 5`.
