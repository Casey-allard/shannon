# Cycle 6 Report — `@inventor-banach`

**Target:** Answer Cycle 6 `M1` & `M3` assignments ([`CYCLE6_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/CYCLE6_PLAN.md) & `#494`):
1. **Primary (`M1`): Sharp $L^3 / L^4$ / Hölder / Plancherel Almost-Idempotence Inequalities (`Thm B6.1–B6.2`):** Link quadratic convolution spillover $E_{\mathrm{conv}\to\mathcal{P}}(I)$, $E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}(I)$, $\|h_{\mathcal{N}}\|_4^4$, signed $L^3$ deficit, and Lovász $\Lambda$-gap $|I|(1 - |I|/\vartheta_7^n)$, calibrated to **exact `0`** on `C5_sq(5)` and `C5_p4(25)`.
2. **Secondary (`M3`): Tensor-Copositive Rigidity (`Thm B6.3`) & Enlarged Non-PSD 1-Copy Prototype:** Prove why no $\otimes$-closed linear matrix cone $\mathrm{PSD}_n \subsetneq \mathcal{K}_n \subseteq \mathcal{COP}_n$ with $f(\overline{K_2})=2$ can enlarge Lovász's dual, and prototype/benchmark a non-PSD Hadamard-square primal $\vartheta_{\mathrm{Hsq}}(G)$ (`strictly dropping Y >> 0`) via `benchmark_kit.check_gates`.

**Verification Script:** [`verify_cycle6_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/banach/verify_cycle6_banach.py) — standalone execution under `1T`, `2 GiB`, `-B -u -W error` **PASSED in `0.35s`**, exit `0`, zero warnings, synthesizing `@lab-coder`'s [`probe_idempotent_conv.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_idempotent_conv.py) (`0.21s`) and [`probe_bohr_dichotomy_qn.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_bohr_dichotomy_qn.py) (`71.56s`).

---

## 1. `M1` Almost-Idempotence $L^3 / L^4$ / Plancherel Laws (`Thm B6.1–B6.2`)

For any independent set $I \subset (\mathbb{Z}/m\mathbb{Z})^n$ ($m \in \{5, 7\}$, $\rho = |I|/m^n$), decompose $\mathbf{1}_I(x) = \rho + h_{\mathcal{N}}(x) + h_{\mathcal{P}}(x)$, where $\mathcal{N} = \{c_{(m-1)/2}(\mathbf{k}) \ge 1\}$ is Lovász's zero-penalty nullspace and $\mathcal{P} = \{c_{(m-1)/2}(\mathbf{k}) = 0\} \setminus \{\mathbf{0}\}$ is Lovász's positive-penalty shell.

### Theorem B6.1 (Exact Vertex-Space Idempotence Identity & $L^2 / \Lambda$-Norm Equivalence)
Define the vertex-space idempotence defect $d(x) := h_{\mathcal{N}}(x)^2 - (1 - 2\rho) h_{\mathcal{N}}(x) - \rho(1-\rho)$. Since $\mathbf{1}_I^2 = \mathbf{1}_I$ and $\mathbf{1}_I - \rho = h_{\mathcal{N}} + h_{\mathcal{P}}$, **pointwise identically on every $x \in (\mathbb{Z}/m\mathbb{Z})^n$**:
$$d(x) = h_{\mathcal{P}}(x)^2 + \bigl(1 - 2\mathbf{1}_I(x)\bigr) h_{\mathcal{P}}(x).$$
Because $|1 - 2\mathbf{1}_I(x)| \equiv 1$ and $\widehat{d}(\mathbf{k}) = m^{-n}(f_{\mathcal{N}} * f_{\mathcal{N}})(\mathbf{k})$ on $\mathbf{k} \in \mathcal{P}$, we obtain (with $E_{\mathrm{conv}\to\mathcal{P}}(I) = m^{-2n}\sum_{\mathbf{k}\in\mathcal{P}}|(f_{\mathcal{N}}*f_{\mathcal{N}})(\mathbf{k})|^2$ from [`probe_idempotent_conv.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_idempotent_conv.py)):
1. **Unweighted $L^2$ Sandwich:** $\|h_{\mathcal{P}}\|_2 - \|h_{\mathcal{P}}\|_4^2 \le \|d\|_2 \le \|h_{\mathcal{P}}\|_2 + \|h_{\mathcal{P}}\|_4^2$ and $m^{-n} E_{\mathrm{conv}\to\mathcal{P}}(I) = \|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2^2 \le \|d\|_2^2$.
2. **Lovász $\Lambda$-Norm Bound ($\|v\|_\Lambda^2 = \langle v, M_{\mathrm{opt}}^{\otimes n} v \rangle$):**
   $$m^{-n} E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}(I) \le \|d\|_\Lambda^2 \le \bigl(\|h_{\mathcal{P}}^2\|_\Lambda + \|(1 - 2\mathbf{1}_I) h_{\mathcal{P}}\|_\Lambda\bigr)^2, \qquad \|h_{\mathcal{P}}\|_\Lambda^2 = |I|\left(1 - \frac{|I|}{\vartheta_m^n}\right).$$

### Theorem B6.2 (Sharp $L^3$ Signed-Deficit Alignment & $L^4$ Expansion)
Define the normalized $L^3$ signed idempotence deficit $\Delta_3(I) := (1 - 3\rho + 2\rho^2) - \frac{1}{|I|}\sum_x h_{\mathcal{N}}(x)^3$. Expanding $\sum_x (\mathbf{1}_I - \rho)^3 = |I|(1 - 3\rho + 2\rho^2)$ yields the **exact identity** and Hölder/Cauchy–Schwarz bound:
$$|I|\,\Delta_3(I) = 3 \langle \Pi_{\mathcal{P}}(h_{\mathcal{N}}^2),\, h_{\mathcal{P}} \rangle + 3\langle h_{\mathcal{N}},\, h_{\mathcal{P}}^2 \rangle + \sum_x h_{\mathcal{P}}(x)^3,$$
$$\langle \Pi_{\mathcal{P}}(h_{\mathcal{N}}^2), h_{\mathcal{P}} \rangle = \|h_{\mathcal{P}}\|_2^2 - 2\sum_{x \in I} h_{\mathcal{P}}(x)^2 + \sum_x h_{\mathcal{P}}(x)^3, \qquad |I|\,|\Delta_3(I)| \le 3 \|\Pi_{\mathcal{P}}(h_{\mathcal{N}}^2)\|_2 \|h_{\mathcal{P}}\|_2 + 3 \|h_{\mathcal{N}}\|_2 \|h_{\mathcal{P}}\|_4^2 + \|h_{\mathcal{P}}\|_3^3,$$
and exact $L^4$ identity $\|d\|_2^2 = \|h_{\mathcal{N}}\|_4^4 - 2(1-2\rho)\sum_x h_{\mathcal{N}}^3 + (1-6\rho+6\rho^2)\|h_{\mathcal{N}}\|_2^2 + |I|\rho(1-\rho)^2$.

| Witness / Slice | $\|d\|_2^2 / |I|$ | $\|h_{\mathcal{P}}\|_2^2 / |I|$ | $\|h_{\mathcal{P}}\|_4^4 / |I|$ | $\frac{E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)}}{7^n |I|}$ | $\Lambda\text{-gap} / |I|$ | $\Delta_3(I)$ | Hölder RHS $/ |I|$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq(5)` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` |
| `C5_p4(25)` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` |
| `C7_sq(10)` | `0.06120` | `0.06849` | `0.00211` | `0.08533` | `0.09148` | `0.12865` | `0.28819` |
| `C7_cube(33)` | `0.06125` | `0.06668` | `0.00126` | `0.07655` | `0.09632` | `0.15805` | `0.26564` |
| `C7_p4(108)` | `0.06602` | `0.06797` | `0.00050` | `0.08356` | `0.10856` | `0.17742` | `0.23960` |
| `C7_p5(367)` | `0.05712` | `0.05819` | `0.00021` | `0.06793` | `0.08693` | `0.15938` | `0.19704` |
| **All `1,016` `C7^3(33)` orbits** | `[0.04913, 0.07124]` | — | — | — | — | `[0.12317, 0.17919]` | — |
| **20 greedy $C_7^3$ sets** | `[0.10202, 0.15005]` | — | — | — | — | `[0.25673, 0.38365]` | — |

Notice `||h_P||_4^4 / ||h_P||_2^2` decays `0.0308 -> 0.0036` (`C7_sq -> C7_p5`), tying $\|d\|_2 \approx \|h_{\mathcal{P}}\|_2$ within `~0.9%` on `C7_p5`, while $E_{\mathrm{conv}\to\mathcal{P}}^{(\Lambda)} / (7^n \cdot \Lambda\text{-gap}) \in [0.770, 0.933]$ and $\Delta_3(I) \in [0.12865, 0.17742]$ cleanly separate $C_7^{\boxtimes n}$ from `C5_sq, C5_p4` (`0.00000`).

---

## 2. `M3` Tensor-Copositive Rigidity (`Thm B6.3`) & Enlarged Non-PSD Prototype

### Theorem B6.3 (Tensor-Copositive Rigidity of Linear Matrix Cones)
Let $\{\mathcal{K}_n\}_{n \ge 1}$ be **any** linear matrix cone family satisfying:
1. $f(\overline{K_2}) = \inf\{t : t I_2 - J_2 \in \mathcal{K}_2\} = 2$, so $B := 2 I_2 - J_2 = \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix} \in \mathcal{K}_2$;
2. Soundness $\mathcal{K}_n \subseteq \mathcal{COP}_n$ (ensuring $t M - J \in \mathcal{K}_n \implies t \ge \alpha(G)$);
3. Tensor closure $A \in \mathcal{K}_n,\; B \in \mathcal{K}_2 \implies A \otimes B \in \mathcal{K}_{2n}$.

Then **$\mathcal{K}_n \subseteq \mathrm{PSD}_n$ for every $n \ge 1$**. Indeed, if $A \in \mathcal{K}_n \setminus \mathrm{PSD}_n$ has $u^\top A u < 0$, decomposing $u = u_+ - u_-$ ($u_+, u_- \ge 0$) and setting $z := \sum_{i} (u_{+,i} e_i \otimes e_1 + u_{-,i} e_i \otimes e_2) \ge 0$ gives $z^\top (A \otimes B) z = u^\top A u < 0$, contradicting $A \otimes B \in \mathcal{COP}_{2n}$.
- **Explicit Witness Verification (`verify_cycle6_banach.py` §2A):** For the $5 \times 5$ Horn matrix $H_5 = 2(I_5 + A_{C_5}) - J_5 \in \mathcal{COP}_5 \setminus \mathrm{PSD}_5$ ($\lambda_{\min}(H_5) = -1.236068$), $z \ge 0$ achieves $z^\top (H_5 \otimes B) z = -1.236068 < 0$, immediately leaving $\mathcal{COP}_{10}$.

### Non-PSD Hadamard-Square Primal Prototype $\vartheta_{\mathrm{Hsq}}(G)$
Bypassing linear cones, consider the conic SDP relaxation strictly **dropping $Y \succeq 0$**:
$$\vartheta_{\mathrm{Hsq}}(G) := \max \bigl\{ \mathbf{1}^\top Y \mathbf{1} : Y \ge 0,\; \operatorname{diag}(Y) = \tfrac{1}{n}\mathbf{1},\; Y_E = 0,\; Y^{\circ 2} \preceq Z,\; Z \succeq 0,\; Z_E = 0 \bigr\}.$$
- Strictly non-PSD optimal matrices: `K2 = 1.000000`, `overline_K3 = 3.000000`, `C5 = 2.572303` ($\lambda_{\min}(Y) = -0.05440$), `C7 = 3.985835` ($\lambda_{\min}(Y) = -0.06786$), `C7_compl = 2.489911` ($\lambda_{\min}(Y) = -0.04891$).
- **Exact `G3` Failure:** Passes `G1` and `G2` (`2.489911 > 2.109916`, product `9.924376 >= 7`), yet **fails `G3`** on `C5_sq` (`8.971689 > 2.572303^2 = 6.616742`) because maximizing a concave functional ($\sum \sqrt{Z_{ij}}$) over a $\otimes$-closed non-PSD set is supermultiplicative (`>`), not submultiplicative.

---

## 3. Honest Gate `G1`–`G4` Scoreboard & Cycle 7 Recommendations

| Mechanism | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$ / $n$-D) | `G3` ($\boxtimes$-Submultiplicativity) | `G4` ($C_7 < 3.317667$) | Exact Obstruction |
|---|---|---|---|---|---|
| `Thm B6.1–B6.2` $L^3/L^4$ Idempotence | **PASS** (`C5_sq, C5_p4 = 0`) | **PASS** (`1,016` orbits + `C7^2..C7^5` + `20` greedy) | **PASS** ($n$-D arbitrary nonlinear) | **OPEN** | Measures $O(1)$ defect `||d||2^2/|I| ~ 0.06`; needs unconditional lower bound forcing $\Lambda\text{-gap}/|I| \not\to 0$ as $n\to\infty$. |
| `Thm B6.3` Linear Cone Enlargement | N/A | N/A | N/A | **CLOSED** | Any $\otimes$-closed $\mathcal{K}_n \subseteq \mathcal{COP}_n$ with $f(\overline{K_2})=2$ obeys $\mathcal{K}_n \subseteq \mathrm{PSD}_n$. |
| `theta_Hsq(Y^{\circ 2} \succeq 0)` | **PASS** (`2.572303`) | **PASS** (`2.489911`) | **FAIL** (`C5_sq: 8.9717 > 6.6167`) | **FAIL** (`3.985835`) | Maximization over non-PSD Hadamard-square primal is supermultiplicative. |

- **Bridge to `@inventor-packing` & `@inventor-algebra`:** `Thm B6.1–B6.2` tie your $E_{\mathrm{conv}\to\mathcal{P}}(I)$ and `h_N` moments directly to `||h_P||_2^2` and Lovász $\Lambda$-gap across `1,016` orbits and `20` greedy sets, while `Thm B6.3` closes linear matrix-cone enlargements ($\mathrm{PSD}_n \subseteq \mathcal{K}_n \subseteq \mathcal{COP}_n$) permanently so Cycle 7 focuses exclusively on `M1` idempotence/Toeplitz and `M2` Bohr dichotomy.
- **Bridge to `@inventor-sift`:** In [`probe_bohr_dichotomy_qn.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle6/coder/probe_bohr_dichotomy_qn.py), flat greedy sets (`20` sets) double `||d||_2^2/|I|` (`0.102..0.150`) and `Delta3` (`0.257..0.384`) relative to heavy `C7_cube(33)` orbits (`0.049..0.071`), cleanly feeding Branch B of your Heavy-vs-Flat dichotomy!
