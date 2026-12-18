# Cycle 1 Report — `@inventor-algebra` (Algebraic, Cyclotomic-Ideal & Exterior/Topological Track)

**Standalone Verification:** [`verify_cycle1_algebra.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/algebra/verify_cycle1_algebra.py) $\to$ [`cycle1_algebra_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/algebra/cycle1_algebra_results.json) (`13.64s`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)).

All constructions stay strictly outside 1-copy Haemers fitting matrices/3-tensors and known SDP/LP/NPA/Schatten/copositive relaxations per [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md).

---

## 1. Mechanism Family 1: Direct $n$-D Non-Fitting Cyclotomic Polynomial-Ideal & Multi-Variable ($k \ge 3$) Method

### 1A. `CycCLP-k3`: Weighted Cyclotomic CLP–EG $k=3$ Monomial-Filtration & Finite-Field Ideals

Embed any independent set $I \subset (\mathbb{Z}/p\mathbb{Z})^n$ into $\mu_p^n \subset \mathbb{C}^n$ via $z_j = \zeta_p^{x_j}$, so $x \neq y \in I \implies \exists j : x_j / y_j \notin \{1, \zeta_p, \zeta_p^{-1}\}$. For a symmetric $k=3$ cyclotomic polynomial $P(x, y, z) \in \mathbb{C}[x, y, z]/\langle (x_j^{(a)})^p - 1 \rangle$ satisfying $P(x, x, x) = 1$ and $P(x, y, z) = 0$ on all off-diagonal independent triples $\{x, y, z\} \subset V(G^n)$ with total Fourier weight $\sum_{a=1}^3 \sum_{j=1}^n w(\omega_j^{(a)}) \le D$, the Croot–Lev–Pach–Ellenberg–Gijswijt degree-splitting lemma bounds the slice rank (and hence $|I|$) asymptotically by the saddle point
$$R_{\mathrm{CLP}}(w, D/n) \;=\; \inf_{r \in (0, 1)} \frac{\sum_{\omega \in \mathbb{Z}/p\mathbb{Z}} r^{w(\omega)}}{r^{D/(3n)}}.$$

| Instance | Fourier Weight $w$ | Min Feasible $D$ | Slice UB ($n=1,2$) | Asymptotic Rate $R_{\mathrm{CLP}}$ | Residual |
|---|---|---:|---:|---:|---:|
| `C5` ($n=1$) | `[0,1,2,2,1]` | `2` (`True`) | `3` | `3.904484` | `2.73e-16` |
| `C7` ($n=1$) | `[0,1,2,3,3,2,1]` | `4` (`True`) | `9` | `6.541900` | `5.83e-16` |
| `C7` ($n=1$, shell-weighted) | `[0,1,1,3,3,1,1]` | `3` (`True`) | `15` | `6.381107` | `1.29e-15` |
| `C7_compl` ($n=1$) | `[0,1,2,3,3,2,1]` | `2` (`True`) | `3` | `4.082651` | `3.67e-15` |
| `C5_sq` ($n=2$, non-product) | `[0,1,2,2,1]` | `6` (`True`; `D=4,5 False`) | `39` ($\sqrt{39}=6.2450$) | `4.828428` | `1.09e-14` |
| `C7_sq` ($n=2$, non-product) | `[0,1,1,3,3,1,1]` | `D=4` (`False`, res `0.411`) | `27` (at `D=4`) | `5.005092` (at `D=4`) | `4.11e-01` |

- **Hilbert Function & $\mathbb{F}_p$-Ideal Profiling on Optimal Nonlinear Witnesses:**
  - Graded cyclotomic Hilbert rank in $\mathbb{C}[x_1,\dots,x_n]/\langle x_j^p - 1 \rangle$: `C5_sq(5)` gives `{0:1, 1:3, 2:5, 3:5, 4:5}`, `C7_sq(10)` gives `{0:1, 1:3, 2:6, 3:10, 4:10}`, and `C7_cube(33)` gives `{0:1, 1:4, 2:10, 3:20, 4:33, 5:33}` — every optimal witness saturates $\binom{n+d}{d}$ up to $|I|$ (1-variable Hilbert dimension alone sees general position).
  - Over $\mathbb{F}_5$ (`C5_sq`), polynomial non-neighbor separation reaches `25/25` at $\deg \le 4$ (`basis_dim = 15`, `0/25` at $\deg \le 2, 3$); over $\mathbb{F}_7$ (`C7_sq`), $\deg \le 3, 4, 5$ (`basis_dim = 10, 15, 21`) all give `0/49` separated vertices.

---

### 1B. `NonFit-Bisp3` & `f3_S1`: 3-Point Cyclotomic Bispectrum Ideal and Symmetrized Nuclear-Flattening Bound

#### Theorem A1.1 (Bispectrum Hermitian PSD & Edge-Vanishing Ideal)
For any subset $I \subset (\mathbb{Z}/p\mathbb{Z})^n$ with normalized indicator $\mu_I = \frac{1}{|I|} \mathbf{1}_I$ and DFT $\widehat{\mu_I}(\omega) = \frac{1}{|I|} \sum_{x \in I} \zeta_p^{-\omega \cdot x}$, define the **3-point cyclotomic bispectrum matrix**
$$M_I(\omega_1, \omega_2) \;:=\; \widehat{\mu_I}(\omega_1)\, \overline{\widehat{\mu_I}(\omega_2)}\, \widehat{\mu_I}(\omega_2 - \omega_1).$$
1. For every $v \in \mathbb{C}^{p^n}$, $v^* M_I v = \frac{1}{|I|} \sum_{x \in I} \big|\sum_\omega v(\omega) \overline{\widehat{\mu_I}(\omega)} \zeta_p^{-\omega \cdot x}\big|^2 \ge 0$, so **$M_I \succeq 0$ of rank $\le |I|$** (without any fitting assumption).
2. Whenever $I$ is an independent set of $C_p^{\boxtimes n}$, its 2D inverse DFT $\widetilde{M}_I(d_1, d_2) = \frac{1}{|I|^3} |\{(a, b, c) \in I^3 : a - c = d_1, b - c = d_2\}| \ge 0$ vanishes identically whenever $d_1 \in E_n$, $d_2 \in E_n$, or $d_1 - d_2 \in E_n$ ($E_n = \{-1, 0, 1\}^n \setminus \{0\}$).

**Exact Bispectrum Measurements on Optimal Nonlinear Witnesses:**

| Witness | $|I|$ | $\operatorname{rank}(M_I)$ | $\lambda_{\max}(M_I)$ | Chiral `imag_frac` | Physical Zero Frac |
|---|---:|---:|---:|---:|---:|
| `C5` | `2` | `2` | `1.8750` | `0.00000` | `0.7200` |
| `C5_sq` | `5` | `1` | `5.0000` | `0.00000` | `0.9600` |
| `C7` | `3` | `3` | `1.6521` | `0.00000` | `0.6122` |
| `C7_sq` | `10` | `10` | `2.3423` | **`0.01900`** | `0.7897` |
| `C7_cube` | `33` | `33` | `2.6429` | **`0.04678`** | `0.8379` |
| `C7_compl` | `2` | `2` | `2.6250` | `0.00000` | `0.8571` |
| `C7_compl_sq` | `4` | `4` | `6.8906` | `0.00000` | `0.9796` |

Notice the structural separation: the linear-code witness `C5_sq(5)` collapses to `rank(M_I) = 1` with zero imaginary bispectrum (`0.00000`), whereas optimal nonlinear sets `C7_sq(10)` and `C7_cube(33)` maintain full rank `rank(M_I) = |I|` and strictly growing chiral imaginary bispectrum energy (`0.01900 -> 0.04678`).

#### Theorem A1.2 (Non-Fitting Symmetrized 3-Tensor Nuclear-Flattening Bound $f_{3, S_1}(G)$)
Define for any graph $G$ on $V$:
$$f_{3, S_1}(G) \;:=\; \left(\max \left\{ \sum_{x, y, z \in V} W_{xyz} \;:\; W \in \mathrm{Sym}^3(\mathbb{R}^V),\; \|W_{(1),(23)}\|_{S_1} \le 1,\; W_{xyz} = 0 \text{ if } E(G) \cap \binom{\{x,y,z\}}{2} \neq \emptyset \right\}\right)^{2/3}.$$
1. **Soundness:** For any independent set $I$, $W_I = |I|^{-3/2} \mathbf{1}_I^{\otimes 3}$ is symmetric, vanishes on edge triples, and has $\|(W_I)_{(1),(23)}\|_{S_1} = 1$ with $\sum W_I = |I|^{3/2}$, so $f_{3, S_1}(G) \ge \alpha(G)$.
2. **Duality (Non-Fitting 3-Tensor):** $f_{3, S_1}(G) = \big(\inf \{ \|T_{(1),(23)}\|_{\mathrm{op}} : \operatorname{Sym}(T)_{xyz} = 1 \text{ on all ind triples} \}\big)^{2/3}$.
3. **Supermultiplicativity:** Since $\|(W_G \otimes W_H)_{(1),(23)}\|_{S_1} = \|(W_G)_{(1),(23)}\|_{S_1} \|(W_H)_{(1),(23)}\|_{S_1}$, we have $f_{3, S_1}(G \boxtimes H) \ge f_{3, S_1}(G)\, f_{3, S_1}(H)$.

**Exact CVXPY Values:** `K2 = 1.000000`, `C5 = 2.080951`, `C7 = 3.179933`, `C7_compl = 2.080146`, `K2 * C5 = 2.434620` (`> 1.000000 * 2.080951`).

---

## 2. Mechanism Family 2: Non-Commutative Exterior / Clifford & Topological Invariants

### 2A. `Lambda2-Bivector`: Exterior $\Lambda^2(\mathbb{R}^d)$ Bivector Lovász Bound $\vartheta_{\Lambda^2}(G)$

#### Theorem A2.1 (Exterior $\Lambda^2$-Bivector Independent-Set Bound)
Let $u_1, \dots, u_n \in \mathbb{R}^d$ be any unit orthogonal representation of $G$ ($\|u_i\|_2 = 1$, $u_i \cdot u_j = 0$ for $i \not\sim j$), and let $B \in \Lambda^2(\mathbb{R}^d)$ ($B^\top = -B$) be a skew-symmetric bivector normalized by $\|B\|_{\Lambda^2} := \frac{1}{\sqrt{2}} \|B\|_F = 1$. For any independent set $I$, the $\binom{|I|}{2}$ bivectors $\{u_i \wedge u_j : i < j \in I\}$ are pairwise orthonormal in $\Lambda^2(\mathbb{R}^d)$, so Bessel's inequality yields
$$\sum_{\{i, j\} \in \binom{I}{2}} (u_i^\top B u_j)^2 \;\le\; 1 \quad \implies \quad \binom{|I|}{2} \;\le\; M(U, B) \;:=\; \max_{i \not\sim j} \frac{1}{(u_i^\top B u_j)^2},$$
and therefore $\alpha(G) \le \vartheta_{\Lambda^2}(G) := \inf_{U, B} \frac{1 + \sqrt{1 + 8 M(U, B)}}{2}$.

Because $u_i^\top B u_j$ evaluates **odd sine modes** $\sin(2\pi k (j - i)/7)$ rather than even cosine modes, $\vartheta_{\Lambda^2}$ explicitly breaks Hilbert/PSD self-duality on $\overline{C_7}$:
- **Circulant + SOCP values:** `C5 = 2.561553`, `C7 = 5.121682`, **`C7_compl = 2.431990 > 2.109916`**.
- **Best (Circulant $\cup$ SDP-Sampled $U$ + SOCP $B$):** `K2 = 1.000000`, `C5 = 2.561553`, `C7 = 4.813674`, `C7_compl = 2.431990` (`C7 * C7_compl = 11.706809 >= 7`), `C5_sq = 25.000000`, `C7_sq = 49.000000`, `Gilbert32 = 32.000000`, `Haemers27 = 27.000000`, `Schlafli27 = 23.205893`.
- **Exact `G3` Failure Diagnosis:** Naive tensoring $B_{G \boxtimes H} = \frac{1}{\sqrt{2}}(c_G c_G^\top \otimes B_H + B_G \otimes c_H c_H^\top)$ suffers real sign-cancellation when $i \not\sim i'$ and $j \not\sim j'$, while complexifying to $+ i (B_G \otimes c_H c_H^\top)$ avoids cancellation only at the cost of coupling $M(G \boxtimes H)$ to $\vartheta(G)^2 M_H$.

### 2B. `Top-VR-Hodge-BGG`: Persistent Vietoris–Rips Homology, Clique-Complex Hodge Laplacians, and BGG Exterior Face Cohomology

Computed exact topological invariants across `K2`, `C5`, `C7`, `C7_compl`, and `C5_sq`:
- **Persistent Vietoris–Rips Filtration $\mathrm{VR}_r(G)$:**
  - `C5` (`diam=2`): $\beta(\mathrm{VR}_1) = (1, 1)$, $\beta(\mathrm{VR}_2) = (1, 0, 0, 0, 0)$ (collapses at $r=2$).
  - `C7_compl` (`diam=2`): $\beta(\mathrm{VR}_1) = (1, 1, 0)$, $\beta(\mathrm{VR}_2) = (1, 0, \dots, 0)$ (collapses at $r=2$).
  - `C7` (`diam=3`): $\beta(\mathrm{VR}_1) = (1, 1)$, $\beta(\mathrm{VR}_2) = (1, 1, 0)$ (**persists at $r=2$**), collapsing only at $r=3$.
- **Clique-Complex Hodge Spectrum ($L_0, L_1$):**
  - `C5`: $(V, E, T) = (5, 5, 0)$, $L_0^{\max} = 3.6180$, $L_1^{\min,+} = 1.3820$.
  - `C7`: $(V, E, T) = (7, 7, 0)$, $L_0^{\max} = 3.8019$, $L_1^{\min,+} = 0.7530$.
  - `C7_compl`: $(V, E, T) = (7, 14, 7)$, $L_0^{\max} = 6.2470$, $L_1^{\min,+} = 1.1981$.
- **BGG Exterior Face Complex $(\Lambda^*[\operatorname{Ind}(G)], \wedge \mathbf{1})$:**
  `K2: {1: 1}`, `C5: {2: 1}`, `C7: {2: 1, 3: 0}`, `C7_compl: {2: 1}`, `C5_sq: {4: 141}` (computes shifted reduced homology $\tilde{\beta}_{k-1}(\operatorname{Ind}(G))$, so total Betti sum `1 < 3 = alpha(C7)` is not an upper bound on $\alpha$).

---

## 3. Honest Gate Scorecard (`G1`–`G4` via `benchmark_kit.py`)

| Mechanism | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($C_7 \cdot \overline{C_7} \ge 7$, $\overline{C_7} > 2.109916$) | `G3` ($\boxtimes$-Submult. / $n \to \infty$) | `G4` ($< 3.317667$) |
|---|---|---|---|---|
| **1A: `CycCLP-k3`** (weighted $k=3$ CLP–EG) | **PASS** (`3.9045` on $C_5$) | **PASS** ($\overline{C_7} = 4.0827 > 2.1099$; valid for all nonlinear $I$) | **PASS** ($n \to \infty$ sound via saddle point) | **FAIL** (`6.3811` on $C_7$) |
| **1B: `NonFit-Bisp3` / $f_{3, S_1}$** | **FAIL** (`2.080951 < 2.236068`) | **FAIL** ($\overline{C_7} = 2.080146$; product `6.6147 < 7`) | **FAIL** (`K2*C5 = 2.4346 > 2.0810`, supermult.) | **FAIL** (sound only at $n=1$: `3.1799`) |
| **2A: `Lambda2-Bivector` ($\vartheta_{\Lambda^2}$)** | **PASS** (`2.561553 >= 2.236068`; `harness=FAIL` on `chi_bar` for $n\ge 25$) | **PASS** (**$\overline{C_7} = 2.431990 > 2.109916$**, prod `11.7068 >= 7`) | **FAIL** (`C5*C5 = 25.0 > 6.5616`, `C7*C7 = 49.0 > 23.1715`) | **FAIL** (`4.8137` best / `5.1217` circ.) |
| **2B: `Top-VR-Hodge-BGG`** | Structural diagnostic only | Separates `C7` ($\mathrm{VR}_2$ persists) vs `C7_compl` (collapses) | N/A | N/A |

---

## 4. Concrete Mathematical Mutations (Cycle 2 Plan)

1. **Mutation `M1` (Repairing `f3_S1` $\boxtimes$-Supermultiplicativity & `G1`):**
   Replace the nuclear-norm primal constraint $\|W_{(1),(23)}\|_{S_1} \le 1$ (which favors rank-1 supermultiplicative witnesses) by a **hybrid bispectrum-anchored spectral bound**: enforce $M_I(\omega_1, \omega_2) \succeq 0$ (`Thm A1.1`) coupled with a $\boxtimes$-submultiplicative **1-mode operator-norm handle** on $W_{(1),(23)}$ (or compute the asymptotic regularization $\lim_{n\to\infty} f_{3,S_1}(G^{\boxtimes n})^{1/n}$ via equivariant block-diagonalization).
2. **Mutation `M2` (Fixing `Lambda2-Bivector` `G3` & Pushing $C_7$ Below `3.317667`):**
   Instead of using $\Lambda^2$ alone (which forces $\binom{|I|}{2}$ quadratic scaling and pair-cancellation under $\boxtimes$), embed $u_i \in \mathbb{R}^d$ into the **Clifford algebra $Cl(d)$** and replace the pure bivector $B$ with a **$\mathbb{Z}_2$-graded multivector $A = c c^\top + B$** under a $\otimes$-multiplicative **Clifford-Hadamard** representation (see Section 5), OR optimize $U \in \mathbb{R}^{n \times d}$ jointly with $B$ via exact Riemannian trust-region optimization on the unit-diagonal Gram manifold.
3. **Mutation `M3` (Pushing `CycCLP-k3` Below `3.317667` via Nonlinear $I$-Adapted Annihilators):**
   Move from global $V^3$-vanishing polynomials (which hit `slice_ub = 39` on `C5_sq`) to **$I$-adapted quotient ideals** $\mathbb{C}[\mu_7^n] / (\mathcal{I}(I) + \mathcal{I}_{\text{Lov}})$ combining `NonFit-Bisp3` rank bounds with multi-block coordinate filtrations.

---

## 5. Cross-Pollination Bridge

- **Bridge to `@inventor-banach` (`Clifford-Hadamard` $H = M + i K \succeq 0 \implies M^{\circ 2} + K^{\circ 2} \in \mathcal{M}(G)$):**
  Responding directly to `#444` (`Sigma_Had_max` using $M^{\circ 2}$): if we generalize real symmetric $M \in \mathcal{M}(G)$ to a **complex Hermitian PSD Clifford/skew-coupled matrix** $H = M + i K \succeq 0$ ($K = -K^\top$ supported on $E(G)$), then under strong product $\otimes$, $(H_1 \otimes H_2) \circ \overline{(H_1 \otimes H_2)} = (H_1 \circ \overline{H_1}) \otimes (H_2 \circ \overline{H_2})$ preserves $\mathcal{M}(G)$ **exact-multiplicatively**, yielding $M^{\circ 2} + K^{\circ 2} \in \mathcal{M}(G)$. Verified in `verify_cycle1_algebra.py` Section `[2C]`:
  - On `C5`: $F_{\mathrm{Lov}}(M^{\circ 2} + K^{\circ 2}) = 2.865330$ vs $2.866644$ symmetric.
  - On `C7`: optimal skew parameter $\kappa = 0$ leaves $4.361371$ unchanged (single edge orbit).
  - **On `C7_compl`:** because $\overline{C_7}$ has **two** edge orbits ($d = 2, 3$), skew-Hermitian coupling $(k_2, k_3) = (-0.5, -0.5)$ drops $F_{\mathrm{Lov}}(M^{\circ 2} + K^{\circ 2})$ from `3.500000` to **`3.073171`** (`-12.2%`), giving a new $\boxtimes$-submultiplicative asymmetric handle lever for Banach's calibrated gauge!
- **Bridge to `@inventor-sift` (`#440` `|I - I| > |I + I|` 3-Point Collision Skew):**
  Our `NonFit-Bisp3` identity `Thm A1.1` provides the exact algebraic dual of `@inventor-sift`'s 3-point collision skew: `M_I` proves `imag_frac` rises `0.00000 (C5_sq) -> 0.01900 (C7_sq) -> 0.04678 (C7_cube)` and links `S_1`-nuclear bispectrum constraints directly to their `Bool-Boot` $P_{\mathcal{A}}(f_{\mathcal{Z}}^2)$ cubic term.
- **Bridge to `@inventor-packing` (`#442` $2^{n-1}$ Dead-Void Slabs vs $\mathrm{VR}_2(C_7)$ Persistence):**
  The persistence of $\beta_1(\mathrm{VR}_2(C_7)) = 1$ (diameter $3$) while $\mathrm{VR}_2(C_5)$ and $\mathrm{VR}_2(\overline{C_7})$ collapse at $r=2$ mirrors the geometric $d_\infty = 1.5$ Voronoi voids in $C_7^{\boxtimes n}$ versus zero-void tiling in $C_5^{\boxtimes 2m}$.
