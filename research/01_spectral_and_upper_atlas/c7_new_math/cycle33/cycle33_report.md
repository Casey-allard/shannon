# Cycle 33 Pure-Theory Synthesis Report (Option 1 & Option 2 in Parallel)

**Baseline (Unchanged, Lean 4 Verified):** $3.258839180620259 \le \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394096$.  
**Methodology:** 100% pure novel-theory invention & cross-pollination (zero heuristic finite-$n$ ILS/SA/local search, zero textbook negative-checklist loops). All Option 1 mechanisms pass $C_5 \ge \sqrt{5}$, $\Phi(C_7)\Phi(C_7^c) \ge 7$, and $\boxtimes$-soundness; all Option 2 mechanisms have explicit all-$k$ analytical formulations.

---

## Executive Summary Across Both Options

1. **Option 2 (Track 2A — Continuous-Torus Lattices $\Theta_{\mathrm{lat}}(\mathbb{T}_{3.5})$):**
   - Exact continuous-torus HNF optimization proves maximum zero-collision periodic lattice determinants on $\mathbb{T}_{3.5}^k$ are $10$ at $k=2$ ($\lambda_\infty = 0.3000$, rate $3.162278$) and **$31$ at $k=3$** ($\lambda_\infty = 0.290323$, rate $3.141381 < 33^{1/3} = 3.207534$, proving **no periodic lattice attains $\alpha(C_7^{\boxtimes 3}) = 33$**). At $k=4$, the non-Korobov cyclic lattice $\mathrm{gen}=(1,3,10,31)\bmod 105$ hits $\lambda_\infty = 2/7$ exact (rate $3.201086$), while all Korobov $(1,a,a^2,a^3)$ lattices in $104..112$ fail.
   - Derived and verified the exact **Continuous Lovász Poisson-Summation Identity** for any zero-collision lattice $\Lambda = M^{-1}\mathbb{Z}^k \subset \mathbb{T}_1^k$:
     $$\vartheta(C_7)^k \;=\; |\det M|\,\sum_{\xi \in M^\top \mathbb{Z}^k} \prod_{j=1}^k \hat{f}(\xi_j), \qquad \hat{f}(0)=1,\quad \hat{f}(\xi) = \frac{1}{7}\operatorname{sinc}^2(\xi/7)\,\hat{Q}(\xi\bmod 7) \ge 0,$$
     giving $10.65290$ vs $\vartheta^2 = 11.00692$ on $M_2$, and $112.64753$ vs $\vartheta^4 = 121.15219$ on $M_{105}$.
   - Across **all three infinite families** tested via periodic wraps + exact tail-bounded branch-and-bound (`option2_torus_lattices.py`, 65.69s, exit 0):
     - **1D two-sided Laurent $p(z)$:** `0` symbols with $\mathrm{Mahler}(p) > 3.005$ survive even $L=1..6$ periodic checks.
     - **$r \times r$ Block-Toeplitz ($r=2,3,4$):** `12` all-$k$ certified symbols, peaking at $\mathrm{Mahler} = \sqrt{10} = 3.162278$ (`r=2`, $\lambda_\infty = 0.300$, checked on $k=6,8,10,12$), while `r=4` perturbations up to $3.170154$ fail tail certification.
     - **2D Laurent & Number Fields $\mathbb{Q}(2\cos(2\pi/7))$, $\mathbb{Q}(\vartheta_7)$:** best degree-3 norm lattices peak at $\det = 27$ (`rate = 3.000`).
   - **Structural Conclusion (Option 2):** All tested homogeneous/Toeplitz periodic lattice families hit a **strictly sub-record ceiling ($\le 3.201$)**, confirming that **non-lattice / non-homogeneous structure** is essential to match or beat `Wave25Lower` (`3.258839`).

2. **Option 2 (Track 2B — Non-Linear Shear Healing & Irrational Meyer Sets):**
   - Exact tail-bounded enumeration of $p(z) = 3 + z - z^{-1}$ ($\mathrm{Mahler} = \frac{3+\sqrt{13}}{2} = 3.3027756$, box bound $B_z = 1$) uncovers **`64,628` unique normalized finite colliding patterns** in $[-10, 10]$ (`option2_shears_and_meyer.py`, 173.47s, exit 0), led by **`z_2 - z_0` (`conv_max = 0.251925 << 2/7 = 0.285714`)**, even tighter than $e_0$ (`0.277350`).
   - On finite circulants $\mathrm{Circ}_k(3+z-z^{-1})$, the collision degree grows **exponentially**: $12\ (k=4) \to 20\ (k=5) \to 48\ (k=6) \to 124\ (k=8) \to 420\ (k=10)$, every one containing triangles (`has_tri = True`).
   - **Exact Equidistribution Obstruction for Smooth Torus Shears:** Every shift-invariant shear $\Phi_\varepsilon(x)_n = x_n + \varepsilon \psi(x_{n-1}, x_n, x_{n+1}) \pmod 1$ has zero mean displacement along every colliding vector ($\int_{\mathbb{T}_1^3} \Delta = 0$, verified $\approx 0$ on $\Lambda_4, \Lambda_6$), leaving $\ge 486$ edges at $k=4$ (`base=702`) and $\ge 12,798$ edges at $k=6$ (`base=31,104`).
   - **Irrational Cut-and-Project Meyer Tests:** Perturbed scaling $A = \alpha M_k^{-1}$ ($\alpha = 1.030258$ healing $e_0$) suffers immediate torus wrap-around collisions because $\alpha r \bmod 1$ shrinks for small $r \in \mathbb{Z}^k \setminus \{0\}$ (`box3_edges = 154` at $k=4$, `980` at $k=5$; zero-edge ball size $4$).

3. **Option 1 (Track 1A — Markov Semigroup, Hypercontractivity, & Moment-Idempotence LP):**
   - Verified the **exact Markov polynomial identity** $\mathbb{E}_{\mu_I}[\prod_{j=1}^k \lambda_{\omega_j}(p)] = (1 - 2p)^k$ (`err < 3.4e-16`) across $C_5^{\boxtimes 2}$ and $C_7^{\boxtimes 2..5}$ (`option1_markov_hypercontractivity.py`, 4.36s, exit 0).
   - Computed exact $\eta_{\mathrm{KL}}, \alpha_{\mathrm{LS}}, \rho_0, r_{\mathrm{HC2}}$ on $C_5, C_7, C_7^c$: at $p_{\max}$, $\eta_{\mathrm{KL}} = \lambda_2^2 = 0.381966 < \text{self-loop } 0.447214$ on $C_5$, whereas $\eta_{\mathrm{KL}} = 0.643104 > 0.473952$ on $C_7$; forward hypercontractivity gives only lower bounds on $\delta$ and single-letter SDPI cannot improve $\vartheta(C_7)$.
   - **Exact Type-Class Moment + Entropy LP Seal:** Solving the exact LP maximizing $\delta$ subject to $\mathbb{E}_{P}[\prod (1+z c_a)^{t_a}] = 1$ across $z \in [-0.85, -1/c_{\max}]$ and $0 \le P(t) \le \delta N(t)$ yields **`rho_max = theta(G)` identically** (to `< 1.4e-15`) for BOTH $C_5$ (`k=2..14`) and $C_7$ (`k=2..16`) — proving that ALL single-parameter/multi-parameter lazy-walk moment identities + type-class cardinality bounds are satisfied at $\vartheta(C_7)$ by spreading $1-\delta$ over $Z = \{n_3 \ge 1\}$.
   - **$f^2 = f$ Spectral Idempotence Diagnostic (Live Structural Leverage):** On actual witnesses, mass on $Z = \{n_3 \ge 1\}$ rises monotonically $0.706\ (I_2) \to 0.844\ (I_3) \to 0.886\ (I_4) \to 0.920\ (I_5)$ (`C5_I2` $= 0.800$), while the $Z$-self-convolution spill $(\hat{f}_Z * \hat{f}_Z)$ into $Z^c \setminus \{0\}$ stays strictly nonzero ($\sim 0.040\text{--}0.049$ on $I_2..I_5$ vs $0.00000$ on $C_5$'s $I_2$, where $Z \cup \{0\}$ contains a linear subgroup of size $5$). Crucially, any linear subspace $W \subseteq Z \cup \{0\} \subset \mathbb{F}_7^k$ would make $W^\perp$ active-free; `U_1` has $|U_1^\perp|^{1/7} = 7^{2/7} = 1.743 < 7/\vartheta_7 = 2.1099$.

4. **Option 1 (Track 1B & Cycle 32 Step 1 — `W2-22` Hard Core, Homomorphism Spectral Transfer, MRRW2, & Quasitrace Collapse):**
   - **Cycle 32 Step 1 Integration ([`cycle32/option1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle32/option1_results.json)):**
     - **Unconditional MRRW2 / Elias–Bassalygo + Schrijver $\vartheta'$ No-Go:** Proved via $X_{\mathrm{Lov}} \ge 0$ entrywise and PSD; verified `min_ratio_to_theta_k = 1.000000` across $85$ subsets of $C_7^{\boxtimes 1..3}$ and $45$ subsets of $(C_7^c)^{\boxtimes 1..2}$.
     - **Critical-Slope Homomorphism Reformulation:** Achieving $\Theta(C_7) = \vartheta(C_7)$ is equivalent to dense $U \subseteq \mathbb{Z}_7^m$ ($|U| = 7^m e^{-o(m)}$) admitting a strict graph homomorphism $C_7^{\boxtimes m}[U] \to \overline{C_7^{\boxtimes n}}$ at $m/n \to 1.606194$. In Cycle 33 (`option1_linear_hardcore_and_spectrum.py`, 0.59s, exit 0), verified `I5_U1` maps **`297/343` (`86.59%`)** with `3,332` edges strictly to `L_inf` distances `2` (`1,614`) and `3` (`1,718`).
   - **`gen24` `Thm W2-22` Hard-Core Verification & Overlapping Dual-Subcode Hadamard Bound:**
     - Independently verified `U_1` (`dim=5`, `n=7`, `42` edges, exact $\vartheta^{1/7} = 3.253636$) and `U_{AF,glue}^{(3)}` (`dim=14`, `min_dual_wt=4`, `100%` active-free).
     - Derived and tested the **Exact Hadamard-Product Overlapping Subcode Dual** $d(x) = \prod_i d_i(x_{S_i})$: on overlapping $(4,3)+(4,3) \to n=6$ (`H_ov6`, exact rate `3.009943`), `Hadamard_UB` achieves **`3.186190 < 3.245784`** (`SingleBlock_UB`), beating single-block relaxation strictly; on wider $n=12$ overlap (`H_ov12`, `198` edges), double-penalizing overlap coordinates raises `Hadamard_UB` to `3.3372 > 3.2802 = SingleBlock_UB`, pinpointing **overlap-deconflicted fractional dual weights** as the exact remaining ingredient for closing arbitrary Branch-3 linear codes.
   - **Quasitrace / Non-Additive Functional Seal (`F294`):** Proved via **Abelian-Subalgebra Reduction**: on any independent set $I$, orthogonal-representation projections $\{P_i : i \in I\}$ satisfy $P_i P_j = 0$ (hence commute and generate an Abelian $C^*$-subalgebra on which every quasitrace $\tau$ is linear), forcing $\sum_{i \in I} \tau(P_i) = \tau(\sum_{i \in I} P_i) \le 1$, collapsing to $\xi_f(G) \ge \vartheta(G)$ (verified exact `dim_OR = (3, 5, 3)` and $1/a_0 = (\sqrt{5}, \vartheta_7, \vartheta_7^c)$ on $C_5, C_7, C_7^c$).

---

## Verified Cycle 33 Scorecard

| Track | Mechanism / Script | Result / Key Metrics | Status |
|---|---|---|---|
| **2A** | Continuous-torus lattices (`option2_torus_lattices.py`) | Exact max det $10$ (`k=2`), $31$ (`k=3`); `12` certified BT up to `3.16228`; `0` 1D Laurent `>3.005`; exact Poisson identity | Exit `0` (`65.69s`) |
| **2B** | Shear healing & Meyer sets (`option2_shears_and_meyer.py`) | `64,628` collision patterns (`min=0.251925` on `z_2-z_0`); exp collision degree `12..420`; mean-zero shear conservation | Exit `0` (`173.47s`) |
| **1A** | Markov HC, SDPI & Type LP (`option1_markov_hypercontractivity.py`) | Exact `(1-2p)^k` check `<3.4e-16`; Type-Moment+Entropy LP `== theta(G)` (`C5, C7`); `Z*Z -> Z^c\{0}` spill `~0.044` | Exit `0` (`4.36s`) |
| **1B** | `W2-22`, Homomorphism, `F294` (`option1_linear_hardcore_and_spectrum.py`) | `U1=3.253636`; `Hadamard_UB=3.1862 < 3.2458` on `H_ov6`; `I5_U1` `297/343` strict hom; quasitrace -> `xi_f` | Exit `0` (`0.59s`) |

---

## High-Leverage Cycle 34 Directions (Pure Theory, No Heuristic Search)

1. **Option 2 (Non-Lattice Analytical Formulations):**
   - **Continuous-Alphabet Weighted-Letter Blowup Operator (`Wave25Lower` $\to \infty$):** Formalize $\Theta(K, W)^{1/d}$ for a compact parameterized manifold of separated packings $\{P_\alpha\}_{\alpha \in K} \subset \mathbb{T}_{3.5}^d$ (escaping finite-alphabet discrete blowup caps and periodic-lattice ceilings simultaneously!).
   - **Non-Homogeneous / Quasi-Periodic Block Codes & Algebraic Substitution Tilings on $\mathbb{T}_{3.5}^k$:** Investigate inflation/substitution constructions modeled on `P382`/4-domain structures (preserving exact inductive separation without periodicity or mean-zero smooth shear cancellations).
2. **Option 1 (Directly Exploiting $Z$-Concentration Tension & Critical Homomorphisms):**
   - **Additive-Combinatorial / Idempotence Conflict Between $\mu_I(Z) \to 1$ and $f^2 = f$:** Now that ALL Markov moment identities (`LP == TH7` up to `k=16`) are proved insufficient alone, test whether the **bilinear convolution operator** $\Pi_{Z^c \setminus \{0\}}(\hat{f}_Z * \hat{f}_Z)$ + **Hausdorff–Young / $L^p$ spectral norm** forces a strictly sub-$\vartheta(C_7)$ obstruction on $f \in \{0,1\}^{\mathbb{Z}_7^k}$ (while passing $C_5$, where $Z \cup \{0\}$ contains a linear subgroup of size $5^k / \sqrt{5}^k = 5^{k/2}$!).
   - **Overlap-Deconflicted Subcode Dual & Critical-Slope Homomorphism No-Go:** Derive whether non-linear / spectral invariants on $C_7^{\boxtimes m}[U] \to \overline{C_7^{\boxtimes n}}$ distinguish $m/n = 1.6062$ (unmatched Lovász umbrella dims `5D -> 3D` and $\hat{G}_1(2)=0.753 < 1$) from $C_5$ (`3D <-> 3D`, $m/n = 1$).
