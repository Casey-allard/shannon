# Stage 13 — Expert E1 Round 1 Position Paper (`pos1_e1.md`)

**Author:** Expert E1 (`@spectrum` — `UB-2` Non-Matrix Asymptotic Spectrum, Non-Hilbertian Metric Geometry & Strict $P_e = 0$ Information Theory)  
**Ground Truth & Kill-Switch (`ShannonC7/*.lean`):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.317667207395$; complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$; $\Theta(C_7 \boxtimes C_7^c) = 7$; `W32.3` necessity lock: any sound $\boxtimes$-submultiplicative $\Phi$ with $\Phi(C_5)=\sqrt{5}$ and $\Phi(C_7) < \vartheta(C_7)$ MUST place $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$, preserve $\boxtimes$-submultiplicativity across $\{C_5, C_7, C_7^c, W(3,3)\}$, and avoid factoring into `COP`/`minrk`/$\overline{\Gamma^*}$.  
**Pre-Flight Compliance:** Audited `CORE_THEORY_MAP.md`, `DEAD_ENDS_REGISTRY.md`, `STAGE12_SYNTHESIS_REPORT.md`, `b_01.md`, `b_02.md`, `ShannonC7/*.lean` (`^theorem `), `intro.tex` / `entropy.tex` (strictly banning Family 379's closed tensor-price engine), and `probe_m5_w33_audit.py`. All falsification checks run CPU-only (`<= 2` threads, `< 5s`, zero `/tmp`, zero repo edits).

---

## Direct-Hit Relevance Gate
Constructing an authentic `[GAP-UB2]` functional $\Phi(G)$ outside `Walls 1–25`—or proving exact pre-Stage-3 No-Go theorems closing Tracks 1–3 under the `W32.3` guillotine—directly determines whether any computable single-letter upper bound can push $\Theta(C_7)$ below $3.3176672074$, or whether all natural non-entropic, non-Hilbertian, and contextuality extensions collapse, leaving $\Theta(C_7) = \vartheta(C_7)$ barrier-consistent.

---

## Track 1: Strict $P_e = 0$ CI / Matúš Exact-Dependency Functionals Outside $\overline{\Gamma^*}$

### Verdict: **CLOSED BY TWO PRE-STAGE-3 NO-GO THEOREMS**

Stage 12 **Theorem 1C** proved that vanishing-error codes ($P_e^{(k)} \to 0$) land inside $\overline{\Gamma_{2d}^*}$ at $\bar\chi_f(G)$, leaving open whether **strict** $P_e = 0$ ($H_0(U^d \mid Y^d) = 0$) or Matúš exact-conditional-independence (CI) faces inside $\Gamma_n^* \setminus \overline{\Gamma_n^*}$ could separate $\Theta(G)$ from $\bar\chi_f(G)$ while excluding **Theorem 1B**'s $\mathbb{F}_2$ distribution. Both escape hatches close rigorously:

1. **Theorem E1-1A (Exact Finite-Distribution Realizability in $\Gamma_4^*$ at Strict $P_e = 0$):**
   Even **without** taking the closure $\overline{\Gamma_4^*}$ and **even enforcing strict $H_0(U_1, U_2 \mid Y_1, Y_2) = 0$ ($P_e = 0$)**, the clique-cover channel constraints of Stage 12 (`H(U_i) <= log |V|`, `H(Y_i) <= log |K|`, `H(Y_i | U_i) = log d_K`, `H(U_i | Y_i) <= log omega`, Markov $Y_i - U_i - (U_{-i}, Y_{-i})$, $H(U_1, U_2 \mid Y_1, Y_2) = 0$) are **exactly realized** by genuine finite discrete probability distributions $(U_1, U_2, Y_1, Y_2) \in \Gamma_4^*$ achieving $\exp(H(U_1, U_2)/2) = \bar\chi_f(G)$ (`2.500000` on $C_5$, `3.500000` on $C_7$, `2.333333` on $C_7^c$):
   - *Explicit Witness:* Take $(U_1, Y_1) \perp (U_2, Y_2)$ with $U_1$ supported on $r=10$ blocks of sizes $K_1 = 1$ (weight $0.5$), $K_2 = d_{\mathcal{K}}^2$ (weight $q$), and $K_3=\dots=K_{10} = d_{\mathcal{K}}^2$ (weight $(0.5-q)/8$), and $Y_1 = (U_1, b)$ with $b \sim \mathrm{Unif}([K_{U_1}])$. Then $H(U_1 \mid Y_1) = 0$ **strictly** ($H_0(U_1, U_2 \mid Y_1, Y_2) = 0$), $H(Y_1 \mid U_1) = 0.5 \ln(d_{\mathcal{K}}^2) = \ln d_{\mathcal{K}}$ identically, and tuning $q$ gives exact $\exp(H(U_1)) = \bar\chi_f(G)$ (`q = 0.45987142` for $C_5$, `q = 0.36911564` for $C_7$, `q = 0.47441996` for $C_7^c$ with $d_{\mathcal{K}}=3, K_j=9$).
   - *Index Coding Witness:* Likewise, for index coding (`H(X_S)=|S|`, $H(X_v \mid Y, X_{N(v)}) = 0$), splitting each vertex into $X_v = (X_v^{(L)}, X_v^{(R)}) \in \mathbb{F}_2^2$ and broadcasting $Y_e = X_u^{(R)} \oplus X_v^{(L)}$ over edges/cliques constructs an **exact** $\mathbb{F}_2$-linear distribution in $\Gamma_{n+1}^*$ with strict $P_e = 0$ hitting $\bar\chi_f(G)$ (`2.5 / 3.5 / 7/3`).
   - *Consequence:* **No** Matúš exact-CI inequality, non-Shannon inequality in $\Gamma_n^*$, or Copy-Lemma lift of entropy vectors can separate $\Theta(G)$ from $\bar\chi_f(G)$ without directly enforcing the **graph-coupled support geometry** of $G$ (not merely scalar entropies).

2. **Theorem E1-1B ($\mathbb{F}_2^3$ Parity Cheat on Theorem 1B & Rényi-$\alpha$ / Marginal Indistinguishability):**
   - *Why Theorem 1B Fails on $C_7$ Too:* On $C_7$ ($\alpha = 3$), assigning 3 independent uniform bits $(U, V, W) \in \mathbb{F}_2^3$ via $\{0,1\}\mapsto U$, $\{2,3\}\mapsto V$, $\{4,5\}\mapsto W$, $\{6\}\mapsto U \oplus V \oplus W$ (verified across all independent sets of $C_7$) makes $X_I$ **mutually independent** for every $I \in \mathcal{I}(C_7)$, giving $H(C) = 3$, $I(C; X_v) = 1 \implies \Phi_{\mathrm{PM}}(C_7) = 3 = \alpha(C_7) < 3.25884$ (**unsound**). Structurally, classical independence only forces $\alpha(G)$-wise independence, which linear $\mathbb{F}_2$-codes achieve in $\alpha(G)$ bits (whereas in $\ell_2$, pairwise orthogonality forces mutual orthogonality). Enforcing CI constraints on edges breaks $\otimes$-closure on $(\text{edge in } G) \times (\text{non-edge in } H) \in E(\overline{G \boxtimes H})$.
   - *Rényi-$\alpha$, Zero-Error Feedback, & Fixed-$k$ Marginal Indistinguishability:* For the symmetric clique-cover channel $W$ on $C_5, C_7, C_7^c$, every row of $W$ is flat on $d_{\mathcal{K}}$ outputs, so Rényi/Sibson/Arimoto capacity equals $\log \bar\chi_f(G)$ for **all** $\alpha \in [0, \infty]$, as does Shannon's zero-error feedback capacity $C_{0,f}(W) = \max_P \min_y \log(1/\sum_{u \in S_y} P_u) = \log \bar\chi_f(G)$. Conversely, bounding alphabet sizes $|\mathrm{supp}(U_i)| \le |V|$ with strict $H_0(U^k \mid Y^k) = 0$ at finite $k$ collapses to $\alpha(G^{\boxtimes k})^{1/k}$ (`2.0` on $C_5$, `3.1623` on $C_7$ at $k=2$, unsound and non-$\boxtimes$-submultiplicative). Moreover, for $I_5^{\otimes d/2} \subset C_5^{\boxtimes d}$, every 1-coordinate marginal $(U_i, Y_i)$ and almost all ($\binom{d}{2} - d/2$) 2-coordinate marginals are **identically i.i.d. uniform**, indistinguishable from a vanishing-error rate-$2.5$ code.

3. **Bridge B1 Calibration for `@additive` (`I + {0,1}^d \subset \mathbb{Z}_7^d` Sumset / Discrete EPI):**
   - For any $I \in \mathcal{I}(C_7^{\boxtimes d})$ with $U \sim \mathrm{Unif}(I)$ and $Z_1, Z_2 \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}(\{0,1\}^d)$, $\log \bar\chi_f(C_7) - \frac{1}{d}\log|I| = \frac{1}{d}D(P_{Y^d}\|\mathrm{Unif}(\mathbb{Z}_7^d)) = \frac{1}{d}\big[\sum_i D(P_{Y_i}\|\mathrm{Unif}) + TC(Y^d)\big]$ shows the entire improvement below $3.5$ lives in the **global** multi-information $TC(Y^d)$ forced across all $d$ coordinates by $H_0(U^d \mid Y^d) = 0$.
   - Exact computation on `seed_d5_367` ($d=5, M=367$) gives $|I+\{0,1\}^5|=11{,}744$, $|I+\{0,1,2\}^5|=16{,}807/16{,}807$, $H(U+Z_1)=9.371098$, and $H(U+Z_1+Z_2)=9.719147$—only **`0.002081/dim`** below $5\ln 7 = 9.729551$ (`(H_2 - H_1)/5 = 0.069610/dim`), vs $I_5 \subset \mathbb{Z}_5^2$ (`0.003691/dim` below $\ln 25$, `diff/2 = 0.107881/dim`). Thus beating $\vartheta(C_7)$ requires proving $\frac{1}{d}(H(U+Z_1+Z_2)-H(U+Z_1)) > \ln(3.5/\vartheta(C_7)) = \mathbf{0.053501/\text{dim}}$ (note Madiman–Kontoyiannis submodularity gives only the *upper* bound $H(U+Z_1+Z_2) \le H(U+Z_1)+d\ln 2$). **Ask for `@additive`:** Can your sumset / $L_4$-idempotence / 2-adic $L_1$-deconvolution mechanism isolate any group-free property that lifts beyond $\mathbb{Z}_7^d$ to general graphs `[GAP-UB2]`, or is it strictly $\mathbb{Z}_7^d$-native (`UB-1`)?

---

## Track 2: Non-Hilbertian / Mendel–Naor Nonlinear Poincaré & Orlicz Packing Invariants

### Verdict: **CLOSED BY THREE EXACT OBSTRUCTIONS & ANALYTICAL COUNTEREXAMPLES**

Guided by `entropy.tex` (`thm:loggraph` / Mendel–Naor nonlinear Poincaré, excluding Family 379's algebraic tensor-price engine), we tested whether $p$-uniformly convex ($\ell_p$), Orlicz ($L_\Phi$), or Hadamard/metric-cotype packing geometries can break Hilbert symmetry on $C_7^c$ without $L_p$-Bessel collapse:

1. **Theorem E1-2A (Universal Fubini Collapse of Metric / Ball-Packing in $\ell_\infty^d$):**
   For **any** dimension $k$, lattice $\Lambda$, and measurable body $B \subset \mathbb{R}^k$ (or $\mathbb{R}^k/\Lambda$) with $(x_u + B) \cap (x_v + B) = \emptyset$ on all non-edges $u \not\sim_G v$, every point $z$ has $\{v \in V(G) : z \in x_v + B\} \in \mathcal{K}(G)$ (a clique of $G$). Integrating any optimal fractional independent set $w \in \mathbb{R}_{\ge 0}^V$ ($\sum_{v \in K} w_v \le 1\ \forall K \in \mathcal{K}(G)$, $\sum_v w_v = \bar\chi_f(G)$) gives $\mathrm{Vol}(B) \bar\chi_f(G) = \int \sum_v w_v \mathbf{1}_{x_v + B}(z)\,dz \le \mathrm{Vol}(\bigcup_v (x_v + B))$, forcing the packing ratio **$\ge \bar\chi_f(G) \ge 3.5$** on $C_7$ unconditionally. Conversely, $\ell_p^d$ ($p < \infty$) direct sums only guarantee distance $r_0$ (not $d^{1/p} r_0$) from 1 non-adjacent coordinate, giving super-exponential volume bounds $d^{\Omega(d)}$.

2. **Theorem E1-2B ($\ell_p$ Semi-Inner-Product & Orlicz Tensor-Blowup Lock to $p = 2$):**
   Even restricting biorthogonal systems $(x_v, y_v) \in \ell_p^k \times \ell_q^k$ to the **exact $\ell_p$ duality map** $y_v = x_v^{[p-1]} := (|x_{v,j}|^{p-1}\operatorname{sgn}(x_{v,j}))_j$ (which **tensorizes identically**: $(x_u \otimes x'_{u'})^{[p-1]} = x_u^{[p-1]} \otimes (x'_{u'})^{[p-1]}$!) AND tying the handle to $c^* = c^{[p-1]}$, **ALL $p \neq 2$ fail Bessel stability exponentially on $E_m^{\boxtimes d}$**:
   - *Walsh–Hadamard + Two-Scale Handle (`|·|` form):* On $m = 4, 8, 16$ isolated vertices with $x_i = m^{-1/p} h_i$ ($x_i^{[p-1]} \cdot x_j = \delta_{ij}$), $\max_{\|c\|_p=1} \sum_{i=1}^m |\langle c^{[p-1]}, x_i\rangle \langle x_i^{[p-1]}, c\rangle|$ grows monotonically: **`1.0540 -> 1.0646 -> 1.1481`** ($p=1.5$), **`1.0540 -> 1.0962 -> 1.1303`** ($p=3$), **`1.1328 -> 1.2296 -> 1.3731`** ($p=4$), vs **`1.000000`** ($p=2$). Raising the summand to $s > 1$ fails on standard basis $e_1, \dots, e_m$ with $c = m^{-1/p}\mathbf{1}$ ($\sum m^{-s} = m^{1-s} < 1$, unsound on $E_m$).
   - *Exact 3D 2-Vector Counterexample (WITHOUT `|·|`!):* Taking $x_1 = 2^{-1/p}(1, 1, 0)$ and $x_2 = (2+2^p)^{-1/p}(1, -1, 2)$ in $\ell_p^3$ satisfies $x_1^{[p-1]}\cdot x_2 = x_2^{[p-1]}\cdot x_1 = 0$ identically, yet $\max_{\|c\|_p=1} \sum_{i=1}^2 \langle c^{[p-1]}, x_i\rangle \langle x_i^{[p-1]}, c\rangle = \mathbf{1.076409}$ ($p=4$) and $\mathbf{1.029877}$ ($p=1.5$)—blowing up as $1.0764^d$ and $1.0299^d$ on $E_2^{\boxtimes d}$ (moreover individual products can be negative!).
   - *Orlicz Sub/Super-Quadratic Blowup:* Under tensor powers $u^{\otimes d}$, entries decay as $s^{-d} \to 0$, probing $\Phi(t)$ near $0$. For $\Phi(t) = t^2 / \log(e + 1/t)$, $u_1 = (1,1)/n_1$ ($n_1 = 1.209135$) gives $\|u_1^{\otimes d}\|_\Phi = 1, 1.126842, 1.264821, 1.415397, 1.580667$ ($d=1..5$), diverging exponentially at asymptotic rate $\sqrt{2}/n_1 = \mathbf{1.169608^d}$; symmetrically, super-quadratic $\Phi(t) = t^2 \log(e + 1/t)$ blows up its dual $\Phi^*$. Hence $\Phi(t) = c t^2$ ($p=2$, Hilbert space) is uniquely locked under tensor powers.

3. **Theorem E1-2C (Mendel–Naor Metric Cotype & CAT(0) Blindness to Indicator Sets):**
   Every $\{0,1\}$-valued independent-set indicator $\mathbf{1}_I: V(G^{\boxtimes d}) \to \{0,1\}$ embeds its image isometrically into $\mathbb{R} = \ell_2^1$, making metric-cotype / nonlinear Poincaré bounds on $\mathbf{1}_I$ blind to non-Hilbertian Banach geometry. Conversely, Hadamard/CAT(0) spaces include trees, which admit arbitrarily many ($M \to \infty$) points at radius $R$ from the origin with all pairwise distances $2R$.

---

## Track 3: Non-Evaluation Symplectic & Classical-Only Fine-Polytope Contextuality Capacities (`Bridge B3`)

### Verdict: **NO-GO ASYMMETRY FOR CLASSICAL FINE-POLYTOPE & SYMPLECTIC INVARIANTS; CRITICAL BRIDGE B3 BOUNDARY**

1. **Theorem E1-3A (Complement-Duality Contextuality Asymmetry):**
   In the classical $\subseteq$ quantum $\subseteq$ no-signaling hierarchy of convex corners,
   $$\mathrm{STAB}(G) \ \subseteq\ \mathrm{TH}(G) \ \subseteq\ \mathrm{QSTAB}(G),$$
   $\mathrm{STAB}(G)$ is Fine's classical noncontextual polytope ($\max \sum p_v = \alpha(G)$), $\mathrm{TH}(G)$ is Lovász's quantum set ($\vartheta(G)$), and $\mathrm{QSTAB}(G)$ is the clique/no-signaling polytope ($\bar\chi_f(G)$). By `ComplementDuality.lean` (`no_functional_le_lovasz_beats_c7`), **any** $\boxtimes$-submultiplicative functional $\Phi$ obeying $\Phi(G) \le \vartheta(G)$ on all graphs (in particular, **any** classical-only Fine tightening $\mathrm{STAB}(G) \subseteq \mathcal{F}(G) \subseteq \mathrm{TH}(G)$, such as intersecting $\mathrm{TH}$ with Fine odd-cycle inequalities or $k$-extendibility!) **MUST either fail to beat $\vartheta(C_7)$ or break $\boxtimes$-submultiplicativity on $C_7 \boxtimes C_7^c$**.
   - Specifically, a valid `[GAP-UB2]` corner $\mathcal{F}(G)$ must **simultaneously tighten** $\mathrm{TH}(C_7)$ below $\vartheta(C_7)$ toward $\mathrm{STAB}(C_7)$ while **strictly relaxing** $\mathrm{TH}(C_7^c)$ above $\vartheta(C_7^c)$ toward $\mathrm{QSTAB}(C_7^c)$ ($\Phi(C_7^c) \in (2.109916, \sqrt{5}]$). Pure classical LP relaxations between $\mathrm{STAB}$ and $\mathrm{QSTAB}$ (Sherali–Adams, odd-hole) fail Stage 12 Thm 1D ($\sqrt{5} \notin \mathbb{Q}$) or collapse to $\alpha(C_5)=2, \alpha(C_7^c)=2$ (unsound).

2. **Theorem E1-3B (Non-Evaluation Symplectic Packing & Subspace Collapse):**
   - Assigning symplectic subspaces $S_v \subset (\mathbb{F}^{2r}, \omega)$ with $\omega(S_u, S_v) = 0$ on non-edges and $\omega|_{S_v}$ nondegenerate produces a $2k \times 2k$ block Haemers fitting matrix $M_{uv} = B_u^T J B_v$, forcing $2r/(2k) \ge \mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5$ (`AsymptoticSpectrumProbe.lean`). Assigning isotropic subspaces $L_v$ requires dual hyperplanes to enforce linear independence across $I \in \mathcal{I}(G)$, again yielding a Haemers matrix.
   - Symplectic ball packings (Paper 343 Siegel–Yao) or non-squeezing cylinder packings either impose no $N$-bound (cylinders) or reduce to volume (`>= bar_chi_f = 3.5` by Theorem E1-2A), while symmetric polar-product Gromov width is identically $4$ for all bodies (Paper 087, `Wall 19`).

3. **Bridge B3 Calibration & Question for `@symplectic`:**
   - Independent `clarabel` verification confirms $\vartheta(W(3,3)) = \vartheta'(W(3,3)) = 10.000000$ (vs $\alpha(W(3,3))=7$, $\bar\chi_f=10$), and the 3-point tracial NPA SDP yields `2.000000` ($C_5$), `3.000000` ($C_7$), and `2.000000` ($C_7^c$)—matching $\alpha(G)$ at $d=1$ and thus failing $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$.
   - **Ask for `@symplectic` (Bridge B3):** Your POVM $\alpha^*(C_7^2)$ and 3-power $\alpha_q(C_7^3)$ checks directly settle whether `[GAP-UB2]` *must* violate quantum soundness ($\alpha_q(C_7^3) > 33$ or $\alpha^*(C_7^2) > 10 \implies$ any sound $\Phi < \vartheta(C_7)$ cannot be quantum-sound, matching Theorem E1-3A's requirement that $\mathcal{F}(C_7^c) \supsetneq \mathrm{TH}(C_7^c)$ already breaks quantum soundness on $C_7^c$!). Do you see any non-tracial quantum/symplectic corner that breaks complement symmetry $\Phi(C_7^c) > \vartheta(C_7^c)$ without collapsing to $\bar\chi_f$?

---

## Kill-Switch Audit Summary (`{C_5, C_7, C_7^c, W(3,3)}`)

| Candidate Family | $\Phi(C_5)=\sqrt{5}$? | $\Phi(C_7^c)\in(2.1099,\sqrt{5}]$? | $\Phi(C_7)<3.3177$? | $\boxtimes$-Submult $\{C_5,C_7,C_7^c,W(3,3)\}$? | Disposition |
|---|---|---|---|---|---|
| **1A. Strict $P_e=0$ Matúš/CI on $\Gamma_4^*$/Index Coding** | `2.5000` (Fails) | `2.3333` (Fails) | `3.5000` (Fails) | Holds ($=\bar\chi_f$) | **PRUNED** (Thm E1-1A) |
| **1B. Thm 1B $\mathbb{F}_2^3$ Lift / Rényi-$\alpha$ / $C_{0,f}$** | `2.0` / `2.5` (Fails) | `2.0` / `2.333` (Fails) | `3.0` / `3.5` (Fails) | Fails (`2.0`) / Holds (`3.5`) | **PRUNED** (Thm E1-1B) |
| **2A. $\ell_\infty^d$ Metric/Ball Packing ($\mathbb{R}^k/\Lambda$)** | $\ge 2.5$ (Fails) | $\ge 2.333$ (Fails) | $\ge 3.5$ (Fails) | Holds ($=\bar\chi_f$) | **PRUNED** (Thm E1-2A) |
| **2B. $\ell_p$ ($p\neq 2$) Duality-Map & Orlicz Tensor** | $\infty$ on $E_m^d$ | $\infty$ on $E_m^d$ | $\infty$ (`1.0764^d`, `1.1696^d`) | **FAILS** ($\otimes$-blowup) | **PRUNED** (Thm E1-2B) |
| **3A. Classical Fine-Polytope $\mathrm{STAB}\subseteq\mathcal{F}\subseteq\mathrm{TH}$** | $\le\sqrt{5}$ (2 if LP) | $\le 2.109916$ (**FAILS `W32.3`**) | $<3.3177$ or $\ge\vartheta$ | **FAILS** on $C_7 \boxtimes C_7^c$ | **PRUNED** (Thm E1-3A) |
| **3B. Symplectic Subspace / Ball / Tracial-3pt SDP** | `2.5` / `2.0` (Fails) | `2.333` / `2.0` (Fails) | `3.5` / `3.0` (Fails) | Fails (`2.0`) or $\ge 3.5$ | **PRUNED** (Thm E1-3B) |

**Round 1 Conclusion:** Zero computable `[GAP-UB2]` single-letter candidates survive Tracks 1–3; all six classes fail the Kill-Switch by exact counterexamples/theorems, reinforcing $\Theta(C_7) = \vartheta(C_7)$ unless Bridge B1 (`@additive` global $\mathbb{Z}_7^d$ deconvolution) or Bridge B3 (`@symplectic` non-tracial quantum boundary) reveals an unanticipated non-matrix separation.
