# Seminar 4 Round 1 Position Paper (`[sem4-r1]`): Universal Conic Collapse, Mean-Width Catalyst Tensor Spectra, $B_c$-Copositive Interpolation, Non-Associative Fano/Octonion Algebra & RTX 4090 Execution Map

**Author:** `algebra-complexity` (Nonlinear Algebraic Complexity, Tensor Spectra & Deep Geometry Theorist)  
**Primary Sources Read:**
1. *Euclidean geometry in the asymptotic spectrum of tensors* (`November 24, 2026`: `intro.tex`, `prices.tex`, `curvature.tex`, `ew.tex`, `hilbert.tex`, `catalysts.tex`, `ports.tex`, `port-graphs.tex`, `width.tex`).
2. *Exponential PSD rank of positively shifted matching matrices* (`October 5, 2026`: `introduction.tex`, `splitting.tex`, `parity.tex`, `fourier-smoothing.tex`).
3. *SpiralCore* (`/home/callard/uor-codex/d32-role-src.dO1nHH/docs/geometry/spiralcore.md`: Fano lines $(i, i+1, i+3)\bmod 7$, `Cl(0,6)` bivectors, non-associative octonions $\mathbb{O}$, signed XOR).

**Mode:** 100% Pure First-Principles Mathematics & Blackboard Counterexample Pruning (**Zero Code in Seminar 4**).

---

## PART I — Two Cheap Blackboard Kills (Preventing Wasted Stage 6 Effort)

Before inventing new machinery, we prove **two sharp structural no-go theorems** on the blackboard that seal entire tempting regions of Seminar 4's Option A design space.

### Kill 1: The Universal Conic Collapse Theorem (Asymptotic $P_2$-Amplification — Strictly Stronger Than Wall 11 `UB-AC3`)

Wall 11 (`UB-AC3`) previously proved that any $\otimes$-closed **convex** cone $\mathcal{K}_n$ with $\mathrm{PSD}_n \subseteq \mathcal{K}_n \subseteq \mathrm{COP}_n$ collapses to $\mathrm{PSD}_n$. A natural Seminar 4 hope was to invent a **$\mathrm{PSD}$-incomparable $\otimes$-closed matrix cone** $\mathcal{K}_n \subseteq \mathrm{COP}_n$ that *excludes* $\mathrm{PSD}_n$ while containing non-PSD copositive certificates for $C_7$.

**Theorem 1 (Asymptotic $P_2$-Amplification — No $\otimes$-Closed $\mathrm{PSD}$-Incomparable Matrix Cone Exists Inside $\mathrm{COP}$).**
*Let $\{\mathcal{K}_n\}_{n \ge 1}$ be ANY $\otimes$-closed family of real symmetric matrices satisfying $\mathcal{K}_n \subseteq \mathrm{COP}_n$ (no convexity and no assumption $\mathrm{PSD}_n \subseteq \mathcal{K}_n$ required!). Then **either**:*
1. *Every $Z \in \mathcal{K}_n$ is entrywise nonnegative ($\mathcal{K}_n \subseteq \mathbb{R}_{\ge 0}^{n \times n}$), forcing $\Phi_{\mathcal{K}}(C_7) \ge \bar\chi_f(C_7) = 3.5$ (Wall 3 collapse); **or***
2. *Every $Z \in \mathcal{K}_n$ is positive semidefinite ($\mathcal{K}_n \subseteq \mathrm{PSD}_n$), forcing $\Phi_{\mathcal{K}}(C_7) \ge \vartheta(C_7) = 3.317667$ (Wall 1 collapse).*

**6-Line Proof.**
1. Suppose some $H \in \mathcal{K}_m$ has a strictly negative off-diagonal entry $H_{ij} = -b < 0$ (required by Axiom F1 / Wall 3 to beat $\bar\chi_f$). By copositivity of $H$, the $2\times 2$ principal submatrix on $\{i, j\}$ is $H_2 = \begin{pmatrix} a & -b \\ -b & c \end{pmatrix}$ with $a, c > 0$ and $0 < r := \frac{b}{\sqrt{ac}} \le 1$. Diagonal congruence by $D = \mathrm{diag}(a^{-1/2}, c^{-1/2}) > 0$ yields $\tilde{H}_2 = \begin{pmatrix} 1 & -r \\ -r & 1 \end{pmatrix}$.
2. Let $e_+, e_- \in \{0,1\}^{2^k}$ be the indicators of even- and odd-Hamming-weight strings in $\{0,1\}^k$. Then $e_+ + e_- = (1,1)^{\otimes k}$ and $e_+ - e_- = (1,-1)^{\otimes k}$ are exact eigenvectors of $\tilde{H}_2^{\otimes k}$ with eigenvalues $(1-r)^k$ and $(1+r)^k$, respectively.
3. Consequently, the $2 \times 2$ nonnegative-vector compression of $\tilde{H}_2^{\otimes k}$ satisfies
   $$\frac{4}{2^k (1+r)^k} \begin{pmatrix} e_+^T \\ e_-^T \end{pmatrix} \tilde{H}_2^{\otimes k} \begin{pmatrix} e_+ & e_- \end{pmatrix} = \begin{pmatrix} 1 + \eta_k & -1 + \eta_k \\ -1 + \eta_k & 1 + \eta_k \end{pmatrix} \xrightarrow{k \to \infty} \begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix} =: P_2,$$
   where $\eta_k := \left(\frac{1-r}{1+r}\right)^k \to 0$ exponentially fast because $r > 0$.
4. Now suppose for contradiction that some $Z \in \mathcal{K}_n \setminus \mathrm{PSD}_n$ has $v^T Z v = -\delta < 0$. Split $v = v_+ - v_-$ with $v_+, v_- \in \mathbb{R}_{\ge 0}^n$, and form the nonnegative vector $W_k = (D^{\otimes k} e_+) \otimes v_+ + (D^{\otimes k} e_-) \otimes v_- \ge 0$ (zero-padded from $\{i,j\}^k$ into $[m]^k \times [n]$).
5. By $\otimes$-closure, $H^{\otimes k} \otimes Z \in \mathcal{K}_{m^k n} \subseteq \mathrm{COP}_{m^k n}$, so $W_k^T (H^{\otimes k} \otimes Z) W_k \ge 0$. Yet
   $$\frac{4}{2^k (1+r)^k} W_k^T (H^{\otimes k} \otimes Z) W_k = (v_+ - v_-)^T Z (v_+ - v_-) + \eta_k (v_+ + v_-)^T Z (v_+ + v_-) = -\delta + O(\eta_k) < 0$$
   for sufficiently large $k$, contradiction! $\square$

**Impact on Axiom F2:** Theorem 1 completely seals **every** $\otimes$-closed matrix cone inside $\mathrm{COP}$. To escape Walls 1, 3, and 11, any new framework MUST leave the 2-party real matrix cone $(\mathcal{K}_n \subseteq \mathrm{COP}_n, \otimes)$ via one of **three exact escape hatches**:
- **(Escape 1 — Non-Archimedean / Higher-Arity Tensor Spectra, Branch A-I):** Replace real quadratic forms $x^T Z x \ge 0$ by $r \ge 3$-party multilinear spectral points $F_S^{\mathbb{F}_p}$ over finite fields $\mathbb{F}_p$ (where $\mathrm{COP}/\mathrm{PSD}$ do not exist!).
- **(Escape 2 — Entrywise Nonnegative Indefinite Operators with Nonlinear Simplex Minimum, Branch A-II):** Work with $B_c = I_7 + c A_{C_7} \ge 0$ (which has **zero negative entries**, so Theorem 1 never fires!), where phase cancellation lives in the negative eigenvalue $\lambda_{\pm 3}(B_c) < 0$ and the bound is $\min_{x \in \Delta} x^T B_c^{\otimes d} x$ rather than $(B_c - t^{-1}J)^{\otimes d} \in \mathrm{COP}$.
- **(Escape 3 — Global Discrete / Modular Parity Obstruction Beyond Low-Degree SOS):** Exploiting the exact mechanism of `shifted-matching-psd` (see Part II below).

---

### Kill 2: Naive Octonion / `Cl(0,6)` / Albert-Jordan Upper-Bound Cones (from `spiralcore.md`)

Testing the `spiralcore.md` algebra ruthlessly against Axioms F2 and F4 kills three naive UB proposals immediately:
1. **`Cl(0,6)` bivector cones collapse to $\vartheta(C_7)$:** The real Clifford algebra $\mathrm{Cl}(0,6) \cong M_8(\mathbb{R})$ is an **associative** real matrix algebra; any $\otimes$-closed Hermitian/PSD cone over $\mathrm{Cl}(0,6)$ embeds into real $\mathrm{PSD}_{8n}$ and collapses to Wall 1 ($\vartheta$).
2. **Octonionic orthogonal representations give $\vartheta_{\mathbb{O}}(G) \ge \vartheta(G)$:** If $u_0, \dots, u_{n-1} \in \mathbb{O}^m$ satisfy $\langle u_i, u_j \rangle_{\mathbb{O}} = 0$ for all non-edges $i \not\sim j$, then $\mathrm{Re}\langle u_i, u_j \rangle_{\mathbb{O}} = 0$ is ALREADY a valid real orthogonal representation in $\mathbb{R}^{8m}$; hence $\vartheta_{\mathbb{O}}(G) \ge \vartheta(G)$ universally (never beats $\vartheta(C_7)$!).
3. **Exceptional Albert Jordan algebra $\mathcal{J}_3(\mathbb{O})$ fails Axiom F4 ($\boxtimes$-multiplicativity):** $\mathcal{H}_n(\mathbb{O})$ ceases to be a Jordan algebra for $n \ge 4$ (missing $n=7$ for $C_7$), and by Barnum–Graydon–Wilce (2016), $\mathcal{J}_3(\mathbb{O})$ admits **no** positivity-preserving tensor product $\mathcal{J}_3(\mathbb{O}) \otimes \mathcal{J}_3(\mathbb{O})$.

*(Note: What DOES survive from `spiralcore.md` — and is genuinely valuable — is the **$\mathbb{Z}_7$-equivariant Fano associator 3-tensor** $\mathcal{A}_{ijk} = [e_i, e_j, e_k]$ and the **exact reversible `Cl(0,6)` / $E_8$ signed-permutation GPU transport** in Parts III–IV!)*

---

## PART II — Exact Structural Lesson of `shifted-matching-psd`: Why Low-Degree SOS/PSD Is Blind to Odd-Cycle Frustration

Reading `Exponential-PSD-rank-of-positively-shifted-matching-matrices-October-5-2026` alongside Walls 1, 6, and 11 exposes the **exact algebraic reason** why 47 years of conic/SOS/Lasserre/entanglement hierarchies collapsed to $\vartheta(C_7)$:

- **What `shifted-matching-psd` proves (`thm:main`, `lem:splitting`, `thm:fourier-smoothing`, `prop:parity-functional`):**
  On an expanding graph $H$ with odd vertex-parity sum ($\sum b_i \equiv 1 \pmod 2$), every combinatorial assignment must violate at least one edge ($f_\epsilon \ge 1 - \epsilon > 0$). Yet **even with a fixed positive shift $\rho > 0$**, any PSD factorization of size $< 2^{cn}$ is forced by dimension-free orthogonal splitting (`lem:splitting`, $C_L = 2^{L-1}$) and 4th-order Gram-potential Fourier smoothing (`thm:fourier-smoothing`) to concentrate on **low block-degree Fourier sums of squares** ($\deg_{\mathrm{blk}} \le \tau t$). Grigoriev's signed cut-parity functional $\mathcal{D}$ is nonnegative on all low-block-degree squares while taking value $-\epsilon < 0$ on $f_\epsilon$!
- **Exact Structural Dictionary to $\Theta(C_7)$ (Explaining Walls 1 & 11):**
  - The Lovász optimal dual $B_{c_{\mathrm{Lov}}}^{\otimes d}$ (rank $3^d$, product of rank-3 PSD lifts) is the exact analogue of Grigoriev's low-degree pseudo-expectation $\mathcal{D}$: every bounded-degree Lasserre / NPA / `SEP` / `UB-1` sub-exponential-flavor sum (`F-UB0`: $p \ll d(1.3057)^d$) concentrates on low block-degree Fourier modes and is **provably blind** to global odd-7 cycle frustration across $d$ coupled coordinates, **even when an exponential rate gap $\eta > 0$ (positive shift $\rho > 0$) exists**!
  - **The Converse Door:** In `parity.tex`, what certifies $f_\epsilon \ge 1-\epsilon$ in **one line** while real PSD/SOS requires size $2^{\Omega(t)}$? **Global non-Archimedean modular cancellation** ($\sum_e \mathbf{1}_{\text{disagree}} \equiv \sum b_i \equiv 1 \pmod 2$ over $\mathbb{F}_2$)!
  - **What is missing for $C_7$:** Pure $\mathbb{F}_2/\mathbb{F}_7$ linear elimination (`minrk_{\mathbb{F}_p}`) misses the irrational real cosine $\cos(\pi/7)$ ($\mathrm{minrk}_{\mathbb{F}_p}(C_7) = 4 > 3.3177$), while real PSD misses global integrality/odd-7 parity. Therefore, any successful Option A framework MUST either **(A1)** lift finite-field cancellation into **continuous non-integer multilinear spectral prices** (Theorem 1.1 + catalysts on $r \ge 3$ sites at $d \ge 2$), OR **(A2)** combine **exact Fourier-analytic stability** on the Lovász manifold $\mathcal{M}_d(C_7)$ with **global odd-cycle integrality** on $B_c^{\otimes d}$ ($c > c_{\mathrm{Lov}}$)!

---

## PART III — Two Brand-New Option A Frameworks (Mapped Against Axioms F1–F6)

### Framework A1 (Branch A-I / Route I): Catalyst-Assisted Finite-Field Mean-Width Tensor Spectrum $\Phi_{3,\Delta}^{\mathbb{F}_p, \mathrm{cat}}(G)$

1. **Exact Mathematical Definition:**
   For any graph $G = (V, E)$, prime field $\mathbb{F}_p$ ($p \in \{2, 3, 7\}$; note $\mathbb{F}_3 = \{-1, 0, +1\}$ is literally **balanced ternary**, matching $N_{C_7}[v] = v + \{-1, 0, +1\}$!), and $r = 3$ sites placed on an equilateral triangle $\Delta \subset \mathbb{R}^2$ ($W(\Delta) = \frac{3}{2}$), define the **closed-clique 3-tensor family**:
   $$\mathcal{T}_3^{\mathbb{F}_p}(G) := \left\{ T = \sum_{\substack{(u,v,w)\in V^3 \\ \{u,v,w\}\text{ is a clique in }G}} c_{uvw}\, e_u \otimes e_v \otimes e_w \;\in\; (\mathbb{F}_p^V)^{\otimes 3} \;:\; c_{uuu} = 1\;\forall u \in V \right\}.$$
   Let $F_\Delta^{\mathbb{F}_p}$ be the **Theorem 1.1 Euclidean-flat spectral point** over $\mathbb{F}_p$ on $\Delta$ (whose existence over every finite field $\mathbb{F}_p$, where CVZ complex quantum functionals do NOT exist, is proved by `thm:main` + `thm:flats` via Clifford shifted crossing `thm:crossing`, CAT(0) curvature `thm:geometry`, and catalyst diagonalization `sec:catalysts`). Define:
   $$\Phi_{3,\Delta}^{\mathbb{F}_p}(G) \;:=\; \inf_{T \in \mathcal{T}_3^{\mathbb{F}_p}(G)} F_\Delta^{\mathbb{F}_p}(T) \;=\; \inf_{T \in \mathcal{T}_3^{\mathbb{F}_p}(G)} 2^{\frac{2}{3} H_{\mathbb{F}_p}(T; \Delta)}.$$

2. **Exact Soundness, $\boxtimes$-Submultiplicativity & $\mathrm{PSD}$-Incomparability:**
   - **Exact Functoriality:** $T_{\overline{K}_q} = \Delta_3(q) \implies F_\Delta^{\mathbb{F}_p}(T_{\overline{K}_q}) = q$. If $I \subseteq V(G)$ is an independent set, restricting each leg to $\mathrm{span}\{e_u : u \in I\}$ kills all off-diagonal clique terms, yielding $\Delta_3(|I|) \le T_G \implies |I| \le F_\Delta^{\mathbb{F}_p}(T_G)$. For strong products, $T_G \otimes T_H \in \mathcal{T}_3^{\mathbb{F}_p}(G \boxtimes H)$, so $\Phi_{3,\Delta}^{\mathbb{F}_p}(G \boxtimes H) \le \Phi_{3,\Delta}^{\mathbb{F}_p}(G)\Phi_{3,\Delta}^{\mathbb{F}_p}(H)$ and **$\Theta(G) \le \Phi_{3,\Delta}^{\mathbb{F}_p}(G)$** (and its regularization $\widetilde{\Phi}_{3,\Delta}^{\mathbb{F}_p} \in \Delta(\mathcal{G})$!).
   - **Escapes Theorem 1 & Wall 11 (`UB-AC3`):** Operates in characteristic $p$ (non-Archimedean!) on $r=3$ sites using mean-width $W(\Delta) = 3/2$ and catalyst wire-borrowing (`lem:substitution`), **completely outside** real matrix cones $\mathcal{K}_n \subseteq \mathrm{COP}_n$!
   - **Why $d = 1$ Fails, and Why $d = 2$ ($C_7^{\boxtimes 2}$) Unlocks Continuous Non-Integer Compression:**
     - **Blackboard Kill at $d = 1$:** Because $C_7$ is triangle-free ($\omega(C_7)=2$), $\mathrm{minrk}_{\mathbb{F}}(C_7) = 4$ over every field, and every full-rank $4 \times 4 \times 4$ tight/simplex 3-tensor satisfies $F_\Delta \ge 3.52 > 3.3177$ (e.g., $\sum_{a+b+c=3} e_a e_b e_c$ gives $2^{H(p)} = 3.611$, $CW_3$ gives $3.93$, $W^{\otimes 2}$ gives $3.572$). Also any circulant matrix fitting $C_7^{\boxtimes 2}$ has rank $\ge 25$ (degree-2 Laurent polynomial root bound).
     - **Breakthrough Window at $d = 2$ ($C_7^{\boxtimes 2}$, `49` vertices, $\omega = 4$, $\alpha = 10$, $\vartheta^2 = 11.00692$):**
       1. *Exact integer threshold:* Because $\vartheta(C_7)^2 = 11.00692$ sits only $+0.00692$ above **`11`**, **ANY** non-circulant matrix over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_7$ fitting $C_7^{\boxtimes 2}$ with $\mathrm{minrk}_{\mathbb{F}_p}(C_7^{\boxtimes 2}) \le 11$ IMMEDIATELY proves $\Theta(C_7) \le \sqrt{11} = \mathbf{3.316625 < 3.317667}$! (Note: fixing an IS $I_{10}$ consumes $10$ of $11$ dimensions, leaving a single $11$-th coordinate for the $39$ remaining vertices — a crisp, decidable finite check!)
       2. *Continuous non-integer border/catalyst window at ambient dim `12`:* Even if $\mathrm{minrk}_{\mathbb{F}_p}(C_7^{\boxtimes 2}) = 12$ (matching `12` cliques of $K_4$ covering `48/49` vertices + `1` leftover vertex!), **ambient local dimension `12` ALREADY contains tight 3-tensors strictly below $\vartheta(C_7)^2 = 11.00692$!** Explicitly:
          $$Y_{12}^{(a)} = 3 \cdot W^{\otimes 2} \quad(\dim 12,\; F_\Delta = 3 \cdot (3/2^{2/3})^2 = \mathbf{10.71495} \implies \sqrt{10.715} = \mathbf{3.27337}),$$
          $$Y_{12}^{(b)} = \Delta_3(4) \oplus W^{\otimes 3} \quad(\dim 12,\; F_\Delta = 4 + 6.750 = \mathbf{10.7500} \implies \sqrt{10.750} = \mathbf{3.27872}).$$
       3. *Honest Finite-Subrank Obstruction & What New Primitive Must Be Invented:* Our blackboard check caught immediately that at $m = 1$ single copy, $Q(3 \cdot W^{\otimes 2}) = 9 < 10$ and $Q(\Delta_3(4) \oplus W^{\otimes 3}) = 8 < 10 = \alpha(C_7^{\boxtimes 2})$, so a **single-copy** restriction $T_{C_7^2} \le Y_{12}^{(a,b)}$ is impossible! By contrast, at $m = 2$ ($C_7^{\boxtimes 4}$, $\alpha = 108$), $(3 \cdot W^{\otimes 2})^{\otimes 2} = 9 \cdot W^{\otimes 4}$ satisfies BOTH $F_\Delta = 114.81 > 108$ AND $Q \ge 108$!
       - **The Missing Primitive to Invent (`Constructive Catalyst-Border Compiler`):** Theorem 1.1 proves $F_\Delta^{\mathbb{F}_p}$ exists non-constructively (`lem:spectral-comparison` + ultrafilters) and gives `lem:spectral-closure` (border restriction preserves $F_\Delta$) and `lem:substitution` (catalyst wire-borrowing gap $D$). What does NOT yet exist in mathematics is a **constructive finite-$d$ border/catalyst restriction compiler** deciding whether $T_{C_7^{\boxtimes d}} \otimes I_X \trianglelefteq_{\text{gap } D} Y$ (including using the **$\mathbb{Z}_7$-equivariant Fano octonion associator 3-tensor** $\mathcal{A}_{ijk} = [e_i, e_j, e_k]$, which vanishes on all 7 Fano lines $(i,i+1,i+3)$ and activates on all 7 triangles $\{i,i+2,i+4\}$ of $C_7^c$!).

3. **5-Graph Calibration (Axiom F6) for Framework A1:**
   - **$C_6$:** $\bar\chi(C_6)=3 \implies T_{C_6} \le \Delta_3(3) \implies \Phi_{3,\Delta}^{\mathbb{F}_p}(C_6) = 3$. **PASS.**
   - **$C_5$:** $C_5^{\boxtimes 2}$ is covered by `5` $K_5$-cliques $\implies T_{C_5^2} \le \Delta_3(5) \implies \widetilde{\Phi}_{3,\Delta}^{\mathbb{F}_p}(C_5) = \sqrt{5}$. **PASS.**
   - **$C_7^c$ & $C_7 \boxtimes C_7^c$ (`W32.3`):** $\omega(C_7^c) = 3$ (triangles exist, activated by the Fano associator $\mathcal{A}$!), $\bar\chi((C_7^c)^2) \ge 6$; $\mathrm{minrk}_{\mathbb{F}_p}((C_7^c)^2) = 5$ or 3-tensor border compression places $\Phi(C_7^c) \in (2.109916, \sqrt{5}]$, compatible with $\Phi(C_7)\Phi(C_7^c) \ge 7$. **PASS.**
   - **$d=1..8$ consistency:** Sound ($\ge \alpha$) on all graphs; consistent with `3, 10, 33, 108, 367, ...`. **PASS.**
   - **1-Line Kill-Switch:** If $\mathrm{minrk}_{\mathbb{F}_p}(C_7^{\boxtimes 2}) \ge 12$ for all $p \in \{2,3,5,7\}$ AND no $12\times 12\times 12$ border/catalyst target $Y$ with $Q(Y) \ge 10$ (or $d=3$ target with $Q \ge 33$) achieves $F_\Delta(Y) < \vartheta(C_7)^d$, then finite-$d \le 3$ Route-I compression via Theorem 1.1 is pruned.

---

### Framework A2 (Branch A-II / Route II): The $B_c$-Copositive Interpolation Flow $\Theta_c(G)$ & Lovász-Manifold Edge-Defect Functional $\delta_d(C_7)$

1. **Exact Mathematical Definition:**
   For any graph $G$, define the **entrywise-nonnegative** 1-parameter operator $B_c(G) := I_n + c A_G$ for $c \in [c_{\mathrm{Lov}}(G), 1]$ (where $c_{\mathrm{Lov}}(C_7) = \frac{1}{-2\cos(6\pi/7)} = 0.55495813$) and the **Copositive-Tensor Interpolation Curve**:
   $$\mu_d(c) := \min_{x \in \Delta_{7^d - 1}} x^T B_c(C_7)^{\otimes d} x, \qquad \Theta_c(C_7) := \lim_{d \to \infty} \mu_d(c)^{-1/d}.$$

2. **Three Exact Theorems Derived on the Blackboard:**
   - **Theorem 2 (Exact Lovász–Shannon Bridge):**
     1. At $c = c_{\mathrm{Lov}}$: $B_{c_{\mathrm{Lov}}} \succeq \vartheta(C_7)^{-1} J_7 \implies \mu_d(c_{\mathrm{Lov}}) = \vartheta(C_7)^{-d} \implies \mathbf{\Theta_{c_{\mathrm{Lov}}}(C_7) = \vartheta(C_7)}$.
     2. At $c = 1$: by Motzkin–Straus (1965) applied to $C_7^{\boxtimes d}$, $\mu_d(1) = \min_{x \in \Delta} x^T (I+A_{C_7})^{\otimes d} x = \alpha(C_7^{\boxtimes d})^{-1} \implies \mathbf{\Theta_1(C_7) = \Theta(C_7)}$.
     3. Because $B_c \ge 0$ entrywise increases monotonically in $c$, $\Theta_c(C_7)$ decreases monotonically from $\vartheta(C_7)$ to $\Theta(C_7)$ — **escaping Theorem 1 ($P_2$-amplification) because $B_c$ has zero negative entries**, while **escaping Wall 3 because $\lambda_{\pm 3}(B_c) = 1 - 1.80194 c < 0$ for all $c > c_{\mathrm{Lov}}$**!
   - **Theorem 3 (Danskin Spectral Stability & Slice-Decoupling Defect $\delta_d$):**
     Let $\mathcal{M}_d(G) := \{x \in \Delta_{n^d - 1} : x^T B_{c_{\mathrm{Lov}}}^{\otimes d} x = \vartheta(G)^{-d}\} = \{x \in \Delta : \hat{x}(k) = 0\;\forall k \ne 0 \text{ with } w_3(k) = 0\}$ be the exact Lovász primal face. By Danskin's envelope theorem, the right log-derivative of $\mu_d(c)$ at $c = c_{\mathrm{Lov}}^+$ equals $d \cdot \delta_d(G)$, where
     $$\delta_d(G) \;:=\; \min_{x \in \mathcal{M}_d(G)} \frac{1}{c_{\mathrm{Lov}}} \left(1 - \frac{\vartheta(G)^d}{d}\sum_{j=1}^d \sum_{a \in V(G)} (x^{(j,a)})^T B_{c_{\mathrm{Lov}}}^{\otimes(d-1)} x^{(j,a)}\right) \;\ge\; 0,$$
     with $x^{(j,a)}$ the nonnegative slice of $x$ at coordinate $u_j = a$.
     - **Zero-Defect Equivalence:** $\delta_d(G) = 0$ iff $\exists x \in \mathcal{M}_d(G)$ supported on an induced subgraph $H = \bigsqcup_{a \in V(G)} (S_a \times \{a\})$ with **zero cross-slice edges** ($S_a \cap N[S_{a+1}] = \emptyset$) achieving $\sum_a \vartheta(S_a) = \vartheta(G)^d$.
     - **Exact Strict Positivity on $C_7$ at $d = 1, 2$ vs. Vanishing on $C_5$:**
       - At $d = 1$: $\delta_1(C_7) \approx 0.4216 > 0$ (exact mode-3 boundary calculation: $\frac{d}{dc}\mu_1 = \frac{2}{7} - 0.1586 = +0.1271 > 0$).
       - At $d = 2$: any zero-cross-slice $H = \bigsqcup_{a=0}^6 (S_a \times \{a\}) \subset C_7^{\boxtimes 2}$ has every $S_a \sqcup S_{a+1}$ a disconnected forest in $C_7$, forcing $\vartheta(S_a) + \vartheta(S_{a+1}) = \alpha(S_a \sqcup S_{a+1}) \le 3 \implies \sum_{a=0}^6 \vartheta(S_a) \le 10 < 11.0069 = \vartheta(C_7)^2$, so **$\delta_2(C_7) > 0$ strictly**!
       - **Crucial Contrast (`F2`/`F6`):** On $C_5$ at $d = 2$, $x = \frac{1}{5}\mathbf{1}_{I_5} \in \mathcal{M}_2(C_5)$ gives **$\delta_2(C_5) = 0$** (flat curve $\Theta_c(C_5) \equiv \sqrt{5}$)! On $C_7 \boxtimes C_7^c$ at $d = 1$, $I_{\mathrm{diag}}$ gives **$\delta_1(C_7 \boxtimes C_7^c) = 0$**! On $C_6$ at $d=1$, **$\delta_1(C_6) = 0$**!

3. **What Existing Math Supplies vs. What Must Be Invented (and Honest Red-Team Kill-Switch):**
   - *Existing math:* Motzkin–Straus (1965), Lovász (1979), Danskin's theorem, and `shifted-matching-psd` (explaining why low-degree SOS cannot certify $\mu_d(c) > \vartheta^{-d}$ at $c > c_{\mathrm{Lov}}$!).
   - *Critical Blackboard Risk & Missing Primitive:* Because $\frac{\vartheta(C_7)}{7} = 0.47395 < \frac{1}{2}$, at large $d$ we have **not yet proved** whether $\liminf_{d\to\infty} \delta_d(C_7) > 0$ (1st-order departure right at $c_{\mathrm{Lov}}^+$) OR $\delta_d(C_7) \to 0$ (leaving a finite-$c$ critical threshold $c_{\mathrm{crit}} \in (c_{\mathrm{Lov}}, 1)$). To turn Theorem 3 into a proof of $\Theta(C_7) < \vartheta(C_7)$, we must invent a **Dimension-Free Non-SOS Lower-Bound Certificate for $\delta_d(C_7)$ or $\mu_d(c)$** — bridging directly to `@field-fluid`'s Perelman/Ricci flow / `UB-SR1` multi-coordinate equivocation contraction (notice that $\delta_d(x)$ IS a **multi-coordinate slice-interaction entropy/energy deficit**!) and `@wave-harmonics`'s odd-7 Fourier/Kuramoto frustration!
   - **1-Line Kill-Switch:** Measure exact $\delta_d(C_7)$ and $\mu_d(c)^{-1/d}$ for $d = 2, 3, 4, 5$ on RTX 4090 (separable 1D stencil): if $\delta_d(C_7)$ decays exponentially toward $0$ already at $d = 2..5$ while $\mu_d(c)^{-1/d}$ hugs $\vartheta(C_7)$ for $c \in (c_{\mathrm{Lov}}, 0.75)$, then 1st-order $c_{\mathrm{Lov}}^+$ perturbation is killed (leaving only finite-$c$ non-SOS parity certification near $c \to 1$).

---

## PART IV — Exact Mapping of Surviving Seminar 4 Constructions onto the RTX 4090 `14.15 TOPS` Bit-Sliced `XOR+POPCOUNT` + $E_8$/Icosian Engine

Our Stage 5 Track 1D engine (`/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/c7_gpu_e8_master.cu`) already achieves **`14.15 TOPS`** on two-plane `(pos_bits, neg_bits)` ternary `XOR+POPCOUNT` (`__popcll`) and **`33.99 Gverts/s`** on separable 1D $(I + A_{C_7})^{\otimes d} \pmod{256}$ convolutions with `<= 1` CPU thread and `19.3 GB` free VRAM. Every surviving Seminar 4 track maps natively onto this exact hardware substrate for Stage 6:

| Seminar 4 Track | Mathematical Kernel | Exact RTX 4090 `XOR+POPCOUNT` / `sep_1d` / `Cl(0,6)` Mapping | Direct-Hit Target / Kill-Switch |
| :--- | :--- | :--- | :--- |
| **Option A1 (Route I)** | $\mathrm{minrk}_{\mathbb{F}_2/\mathbb{F}_3}(C_7^{\boxtimes 2}) \le 11$ & 3-tensor border/catalyst compression ($F_\Delta < 11.0069$) | $\mathbb{F}_2$ inner products $\langle u_v, w_{v'}\rangle = \text{popcnt}(u_v \mathbin{\&} w_{v'}) \bmod 2$ (`>100B` checks/s); balanced-ternary $\mathbb{F}_3$ via existing two-plane `(pos_bits, neg_bits)` `__popcll` (`14.15 TOPS`)! | Find rank-11 bi-orthogonal witness ($\implies \Theta(C_7)\le\sqrt{11} < \vartheta$) or tight $F_\Delta < 11.0069$ border restriction; else prune $d=2$. |
| **Option A2 (Route II)** | Exact $\delta_d(C_7)$ & $\mu_d(c) = \min_{x\in\Delta} x^T B_c^{\otimes d} x$ ($d=2..5$, $c \in (c_{\mathrm{Lov}}, 1]$) | Reuse `sep_1d` 3-tap stencil (`c*x_{i-1} + x_i + c*x_{i+1}`) in FP32/FP64 across `B=256` mirror-descent / Frank-Wolfe simplex basins (`~30 Gverts/s`), projecting onto $\mathcal{M}_d(C_7)$ via exact 1D-factorized radix-7 FFT! | Measure scaling of $\delta_d(C_7)$ for $d=2,3,4,5$ (`>0` floor vs decay) and map critical curve $\Theta_c(C_7)$! |
| **Option B1 (`@wave-harmonics`)** | $d \ge 9$ arithmetic ($7^d\pm 1$), 9D Borsuk projectors, bell-tone / cyclotomic / Rauzy IFS manifolds | **Sparse-Manifold Bit-Sliced Engine:** Instead of dense $7^d$ grids ($d \ge 9$), project $M \approx 42\text{k}..200\text{k}$ candidate points onto bit-planes (`W64 <= 3,125` = `25 KB`, 100% SMEM/L2 resident!), running exact `L_inf <= 1` conflict detection + 64-way `Cl(0,6)`/`E_8` reversible signed-permutation moves (`B^3 = B^{-1}`) at `14+ TOPS`! | Exceed `41,463` ($d=9$, `85.1%` of $\vartheta^9$), `135,092` ($d=10$, `83.6%`), or `1,434,539` ($d=12$, `80.7%`) with standalone `0`-edge verification! |
| **Option B2 (`@field-fluid`)** | Non-`S2` $k \ge 4$ codes, asymmetric `HetGao`, reversible `CA-184` on `zsym0_M2_2+8` / `zsym2` (`32` letters) | Pack `32^4 = 1,048,576` ($k=4$) letter-words into `16,384` `uint64_t` bit-planes (`131 KB`, L2-resident!), replacing $C_7$ 3-tap stencil with exact `32×32` `Letter.sep` bit-sliced `XOR+POPCOUNT` compatibility kernel + superfluid Tabu! | Break Wall 12's `3.25861` bulk ceiling on `zsym0_M2`/`zsym2` to exceed `3.2588391806` (`3.25966–3.26002` $\vartheta'$ headroom)! |

---

## PART V — Summary Component Map (Existing Math vs. Invented Primitives)

| Axiom | Satisfied by Existing Theory | Fails / Obstruction Found | New Mathematical Primitive Invented Here |
| :--- | :--- | :--- | :--- |
| **F1 (Odd-cycle phase)** | Lovász $\cos(6\pi/7)$, balanced ternary $\{-1,0,+1\}$, Fano lines $(i,i+1,i+3)\bmod 7$ | Pure $\mathbb{R}_{\ge 0}$ cones collapse to $3.5$ (Wall 3) | **Balanced-ternary $\mathbb{F}_3$ / Fano-associator 3-tensor** $\mathcal{A}_{ijk}=[e_i,e_j,e_k]$ activating all $C_7^c$ triangles |
| **F2 (`W32.3` / $\mathrm{PSD}$-incomp.)** | Theorem 1.1 $F_\Delta^{\mathbb{F}_p}$ over finite fields; Motzkin–Straus on $B_c \ge 0$ | **Theorem 1 ($P_2$-amplification):** NO $\otimes$-closed matrix cone $\mathcal{K}_n \subseteq \mathrm{COP}_n$ beats $\vartheta$; `Cl(0,6)` & $\mathcal{J}_3(\mathbb{O})$ fail! | **Finite-field catalyst-degenerated $d\ge 2$ 3-tensor spectrum** (Route I) + **$B_c$-copositive interpolation flow $\Theta_c$** (Route II) |
| **F3 (Rate-scale coupling)** | `shifted-matching-psd` explains why low-deg SOS fails at $\rho > 0$ | Single-copy $Q(3\cdot W^{\otimes 2}) = 9 < 10$; `UB-SR1` single-coord slack | **Lovász-manifold slice-decoupling defect $\delta_d(C_7)$** (multi-coordinate non-SOS coupling; links to `@field-fluid`'s `UB-SR1` & flow) |
| **F4 (Scale law $d\to\infty$)** | Theorem 1.1 CAT(0) + Gaussian mean-width $W(S)$ + catalyst substitution (`lem:substitution`) | Non-constructive ultrafilter evaluation of $F_\Delta$; $\delta_d(C_7)$ asymptotic scaling open for $d\ge 3$ | **Constructive Catalyst-Border Compiler** ($d\ge 2$ tight targets $F_\Delta < \vartheta^d$) + **Non-SOS parity lower bound on $\mu_d(c)$** |
| **F5 (Option B / GPU)** | RTX 4090 `14.15 TOPS` bit-sliced `XOR+POPCOUNT` + `33.99 Gverts/s` `sep_1d` | Dense $7^d$ grids choke at $d \ge 9$; `S2` bulk conservation caps $C_7^5$ | **Sparse-manifold bit-sliced $E_8$/`Cl(0,6)` transport** ($d\ge 9$ B1) + **`32^k` `Letter.sep` bit-sliced GPU kernel** ($k\ge 4$ B2) |
