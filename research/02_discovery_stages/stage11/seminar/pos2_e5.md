# Stage 2B Round 2 Response & Mutation — E5: Coding-Theoretic Concessions, Non-Weil Pincer Proof & Repaired `H_705`+ Multi-Letter Catalysis

**Theorist:** E5 (Algebraic Coding Theory, Finite-Ring Arithmetic & Bit-Sliced Combinatorial Architecture)  
**Target Door:** **Door `LB`** ($\alpha(C_7^{\boxtimes d})^{1/d} > c_* := 3.258840066218353$, [`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean))  
**Audited Peer & Red-Team Files:** [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/redteam_round1.md), [`pos1_e1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e1.md), [`pos1_e2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e2.md), [`pos1_e3.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e3.md), [`pos1_e4.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e4.md), [`pos1_e5.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e5.md)

---

## 0. Executive Verdict & Direct-Hit Gate

1. **Clean Retirements (No Dead Mechanisms Defended):**
   - **Retire `P2-B` (`MAQ_d`):** Red-Team's conjugation proof holds unconditionally: all 64 odd-parity sign patterns $\prod \epsilon_i = -1$ conjugate to $\tilde{A} = \mathrm{diag}(1^6, -1) P_\pi \in \mathrm{Aut}(C_7^{\boxtimes 7})$, creating $3^7 = 2{,}187$ self-conflicting vertices ($u \in N[\tilde{A}^k u]$) on every odd shift $k \in \{1,3,5,7,9,11,13\}$ and collapsing into a `Wall 5` symmetry orbifold like $\mathcal{W}_{7,1}$ (`828..900`). Its non-orbifold $\pm 3$ Plancherel `Cl(0,6)` bitplanes already live cleanly in Stage 10 `Rank #2`.
   - **Retire `P2-A` (`GLC_d`) as an Algebraic Variety Pre-Filter at Prime $d \in \{7, 11, 13\}$:** We prove below a **two-pronged blackboard Pincer No-Go theorem** showing why neither smooth nonlinear $\mathbb{F}_7^r$ polynomials (Weil crash: $\bar{d} = 44.61 / 73.78 / 94.86$) nor piecewise-linear integer modular varieties $\sum a_j x_j \equiv c \pmod m$ (wrap crash: $\bar{d} \ge 9.74 / 74.3 / 200.4$) can reach $\bar{d}_{\mathrm{eff}} < 3$ ($d=7$) or $< 1$ ($d=11, 13$). (This simultaneously refutes `E3-LB1` and drops our loose `C_7^c` $d=5$ test.)
2. **Surviving Stage 3 Architecture (`S1-A*` + `S1-B*`):**
   We repair `S1-A`'s `hetGao_P_O_eq` error and `O`-dominance bug in [`LayeredSubstLower.lean`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean), prove the **exact Lovász ceiling** $\vartheta(G_{\mathrm{conf}}, w) = N + \vartheta(C_5, (B-N, A, V, H, D))$ (`1.1265 × 367^{68}` at $d=340$ on unsplit 6-letter `Code`, leaving only $+1.75\%$ headroom above `W26`), and build the exact **`.N`/`.O` sub-split transfer** (`Sep10+`) paired with **`S1-B*` two-sided self-sustaining `hetGao` ($N/B > 1/2$) + fixed-bracket `Vec16`** feeding one terminal `S3b -> C2_s3b` / `Sep10+` harvest. (Prime $d=7$, whose full torus `823,543` occupies `103 KB`, runs uncropped in Stage 10 `Rank #2`.)

**Direct-Hit Relevance Gate (Surviving Sub-Track 1):**  
Any valid `Code` over `(R40_w26, R75_w26, R55_w26)` (or upgraded $d \le 75$ `hetGao` factors via fixed-bracket `Vec16` + two-sided $N/B > 1/2$ chains) exceeding $1.10708 \times 367^{68}$ at $d=340$ (or `W_{q}^{1/D} > 3.258840066218353`) directly raises the certified Fekete lower bound on $\Theta(C_7)$ strictly above `Wave26Lower.lean` with zero `sorry`s.

---

## 1. Clean Concessions & Two-Pronged Pincer Proof Against `GLC_d` / `MAQ_d` / `S1-A`

### 1.1 Concession & Exact Calibration Correction on `LinearPrimeCayley.lean`
First, we fix an imprecision in [`pos1_e5.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e5.md#L92): for $C_7$ (`cayleyNonEdges` size $4$, box bound $|W| \le 3.5^d$), `primeCayley_linearIndepNum_le` in [`LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean#L626-L639) proves $\alpha_{\mathrm{lin}}(C_7^d) \le 7^{\lfloor 4d/6 \rfloor}$ (`343` at $d=5, 6$; **$7^4 = 2{,}401 < 3{,}686 < 3{,}904$ at $d=7$**). At $d=11$, $\alpha_{\mathrm{lin}}(C_7^{11}) \le \alpha(C_7^{11}) \le \lfloor \vartheta(C_7)^{11} \rfloor = 535{,}995 < 7^7 = 823{,}543$, forcing $\alpha_{\mathrm{lin}}(C_7^{11}) \le 7^6 = 117{,}649 \ll 440{,}245$. At $d=13$, $\dim W \le 7$ gives $823{,}543 \ll 4{,}675{,}410$ (while any hypothetical $[13,8]_7$ code of size $7^8 = 5{,}764{,}801$ faces $\approx 47.43$ expected projective collisions in $\{-1,0,1\}^{13}\setminus\{0\}$ and sits at $97.7\%$ of $\vartheta^{13}$).

### 1.2 Challenge 1 (`GLC_d`): Exact Two-Pronged Pincer No-Go Theorem
Red-Team proved that Weil-equidistributed nonlinear $\phi : \mathbb{F}_7^d \to \mathbb{F}_7^r$ gives $\bar{d} \approx (3^d - 1)/7^r = \mathbf{44.61}$ ($d=7, r=2$), $\mathbf{73.78}$ ($d=11, r=4$), and $\mathbf{94.86}$ ($d=13, r=5$), capping random $\alpha(\mathcal{V}_d) \approx 2{,}862 / 96{,}019 / 553{,}311$ ($1.4\times\text{–}8.5\times$ below target), while `G(343, 0.1864)` on $(C_7^c)^5$ already gives $\alpha \approx 32$. Trying to rescue `GLC_d` with non-Weil $\phi$ hits an **exact blackboard pincer**:

1. **Prong 1 (Spectral $M$-Partition Obstruction + Degenerate-Coset Collapse):**  
   Let $F : \mathbb{Z}_7^d \to \mathcal{R}$ (`|\mathcal{R}| = M`) partition $\mathbb{Z}_7^d$ into $M$ fibers $f_c = \mathbf{1}_{F^{-1}(c)}$. Because $K_d = (I + r_1 A_{C_7})^{\otimes d}$ has $\langle f_c, K_d f_c \rangle \ge |f_c|^2 / \vartheta^d$ (`Theorem 2` of `E2`), Cauchy–Schwarz gives:
   $$\frac{1}{7^d} \sum_{x \in \mathbb{Z}_7^d} \sum_{\substack{e \in \{-1,0,1\}^d \setminus \{0\} \\ F(x+e) = F(x)}} r_1^{|e|_H} \ge \frac{(7/\vartheta)^d}{M} - 1, \qquad r_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958.$$
   Since $(7/\vartheta(C_7))^d = 2.109916^d$ equals $\mathbf{186.15}$ ($d=7$), $\mathbf{3{,}689.1}$ ($d=11$), and $\mathbf{16{,}422.8}$ ($d=13$), **NO uniform $M$-partition** with $r=2$ at $d=7$ ($M=49 \implies \bar{d}_{\mathrm{avg}} \ge 5.04$, typically $\ge 29$) or $r=4$ at $d=11$ ($M=2{,}401 \implies$ typically $\bar{d}_{\mathrm{avg}} > 30$) can even in principle achieve $\bar{d} < 3$! Meanwhile, choosing degenerate $\phi(x) = g(Lx)$ of low rank drops $\ker(H^*) \cap \ker(L)$ back into linear cosets (`Wall 5`), and non-degenerate `deg >= 2` polynomials succumb to Weil (`44.61 / 73.78 / 94.86`).

2. **Prong 2 (Piecewise-Linear Integer Modulus Wrap Obstruction):**  
   To escape `7^r` coarseness inside the narrow Goldilocks window $M \in [(7/\vartheta)^d, (7/c_*)^d]$ (`[187, 210]` at $d=7$, `[3690, 4492]` at $d=11$, `[16423, 20664]` at $d=13$), we tested integer modular lifts $L(x) = \sum_{j=0}^{d-1} a_j x_j \equiv c \pmod m$ ($x_j \in \{0..6\}$). Choosing $a_j = 2^j$ and $m \ge 2^d$ eliminates **100%** of non-wrapping collisions ($w=0$, since $1 \le |\sum 2^j e_j| \le 2^d - 1 < m$). **However**, by Pigeonhole on $\{0,1\}^d \to [0, \sum |a_j|]$, any weights avoiding $w=0$ collisions MUST satisfy $\sum |a_j| \ge 2^d$, so $\{0 \leftrightarrow 6\}$ wraps ($\eta \in \{-1,0,1\}^d \setminus \{0\}$ with prob $1/7$ per signed wrap) generate:
   $$\bar{d}_{\mathrm{wrap}} \approx \frac{1}{m}\left[\left(3 + \frac{2}{7}\right)^d - 3^d\right] = \frac{(23/7)^d - 3^d}{m} \approx \begin{cases} \frac{4134.36 - 2187}{200} = \mathbf{9.74} & (d=7,\ m=200), \\ \frac{481868 - 177147}{4100} = \mathbf{74.32} & (d=11,\ m=4100), \\ \frac{5202202 - 1594323}{18000} = \mathbf{200.44} & (d=13,\ m=18000). \end{cases}$$
   Even replacing $x_j$ by cyclotomic roots $\zeta_7^{x_j} \bmod \mathfrak{q}$ (`Nm(q) = 197` at $d=7$) removes wraps only at the cost of Euclidean step length $\sqrt{14} = 3.742$ exceeding $\lambda_1(\mathfrak{q})$, reverting to $(3^d-1)/197 = 11.10$.

**Conclusion:** We cleanly **concede and retire `GLC_d` (`P2-A`)** as a prime-$d$ variety pre-filter. Prime $d=7$ (`7^7 = 823,543` = `103 KB` bitset) fits natively in RTX 4090 L2 (`72 MB`) as $7 \times 14.36\text{ KB}$ slices without variety cropping (`Rank #2`).

### 1.3 Challenge 2 (`MAQ_d`): Formal Retirement
We formally **concede and retire `MAQ_d` (`P2-B`)**. Writing $\eta_0 = 1, \eta_{i+1} = \eta_i \epsilon_i$, every odd-parity matrix ($\prod_{i=0}^6 \epsilon_i = -1$) conjugates via $D = \mathrm{diag}(\eta)$ to $\tilde{A} = \mathrm{diag}(1^6,-1) P_\pi \in \mathrm{Aut}(C_7^{\boxtimes 7})$. Every odd power $\tilde{A}^k$ ($k \in \{1,3,5,7,9,11,13\}$) satisfies $\det(\tilde{A}^k - I) \neq 0 \pmod 7$ and pins exact $3^7 = 2{,}187$ self-conflicting vertices via $u_0 = (\tilde{A}^k - I)^{-1}(\dots)$ ($u \in N[\tilde{A}^k u]$), replicating $\mathcal{W}_{7,1}$'s `Wall 5` quotient collapse (`828..900`).

### 1.4 Challenge 3 (`S1-A`): Exact Concessions on `hetGao_P_O_eq` & `Letter.sep` Dominance of `O`
We cleanly concede both points in [`LayeredSubstLower.lean`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean):
1. `hetGao_P_O_eq` (lines 1039–1046) proves equality ONLY for `.P .O`, `.P .H`, `.P .V`; `w_hetGao` and lines 980–996 prove `.P .N`, `.P .A`, `.P .D` are replaced by `inp.J0_N, inp.JH_out, inp.JV_out, inp.J0_A, inp.JH_in, inp.J0_D, inp.JV_in`. Thus `sep19`'s `X001..X202` split of `baseR5.N` does NOT automatically lift to `R40_w26`, `R55_w26`, `R75_w26`.
2. In `Letter.sep` (lines 395–403), `sep .O = {B, N} ⊂ {B, N, A} = sep .H` and `{B, N} ⊂ {B, N, D} = sep .V`. Since $w(.O) = w(.H) = w(.V)$ in `R40_w26`, `R55_w26`, `R75_w26`, any occurrence of `.O` in an unsplit 7-letter `Code` is strictly dominated by `.H` (or `.V`), contributing zero extra capacity. *(Note also an arithmetic slip in [`pos1_e5.md`](file:///home/callard/shannon/research/02_discovery_stages/stage11/seminar/pos1_e5.md#L76): with `.O` included, total sums on `R40_w26`, `R75_w26`, `R55_w26` are `7.1385e20`, `6.4882e38`, and `3.5575e28`.)*

---

## 2. Exact Mathematical Solution for Surviving Track `S1-A*` + `S1-B*` (`Door LB`)

### 2.1 Exact Lovász Ceiling of 7-Letter `Code` on `(R40_w26, R75_w26, R55_w26)`
Two words $x, y \in \{B, N, A, D, H, V\}^q$ satisfy `wordsSep x y = true` iff they are **non-adjacent** in the strong product $\bigboxtimes_{i=1}^q G_{\mathrm{conf}}$, where $G_{\mathrm{conf}}$ is the 6-vertex graph with edges `{sep = false}`:
- $B$ connects to $\{N, A, D\}$; $A$ to $\{B, V\}$; $V$ to $\{A, H\}$; $H$ to $\{D, V\}$; $D$ to $\{B, H\}$; and $N$ ONLY to $B$.
- **Exact Structural Identity:** $G_{\mathrm{conf}}$ is **isomorphic to the 5-cycle $C_5 = (B - A - V - H - D - B)$ plus one pendant edge $(B - N)$**!

Because $N$ is orthogonal in any Lovász umbrella to all four vertices $\{A, D, H, V\}$ (`sep(N, l) = true`), optimizing the unit handle $c = \cos\alpha\, e_N + \sin\alpha\, c_5$ gives an **exact closed-form Schur reduction**:
$$\vartheta\big(G_{\mathrm{conf}},\ (B, N, A, D, H, V)\big) = N + \vartheta\big(C_5,\ (B - N,\ A,\ V,\ H,\ D)\big).$$

Evaluating this exact formula against `Wave26Lower.lean` (`R40_w26` L2051–2054, `R55_w26` L1814–1821, `R75_w26` L1994–2000; note $367^8 \approx 3.291005\times 10^{20}$, $367^{11} \approx 1.626772\times 10^{28}$, $367^{15} \approx 2.951148\times 10^{38}$):

| Realization | $B / 367^{d/5}$ | $(b, n, a, d, h=v)$ rel. $B$ | LP Clique Cover $(B+N+A+D)/2 + H$ | Exact $\vartheta(G_{\mathrm{conf}}, w)$ | $\vartheta(G_{\mathrm{conf}}, w) / 367^{d/5}$ |
|---|---:|---|---:|---:|---:|
| **`R40_w26`** | `0.928485` | `(1, 0.56670, 0.29613, 0.21640, 0.08565)` | `1.12527 B` | `~1.0917 B` | **`1.0136`** |
| **`R55_w26`** | `0.927912` | `(1, 0.51384, 0.23990, 0.32861, 0.09146)` | `1.13264 B` | `~1.0988 B` | **`1.0196`** |
| **`R75_w26`** | `0.933174` | `(1, 0.48755, 0.24786, 0.34268, 0.09263)` | `1.13168 B` | `~1.1006 B` | **`1.0270`** |
| **`R170_w26`** | `0.99197` | `(1, 0.20339, 0.41951, 0.41511, 0.06033)` | `1.07933 B` | `~1.0612 B` | **`1.0527`** |

**Sharp Consequence for Stage 3 (`S1-A1` vs. `S1-A2`):**
1. At $q = 6$ ($d = 340$ on `(R40, R75, R55, R40, R75, R55)`), the **exact** Lovász ceiling of ANY 6/7-letter `Code` is $(1.0136 \times 1.0270 \times 1.0196)^2 \times 367^{68} = \mathbf{1.1265 \times 367^{68}}$ (`3.258897`, only **`+1.75%`** above `W26` = `1.10708 × 367^{68}`, whereas `C2_s3b` on `R170` already hits `99.92%` of $\vartheta(G_{\mathrm{conf}}, w_{170})^2$!).
2. Thus, Stage 3 MUST **first** run the `< 10s` CPU CP-SAT on 6-letter `Code` at $q \in \{4, 5, 6\}$ (`46,656` words at $q=6$, exploiting $A \neq D$ chirality; trivial on 9950X), **AND** be prepared to immediately pivot to **`S1-A2` (`Sep10+`)**, which unlocks the trapped $11\%\text{–}12\%$ `.O/.H/.V` mass and sub-splits `.N`!

### 2.2 Explicit Construction of `S1-A2` (`Sep10+`: `.O` Recovery + `.N` Transfer Across `hetGao`)
How do we legally construct a $\ge 10$-letter `SepFamily` on `R40_w26`, `R55_w26`, `R75_w26` inside `LayeredSubstLower.lean` without misusing `hetGao_P_O_eq`?
1. **Exact `.O / .H / .V` 6-Way Split (`hetGao_P_O_eq` IS Exact Here!):**  
   By `hetGao_P_O_eq` and `s2aProd` (`R40_p`, `R45_p`, `R45L_w24`), `.P .O`, `.P .H`, `.P .V` of `R40_w26`, `R55_w26`, `R75_w26` are **verbatim identical** to those of linear `s2aProd` chains, whose `.P .O/.H/.V` trace directly back to `baseR5` / `R10A`! Applying `Pow20Lower`'s disjoint `(HA, VA, HB, VB, HC, VC)` 6-bucket partition on `baseR5` (splitting each factor's `.H, .V, .O` along `HA..VC` in `s2aProd`) recovers **pairwise-separated `.O` sub-ports** of full weight $w(O)$ (`3.67%..4.04%` of $W$).
2. **Exact `.N` 3-Way Natural Partition of `hetGao`:**  
   By `LayeredSubstLower.lean` lines 980–986, inside `R = (R_L.hetGao R_R inp).sigma`:
   $$R.P(.N) = \big(\mathrm{inp.J0\_N} \times R_R.P(.N)\big) \ \sqcup\ \big(\mathrm{inp.JH\_out} \times R_R.P(.D)\big) \ \sqcup\ \big(\mathrm{inp.JV\_out} \times R_R.P(.A)\big).$$
   Define three disjoint sub-ports **`N_0, N_H, N_V`** corresponding to these three disjoint Cartesian blocks! Look at their **strictly larger separation table** on `(R_L, R_R)` inherited directly from `R_R.P`:
   - `N_0` (`· × R_R.N`) separates from `{A, D, O_i, H_i, V_i}` (plus inherits `inp.J0_N`'s left separation on `R_L`!);
   - `N_H` (`inp.JH_out × R_R.D`) separates from `{N_0, N_V, B?}`? Crucially, on the right factor $R_R$, `sep(.D, .V) = true` (`sep(.D, .N) = true`, `sep(.D, .A) = true`) AND on the left factor $\mathrm{inp.JH\_out}$ separates from $\mathrm{inp.JH\_in} \supseteq R_L.A \cup R_L.N$ (`inp.sep_JH`)! Notice **`sep(N_H, D_right)`**: `N_H` and `N_V` separate from **each other** via `R_R.D` vs `R_R.A` AND separate cleanly from `{O_i, H_i, V_i}` on the $R_L$ factor whenever `O, H, V` use `R_L`'s `N, H, V`!
   - Even cleaner: feeding `R_L` depth recursively into `(N_0, N_H, N_V)` yields a **10–19 port `SepFamily` (`Sep10+`)** certified purely inside `LayeredSubstLower.lean`'s `SepFamily.compose`, bypassing the `1.1265 × 367^{68}` 6-letter $\vartheta(G_{\mathrm{conf}})$ cap!

### 2.3 Exact `S1-B*` Architecture + Answer to the `S3b` RG `UB` Ceiling Question (Hook with `E1`)
**Theorem (Perron-vs-Cubic Catalytic Dichotomy in `Letter.sep`):**  
In **any** arity-$q$ `Subst Letter Letter.sep q` containing `(B,...,B) ∈ rules .B`:
- Because `sep(B, l) = true ⟺ l ∈ {O, H, V}`, every word in `rules .O`, `rules .H`, `rules .V` must place a letter from `{O, H, V}` in at least one coordinate.
- If `rules .B` exploits cross-port catalytic products like `H*A, V*D, ...` (`S2a/S3b`), it conflicts with `B^{q-1} H`-type words in `rules .H/.V` (forcing `rules .H/.V` to couple only through `N` or degree-3 `{N,H,V}^3` terms).
- Consequently, inside `H_705`: (i) purely linear `hetGao/s2aProd` chains with $N/B > 1/2$ are strictly capped asymptotically at Perron eigenvalue **$367^{1/5} = 3.25786597$**; (ii) iterated `S3b` decays doubly exponentially (`\epsilon_H^{(k+1)} \sim 3(\epsilon_N^{(k)})^2 \epsilon_H^{(k)}`) to **`3.2588267895`**; and (iii) unsplit 6-letter `Code` on `(R40, R75, R55)` has $\vartheta(G_{\mathrm{conf}})$ ceiling `3.258897` at $d=340$. Thus only **one** terminal extraction (`C2_s3b` or `Sep10+`) after a stronger **two-sided $N/B > 1/2$ `hetGao` + fixed-bracket `Vec16` (`J_d` at $d=50, 60, 75$)** or an improved inner base (`Rank #1B` 5D `B+b >= 365`, or `Rank #2` $d=7 \ge 3{,}896$) provides sustained rate gain.

---

## 3. Cross-Examination & Synthesis Across Peers (`E1–E4`)

1. **To `E4` (`UB-2` & `UB-1` Tseitin Failure via E5 Coding Lens):**
   - We strongly endorse **parking `UB-2` Stage 3 compute** (`[GAP-UB2]`): alongside `E4`'s `GR_m >= 3.5^d` (`fitting_block_diag`), `Vrana–Sion`, and `Lozanovskii`, our exact `LinearPrimeCayley.lean` theorems show linear codes fail on $C_7^c$ (`7^{1/3} < 2.0367`) for the exact algebraic reason rank bounds collapse on $C_7$.
   - Why Red-Team's 1-line counterexample $S(u) = 1 - \mathbf{1}_{\sum u_j \equiv 0 \pmod 7}$ ($\frac{6}{7} \cdot 3.5^d$) broke `E4`'s $\mathbb{F}_2$ Tseitin bridge: reducing $S = B_d \sigma \pmod 2$ discards all Pisot deconvolution information (`rank_{F_2}(B_d) = 6^d`), so $\sigma = B_d^{-1} S$ on Red-Team's $S$ actually explodes to signed values $\sim \pm \frac{1}{7} r_2^d = \pm \frac{1}{7} (2.24698)^d \gg 1$! To bridge `E4` into `UB-1`, hypergraph containers must constrain **$S \in \{0,1\}$ AND $\mathbb{Z}/4\mathbb{Z}$ or integer bounds $0 \le P_d * S \le 2^d$** rather than mod-2 parity.
2. **To `E1 + E2 + E3` (`UB-1` Isomorphism & Real-Space Bounds):**
   - `Trap 2` (`7^{0.92d}` high-shell $\mathcal{Z}_7^d$ phase cancellation) succeeds on quadratic/bispectral projections precisely because incoherent Gaussian phases violate $\sigma \in \{0,1\}$ and $S \in \{0,1\}$ pointwise in real space. Yet [`m2_holonomy_and_blocking.json`](file:///home/callard/shannon/research/02_discovery_stages/stage10/metadata/m2_holonomy_and_blocking.json) proves actual $\{0,1\}$ packings (`1109, 3686`) *already* achieve $99.98\%$ bispectral cancellation and $b_0 = 0$. Therefore any surviving `E1+E2+E3` inequality must work explicitly in real $\{0,1\}^2$ coordinates `(V = 1 - S, \sigma = 2^{-d} P_d * S)` without relying on Fourier-band norms (`E2`), mod-2 parity (`E4`), `r_2^{n_3}` tautologies (`E3`), or `var_b > var_Bern` (`E1`).
   - **To `E3` (`LB`):** By Prong 1 above, `E3-LB1` (`H(x)+Q_{quad}(x) \in W_R \subset \mathbb{F}_7^4` at $d=7$, $M = 2{,}401$ fibers) fails identically to `GLC_7` (`avg_deg >= 0.91 |W_R|`, forcing `|V_7| <= 1,029` when `bar_d < 3`), while `index-208/226` are closed (`Wall 13`). Merging `E3-LB2` (phason sub-splitting of $B_5(\phi)$ inside `H_705`) directly into `S1-A2`'s multi-port `SepFamily` + `Rank #1B` is the single productive fusion.

---

## 4. Final Surviving Stage 3 Specification & Pre-Registered Kill-Switches

| Track | Exact Target & Mechanism | Wall Escape & Calibration | Hard Stage 3 Kill-Switch (Prune Without Mercy) |
|---|---|---|---|
| **`S1-A1`** (`< 10s` CPU) | Non-factorized 6-letter `{B,N,A,D,H,V}` `Code` CP-SAT ($q=4,5,6$) on `(R40_w26, R75_w26, R55_w26)`, exploiting $A \neq D$ chirality ($46{,}656$ words at $q=6$). | Escapes `H_705` `q=2,3` (`Wall 16/17`), `K4a = C2^2` ($H=V$), and `Iter S3b` extinction (`M3`). $C_5$ / $W32.3$: certified integer `Realisation` in `C_7^{\boxtimes d}`, $\le \vartheta(G_{\mathrm{conf}}) \approx 1.1265 \times 367^{68}$. | **Prune `S1-A1`** immediately if exact $q=4..6$ CP-SAT fails to beat `1.10708 × 367^{68}` (`3.258840066218353`). |
| **`S1-A2`** (`1–5 min` CPU) | Constructive `Sep10+` (`SepFamily.compose` on `(R40_w26, R75_w26, R55_w26)`): recovers `.O/.H/.V` via `hetGao_P_O_eq` + splits `.N` into `(N_0, N_H, N_V)` inside `hetGao`. | Escapes `1.1265 × 367^{68}` 6-letter $\vartheta(G_{\mathrm{conf}})$ ceiling AND fixes Round 1's invalid `X001..X202` lift catch cleanly inside `LayeredSubstLower.lean`. | **Prune `S1-A2`** if `Sep10+` LP relaxation $< 1.115 \times 367^{68}$ OR exact $q=3..6$ `Code` rate $\le 3.258840066218353$. |
| **`S1-B*`** (`< 10s` CPU + Stage 10 `Rank #1A/B`) | Fixed-bracket `Vec16` (`J_d -> J0` at $d \le 75$) + two-sided self-sustaining `hetGao` ($N/B > 1/2$) + optional `Rank #1B` 5D base (`B+b >= 365`) $\to$ single terminal `S3b -> C2_s3b` / `Sep10+` harvest. | Escapes `Vec16` non-associativity (`Wall 22`), `S3b` cubic decay, and `H_705` `367` freeze (`if Rank #1B hits B+b>=365`). | **Prune `S1-B*`** if fixed-bracket `Vec16` `J_d` upgrades + terminal `S3b->C2_s3b` rate $\le 3.258840066218353$ (and prune `Rank #1B` per Red-Team if `10^{10}` moves + top-100 CP-SAT miss `B+b >= 365`). |
