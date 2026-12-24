# Convocation 6 — Chair T3 (Constructive Combinatorics, Geometry & Equality Theorist)

**Date:** 2026-12-24 · **Chair:** T3 (Post-Move-18 Constructive / Equality Blackboard)  
**Certified Corridor (Unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (log-gap `0.0178903522`). **Both `<` and `=` remain open.**

---

## 1. First-Principles Diagnosis: Why Every Prior Constructive Family Plateaus Near `3.25884`

Every constructive mechanism attempted across Buckets `1–51` hits one of **five distinct structural walls** — and critically, **none** of those walls closes the unknown asymptotic behavior of `Q_H`, high-$k$ `Track W` ($C_5[P^*]$), or genuinely non-periodic / non-parity-2 nonlinear packings in $(\mathbb{R}/3.5\mathbb{Z})^n$:

| Constructive Family | Verified Ceiling / Value | Exact Structural Reason for Plateau | Genuine Ceiling vs. Open Gap |
|---|---:|---|---|
| **Fixed-book / catalytic automata (`S2a`, `S3b`, `hetGao`, `C23`, `H_19`, `zsym0/2`)** | `3.25884075` (`C23`); SDP $\vartheta_w^{1/d_0} \le$ `3.259317` (`H_6`), `3.260016` (`zsym2`) | `Thm T36-2.2` & `Thm T3-5`: `S2a` conserves $367^k$; `S3b` suffers doubly-exponential port exhaustion (`3.258715`); `hetGao` burns `N`-port fuel ($\lambda_{NHV}=340.97 < 367$). `NonPerronBarrier.lean` forbids any finite nonnegative transfer matrix from attaining $\vartheta_7$ (cubic conjugate `-11.5918`). | **Genuine ceiling of fixed-$d_0$ factor banks** (`<= 2.0%` of the gap). |
| **Discrete Bohr sets & linear codes (`u_1`-face, `Q_H`-linear, constacyclic/AG)** | `d=2: 7<10`, `d=3: 28<33`, `d=4: 105<108`, `d=5: 367` unattainable (`7 ∤ 367`) | `Thm T3-1` (`Stage 39`): any discrete $\phi:\mathbb{Z}_7^n\to\mathbb{T}^k$ forces an $\mathbb{F}_7$-linear kernel $L=\ker\phi$ and $7\mid|C|$. `Thm D8-6`: Weil-equidistributed families yield zero Lee-phase bias. Move 18 (`Route B`) shows `core_type_L2` `< 1` on `603/603` at `r=3` and `6/6` through `Y8_neg` (`r=8`, `0.9936`) via non-monotone `g*(w_1,w_2)`. | **Genuine ceiling of periodic linear/Bohr kernels** (does not bind nonlinear sets). |
| **Unperturbed torus lattices, cyclotomic Meyer sets, & period-2 Keller shifts** | Continuous exact-$L_\infty$ lattices `~3.21`; Meyer `2+1` `2.7111`; Haar quantized `7/3 = 2.3333`; period-2 shifts `3.0000` | Half-grid rounding (`M_torus(d) = alpha(C_7^d)`) removes finite-$d$ torus lattice gains. `Cycle 9` Brunn–Minkowski penalizes convex windows by $2^{-m/d}$. `Thm T3-2`: rank-2 norm-$\pm 1$ units flood $\mathbb{Q}(\cos\frac{\pi}{7})$ internal windows (`2.7111 << 3.000` null). `Thm T3-3`: Siegel mean-value gives $(q/3)^n$. `Thm T36-2.4`: **every** period-2 Keller/Mackey/BHMN shift $c(b)=b+s(b\bmod 2)$ leaves **`0` cavities** for all $d \ge 1$. | **Genuine ceiling of unperturbed/period-2/Haar-random geometry** — **open** for period-$\ge 3$ nonlinear dislocations. |
| **Rank-1 boundary-shell quantized lattices (`B_5` and `g=[1,7,...,7^{d-1}]`)** | `B_5 (d=5, M=382)`: `2.5119 -> 3.2579` (`sum_p = 0.17246`); `d=6,7`: `sum_p >= 3.27, 8.23` | `Thm T3-4` (`Stage 39`) + our local check below: `B_5` relies on `7^5 ≡ -1 (mod 382)` placing all `20` bad vectors at $|\delta_j| \in [1.979, 1.997]$ (`G_5` is **bipartite**: `327 K_1 + 26 K_2 + 1 P_3`, so $\Theta(G_5)=\alpha(G_5)=355$ at $\phi=0.01^5$). Even arbitrary `M in [1198,1300]` (`d=6`) and `d=7` rank-1 Korobov blow up (`sum_p >= 3.27`, `8.23`). | **Genuine ceiling of rank-1 cyclic Korobov** (`B_5` is a $d=5$ arithmetic singularity). |
| **`IDel` randomized rounding (Bucket 51, Move 14 `Thm 14-1`)** | $D_{\mathrm{int}}(7,n)^{1/n} \to 3.317667$ (`n=11`: `3.266376 > C23`) | **Critical structural distinction:** $h_1 = [1, 0, W_1, W_2, W_2, W_1, 0]$ puts **100%** of its support on $\{0, \pm 2, \pm 3\}^n$ — the non-edges of the **co-normal product $C_7^{*n}$**, whose *true* maximum independent set is capped at **$\alpha(C_7^{*n}) = 3^n$**! `IDel` proves 2-point positive-definiteness is blind to $\Theta(C_7) < \vartheta(C_7)$, NOT that a real packing approaches $\vartheta_7$ (every real packing with rate $> 3$ **must** place positive pair-mass on `±1` coordinates coupled to protecting `±2, ±3` coordinates). | **Not a constructive LB** — explains why 2-point rounding cannot be converted to an IS. |

**Why the following three targets remain genuinely open:**
1. **`Q_H` (49v, $\vartheta = 5.216755$, exact $\alpha(Q_H^2) = 21$):** Linear subspaces of $Q_H^{\boxtimes m}$ reduce strictly to $\Theta_{\mathrm{lin}}(C_7)$ (`T1_conv5` §1 Q3), and finite $m$ lags badly ($\sqrt{21} = 4.5826$, `22.8%` below $\vartheta$; $7^2\cdot 21 = 1029 < 1120$). Because `Q_H` is a **one-way** equality target ($\Theta(Q_H)=\vartheta(Q_H) \implies \Theta(C_7)=\vartheta(C_7)$), we do **not** propose a `Q_H` linear-code variant here. (Only nonlinear coset unions in $Q_H^{\boxtimes m}$ escape $\Theta_{\mathrm{lin}}$.)
2. **`Track W` ($P^* = C_5[359, 19, 8, 8, 348] \hookrightarrow H_6 \hookrightarrow C_7^{\boxtimes 5}$):** $\vartheta_w(P^*)^{1/5} = \mathbf{3.2589102249 > 3.2588407547}$ (`C23`), yet small-$k$ probes stall at `367.087` (`k=2: 134,753`, `k=3: 49,475,407`). Below (`T3-1`), we prove the **exact closed-form $M\to\infty$ Poisson limit** of $C_5[M, a, b, a, M]$ and expose why small-$k$ heavy-root codes miss the balanced-phase regime completely.
3. **Non-parity-2 nonlinear dislocations on $(\mathbb{R}/3.5\mathbb{Z})^n$:** `Thm T36-2.4` only kills **period-2** shifts $s(b\bmod 2)$. Below (`T3-2`), we exhibit an explicit `d=2` **chiral period-3 shear** that breaks `Thm T36-2.4` immediately (opening `(6,6)` -> `10 = 3^2+1`) and formulate the all-$n$ non-local dislocation + companion-shell test.

---

## 2. Prior-Art Query Receipts (Run Before Finalizing Both Proposals)

| Query Tool & Exact String | Key Hits / Diagnostic Outcome |
|---|---|
| `atlas_query.py --open-seams` | Returned `S1`–`S6` (`S4`: `Q_H` & non-periodic high-$d$ LBs; `S6`: Track M & Track W). |
| `atlas_query.py --search "quotient"` / `"linear"` / `"lattice"` / `"torus"` / `"deletion"` | `Bucket 48` (`Q_H` H3 kill), `Bucket 31` (`S_4` subgroup lattice), `Buckets 20,26,36,39,45,47` (linear/relaxation kills). |
| `atlas_query.py --search "Heisenberg"` / `"bent"` / `"Poisson"` / `"cocycle"` / `"Kerdock"` | `0 bucket(s), 0 open seam(s)` for all five primitives. |
| `archive_search.py "C_5[M,1,1,1,M] OR C5[M OR Tuncel OR Charpenay OR Marton"` | `8` hits confirming $C(C_5, P)$ is open for all non-uniform full-support $P$; `Stage 36 Thm T36-2.3` noted `3 - 2sqrt(2)` numerically at `a=b=1` only. |
| `archive_search.py "2sqrt2 OR 2*sqrt(2) OR 3 - 2*sqrt(2) OR Poisson C5"` | `8` hits (`r3_mechanism_theorist`, `weighted-c5-type-adaptive`); **zero** prior hits on the exact closed-form `L(a, b) = 2a + 2b - 2sqrt(2ab)` theorem or its Poisson coding hypergraph. |
| `archive_search.py "nibble OR absorption OR Keevash OR Keller OR Mackey OR BHMN"` | `8` hits incl. `Stage 36 Thm T36-2.4` (period-2 Mackey/BHMN zero-cavity trap) and `Stage 19 S20-LB2`. |
| `archive_search.py "382 AND (non-rank-1 OR companion OR 7^5 OR cocycle OR polynomial shift)"` | `8` hits (`Stage 39 T3-4`, `seminar4`); **zero** prior hits on chiral period-3 shears escaping `Thm T36-2.4` or general coprime-`M` `g=[1,7,...,7^{d-1}]` `d=6,7` scans. |

---

## 3. Proposal `T3-1` — Exact `C_5[M, a, b, a, M]` Poisson-Limit Balanced-Phase Coding (`Track W -> H_6`)

- **Scope Tag:** **`Asymptotic LB > C23`** (`Track W -> H_6`: attaining $\Theta_w(P^*)^{1/5} > 3.2588407547$ beats `C23` unconditionally, capped at `3.2589102249`; **does NOT directly resolve $\Theta(C_7)$ vs $\vartheta(C_7)$**).
- **Broken Closed Bucket(s) & Assumption(s) (1 sentence):** This escapes `Stage 36 Thm T36-2.2`, `Stage 39 Thm T3-5`, and `W-01` (`weighted-c5-type-adaptive`) by dropping both the fixed-power heavy-root jamming assumption ($k \ll M$ with a word in $\{0,4\}^k$) and the `n=2` fractional-Haemers calibration surrogate, attacking the true $k = \Theta(M)$ heavy-root-free Poisson-limit regime of `C_5[P^*]` directly.

### 3.1 Exact Theorem Proved Here (`proved (written)`, Numerically Verified to $10^{-6}$ at $M = 10^6$)

**Theorem T3-1a (Exact $M \to \infty$ Lovász Limit & Poisson Rates of $C_5[M, a, b, a, M]$).**  
For all $a, b > 0$,
$$L(a, b) \;:=\; \lim_{M \to \infty} \Bigl(\vartheta_w\bigl(C_5[M, a, b, a, M]\bigr) - M\Bigr) \;=\; \begin{cases} a & \text{if } b \le a/2, \\ \mathbf{2a + 2b - 2\sqrt{2ab}} \;=\; a + \bigl(\sqrt{2b} - \sqrt{a}\bigr)^2 & \text{if } a/2 < b < 2a, \\ b & \text{if } b \ge 2a. \end{cases}$$
This curve is **$C^1$-smooth** across both phase boundaries ($b = a/2$ and $b = 2a$) and peaks at $b/a = 1$ with $L(a, a) = (4 - 2\sqrt{2})\,a = (1 + 0.17157288)\,a$. By Euler differentiation of $L(a, b)$, the exact optimal type in the scaling $p^* = (\frac{1}{2} - \frac{L}{2M},\, \frac{\lambda_1}{M},\, \frac{\lambda_2}{M},\, \frac{\lambda_1}{M},\, \frac{1}{2} - \frac{L}{2M}) + O(M^{-2})$ obeys:
$$\lambda_1 = \lambda_3 = a - \sqrt{\frac{ab}{2}}, \qquad \lambda_2 = 2b - \sqrt{2ab}, \qquad 2\lambda_1 + \lambda_2 = L(a, b).$$
*(Proof sketch, verified locally across 7 `(a,b)` pairs at $M=10^6$ with max eigenvalue residual `<= 2.2e-4`, `1.97e-6` at $a=b=1$):* In the symmetric ($3\times 3$ `S`) + antisymmetric ($2\times 2$ `A`) Lovász dual $A = \sqrt{q}\sqrt{q}^\top + B$, set edge multipliers $x = \sqrt{2b/a} - 2$, $y = -M/\sqrt{2ab}$, $z = -1 - \varepsilon/M$ with $\varepsilon = c - a x^2$ (adjusted by $O(1/M)$ so $\lambda_{\max}(A) = M+c$). In $S - (M+c)I$, the $O(M)$ bottom-right block has nullvector $w = (0, 1, -1)/\sqrt{2}$ and eigenvalue $-2M$ on $w_+ = (0,1,1)/\sqrt{2}$. The choice $x = \sqrt{2b/a}-2$ zeroes $e_0^\top S w$ identically, while the Schur complement of $w_+$ at $e_0$ is $a x^2 - 2c + 2b = 4a + 4b - 4\sqrt{2ab} - 2c = 0 \iff c = 2a + 2b - 2\sqrt{2ab}$. At $a=b=1$: $\lambda_1 = 0.292893$, $\lambda_2 = 0.585786$, $L = 1.171573$ (local Euler finite-difference check at $M=10^5$: `l1=0.2949`, `l2=0.5893`, `L=1.1739`).

**Why `C_5[359, 19, 8, 8, 348]` is special:** The asymmetry $M_0 - M_4 = 11 = a_1 - a_3$ creates a **three-way tie** at $\alpha_w = 367$ (`{0,2} = {0,3} = {1,4} = 367`), and **`a_3 = b = 8` sits directly at the peak ratio $b/a_3 = 1.0$** of the $(\sqrt{2b} - \sqrt{a})^2$ excess window! *(As a consistency check, in the symmetric $M\to\infty$ limit, `(a, b) = (19, 8)` gives `excess = 0`, whereas `(13.5, 8)` gives `+0.10612`, and `(8, 8)` gives `+1.37258`.)*

### 3.2 Exact Heavy-Root-Free Construction & Asymptotic Rate Equation

Our local exact checks show why every small-$k$ probe missed $L(a, b)$:
- `k=2` exact MWIS: $\alpha_w(C_5[M,1,1,1,M]^{\boxtimes 2}) = (M+1)^2 + 1$ (`I_2 = {(0,0),(2,4),(4,3),(1,2),(3,1)}`, giving rate $M + 1 + \frac{1}{2M}$).
- `k=3` with **any** heavy root (`(0,0,0)` or `(0,0,4)`): exact `max #M^2-verts = 3` and `max #M^1-verts = 3` (trapped at $(M+1)^3$).
- `k=4`: **all `88`** edge-free 2D linear subspaces of $\mathbb{F}_5^4$ (over all shifts) cap at `I_2^2 = (M^2 + 2M + 2)^2`.
- **Heavy-root-free jump at `k=3`:** Dropping $\{0,4\}^3$ completely, the exact `6`-word set `{(0,0,1),(0,1,4),(1,4,4),(3,0,0),(4,3,0),(4,4,3)}` achieves **`2k = 6` words of weight $M^{k-1}$** (`2x` the heavy-root cap!), generalizing to all $k$ via the paired families $\mathcal{F}_A = \{(1\text{ on }A,\; 4\text{ on }A^c)\}$ and $\mathcal{F}_B = \{(3\text{ on }B,\; 0\text{ on }B^c)\}$ (compatible iff $A \cap B \neq \emptyset$).

**Exact Poisson-Limit Construction:** Fix $t > 0$ and block length $k = t M$. Pack triples $(S_1, S_2, S_3, h)$ with disjoint light supports $S_1, S_2, S_3 \subset [k]$ of sizes $(t\lambda_1, t\lambda_2, t\lambda_1)$ (total $r = t L(a,b)$) and heavy strings $h \in \{0,4\}^{[k]\setminus S}$ using the exact separation condition (at least one coordinate has `2` vs `{0,4}`, `1` vs `3`, `1` vs `4`, or `3` vs `0`). Define the Poisson-limit capacity:
$$\mathcal{C}_P(a, b) \;:=\; \limsup_{M \to \infty}\Bigl(\Theta_w\bigl(C_5[M, a, b, a, M]\bigr) - M\Bigr) \;\le\; L(a, b), \qquad \Theta_w\bigl(C_5[M, a, b, a, M]\bigr) = M + \mathcal{C}_P(a, b) + o(1).$$
Comparing required code size $N_{\mathrm{req}} = (e M)^r$ (for $a=b=1$) against the union-support count $\binom{tM}{r} \approx (eM/L)^r$ shows the **exact combinatorial density requirement**:
$$\frac{N_{\mathrm{req}}}{\binom{tM}{r}} \;=\; L(a, b)^r \;=\; \mathbf{1.171573^r} \qquad (\text{vs. } 1^r \text{ for trivial } \{0,2\}^k)!$$
Thus any mixed-`{1,2,3}` family packing $> 1.0^r$ compatible codewords per union support $S$ yields $\mathcal{C}_P(1,1) > 1$ — directly testing whether `C_5[P^*]` achieves $\Theta_w > 367.55$ (beating `C23`!).

### 3.3 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local Test)
- **Test:** Compute exact heavy-root-free MWIS (and balanced-type random-greedy/CP-SAT) on $C_5[2, 1, 1, 1, 2]^{\boxtimes k}$ for $k = 4, 5$ (exact $\vartheta_w = 3.196558$, $\vartheta_w^4 = 104.4071$, $\vartheta_w^5 = 333.7434$ vs. $I_2^2 = 100$, $I_2^2(M+1) = 300$) AND on the `{1,2,3}`-mixed Poisson hypergraph on `[k]` for `k = 6..12, r = 2..3` (asking whether the max independent set per union support strictly exceeds `1.0^r` exponentially in `r`).
- **Verdict Criterion:** **Win** if $\alpha_w(C_5[2,1,1,1,2]^k)^{1/k} > \sqrt{10} = 3.162278$ (or the `r`-light hypergraph achieves $> c^r$ with $c > 1$, pointing directly to `Theta_w(P^*)^{1/5} > 3.258841`). **Clean kill** (for the Poisson-limit excess hypothesis — sealing `H_6` below `C23`!) if every mixed-`{1,2,3}` packing over $S_1 \sqcup S_2 \sqcup S_3$ with $r = t\cdot 1.17$ stays bounded by $O(1)\cdot\binom{tM}{r}$ across growing $t$, which would pinpoint the exact *non-$\vartheta$ Vrana spectral gap* `C(C_5, p*) < lambda(C_5, p*)`.

---

## 4. Proposal `T3-2` — Non-Parity-2 Chiral Staircase Dislocations on $(\mathbb{R}/3.5\mathbb{Z})^n$ (Escaping `Thm T36-2.4` & `IDel`)

- **Scope Tag:** **`Unrestricted Theta(C_7) = vartheta`** (or **`Asymptotic LB > C23`** if rate saturates strictly inside `(3.258841, 3.317667)`).
- **Broken Closed Bucket(s) & Assumption(s) (1 sentence):** This breaks `Stage 36 Thm T36-2.4`'s period-2 parity assumption ($s(b) = s(b\bmod 2)$), `Stage 39 Thm T3-1`'s linear-kernel assumption ($\ker\phi \neq 0$), and `Stage 39 Thm T3-4`'s single-generator cyclic assumption ($g = [1, 7, \dots, 7^{d-1}]$), while escaping `Bucket 51 IDel` by enforcing genuine $\{0, \pm 1, \pm 2, \pm 3\}$-supported independent sets rather than $C_7^{*n}$-supported 2-point autocorrelations.

### 4.1 Local Discovery Breaking `Thm T36-2.4` & Exact Construction

Mapping the base $3^n$-cube grid in $(\mathbb{R}/3.5\mathbb{Z})^n$ to $\{0, 2, 4\}^n \subset \mathbb{Z}_7^n$ via half-grid rounding, define the **non-parity-2 nonlinear dislocation family**:
$$c_\psi(b) \;:=\; \bigl(2b + \psi(b)\bigr) \bmod 7, \qquad b \in \{0, 1, 2\}^n, \qquad \psi : \{0, 1, 2\}^n \to \{0, 1\}^n,$$
subject to $d_{\mathrm{Lee},7}(c_\psi(b), c_\psi(b')) \ge 2$ for all $b \neq b'$. Define the **open cavity graph**:
$$\mathcal{C}_{\mathrm{cav}}(\psi) \;:=\; \bigl\{x \in \mathbb{Z}_7^n \setminus c_\psi(\{0,1,2\}^n) \;:\; \forall b \in \{0,1,2\}^n,\;\max_i d_{\mathrm{Lee},7}(x_i, c_\psi(b)_i) \ge 2\bigr\}.$$

- **Exact `d=2` Proof That Period-3 Breaks `Thm T36-2.4` (Verified Locally):**  
  Exhausting all `64` binary maps $f_0, f_1 : \{0,1,2\} \to \{0,1\}$ in the chiral shear $c(b_0, b_1) = (2b_0 + f_0(b_1),\; 2b_1 + f_1(b_0)) \bmod 7$ yields the unique optimal pair $f_0 = (0,0,1), f_1 = (1,0,0)$:
  $$b_0=0: \{(0,1),(0,3),(1,5)\}, \qquad b_0=1: \{(2,0),(2,2),(3,4)\}, \qquad b_0=2: \{(4,0),(4,2),(5,4)\},$$
  which **immediately opens the exact cavity `(6, 6)`** — yielding $9 + 1 = 10 = \alpha(C_7^{\boxtimes 2})$ (`Thm T36-2.4` gives `0` cavities for every period-2 shift at every $d$).
- **Why 1-neighbor cyclic stencils fail at `d=3` (Verified Locally):** Exhausting all `512` triples $(f_0, f_1, f_2)$ of 1-neighbor period-3 shifts $c_i = 2b_i + f_i(b_{i+1}) \bmod 7$ gives `0` cavities at `d=3`, and `{0,2,5}` + cyclic $f \in \{-1,0,1\}$ and mod-3 sum shifts `(b_{i+1}+b_{i+2}) mod 3` also give `0` cavities at `d=3`. Thus opening growing-density cavities in $n \ge 3$ **provably requires range-$\ge 2$ non-local shears** (e.g., $\psi_i(b) = f_i(b_{i+1}, b_{i+2})$ or **coupled block-shears** pairing internal `d=2` chiral shears with rare cross-block boundary bits triggered on $b_j \in \{0,2\}$).
- **Exact Asymptotic Rate Equation:**
  $$R(\psi) \;:=\; \lim_{n \to \infty} \Bigl(3^n + \alpha\bigl(C_7^{\boxtimes n}[\mathcal{C}_{\mathrm{cav}}(\psi)]\bigr)\Bigr)^{1/n} \;=\; 3 \cdot \lim_{n \to \infty} \Bigl(1 + \frac{\alpha(\mathcal{C}_{\mathrm{cav}}(\psi))}{3^n}\Bigr)^{1/n}.$$
  Clearing `C23` (`3.258841`) requires $\alpha(\mathcal{C}_{\mathrm{cav}}(\psi))^{1/n} > 3.258841$ (cavity ratio $> 1.08628^n$; reaching $\vartheta_7$ requires $> 1.10589^n$). Note the crucial **companion boundary-shell dual** (`non-rank-1` escape from `Thm T3-4`): pair this with sparse non-cyclic congruence lattices $\Lambda_n = \mathbb{Z}^n / A_n \mathbb{Z}^n$ ($A_n = 7I_n - P_n$, $|\det A_n| = M_n \approx c^n$) obeying the exact quantization survival condition $\sum_{\delta \in \Lambda_n \setminus \{0\}} P_{\mathrm{quant}}(\delta) < 2\eta$ (since our local check proved rank-1 `g=[1,7,...,7^{d-1}]` already collapses to `sum_p >= 3.27` at `d=6` and `>= 8.23` at `d=7`).

### 4.2 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local Test)
1. **Range-2 cavity-growth falsifier (`d = 3, 4`):** On `d = 3` (`27` base pts, `343` torus pts) and `d = 4` (`81` base pts, `2,401` torus pts), optimize $\psi_i(b) \in \{0, 1\}$ over **2-neighbor** chiral stencils $f_i(b_{i+1}, b_{i+2})$ (and coupled pairs of `d=2` chiral shears at `d=4` with cross-block trigger bits) via fast SAT/CP-SAT or local flip search.
   - **Win condition:** Cavity ratio `alpha(C_cav(psi)) / 3^d` grows strictly faster than `(3.25884/3)^d` (`d=2: 1/9 = 0.111` -> `d=3: >= 6/27 = 0.222` -> `d=4: >= 27/81 = 0.333`, i.e., recovering `33` and `108` via an explicit recursive rule $\psi_n$!).
   - **Clean kill:** If **every** unit-amplitude dislocation $\psi \in \{0,1\}^d$ (range $\ge 2$) produces strictly sub-exponential cavity growth `alpha(C_cav) <= O(1.05^d)` (or `0` cavities beyond `d=2`), that proves a **generalized `T36-2.4` no-go**: any $\vartheta$-approaching nonlinear construction in $\mathbb{Z}_7^n$ must deform $\{0,2,4\}^n$ by shift amplitude $\ge 2$ (leaving the $L_\infty$-radius-1 neighborhood of every product grid completely).
2. **Non-rank-1 companion `sum_p` falsifier (`d = 6, 7`):** Evaluate exact `sum_p` for sparse non-cyclic $A_d = 7I_d - P_d$ ($|\det A_d| \in [1198, 1300]$ at `d=6`, `[4000, 4200]` at `d=7`). If `sum_p >= 2` uniformly, `B_5` (`0.17246`) is certified as an isolated $d=5$ arithmetic coincidence rather than an infinite boundary-shell family.

---

## 5. Summary Matrix (Zero Finite-Power Trophy Drift)

| ID | Scope Tag | Core Mechanism | Broken Wall(s) | `< 10 s` Falsifier |
|---|---|---|---|---|
| **`T3-1`** | `Asymptotic LB > C23` (`Track W -> H_6`) | Exact $L(a,b) = 2a+2b-2\sqrt{2ab}$ Poisson-limit heavy-root-free coding (`1.171573^r` per union support) | `T36-2.2`, `T3-5`, `W-01` small-$k$ heavy-root jamming | Exact `C_5[2,1,1,1,2]^{4,5}` vs `I_2^2=100` & mixed-`{1,2,3}` `r`-light hypergraph density $> 1^r$ |
| **`T3-2`** | `Unrestricted Theta(C_7) = vartheta` / `Asymptotic LB > C23` | Range-$\ge 2$ non-parity-2 chiral dislocations $c_\psi(b) = (2b+\psi(b))\bmod 7$ + non-rank-1 companion `sum_p` shell | `T36-2.4` (period-2), `T3-1` (linear kernel), `T3-4` (rank-1), `B51` (`IDel` $C_7^{*n}$ support) | Range-2 $\psi$ cavity ratio at `d=3,4` (`>= 6/27, 27/81`) & non-cyclic `A_d = 7I-P` `sum_p < 2` at `d=6,7` |
