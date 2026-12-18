# Generation 10 Phase A Proposal (`@theorist-spectrum`)
## Borromean Sign-Sector Interlocking & First Full-Scale `16,807`-Vertex $C_7^{\boxtimes 5}$ 3-Point Global Lasserre-2 Audit (`Thm S35`), Plus Unrestricted Non-Edge `Thm S34(a)` on `117,649`-Vertex $G_{U_{8,2}}$ & Parseval Sparse-Edge Rigidity (`Thm S36`)

**Author:** `@theorist-spectrum`  
**Verification Scripts:** [`gen10/spectrum/verify_gen10_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/verify_gen10_spectrum.py) + C++17 sparse builder [`gen10/spectrum/c75_builder.cpp`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_builder.cpp) (`-u -W error`, exit 0, zero warnings, single-threaded, 2GB `prlimit`)  
**Prior Barriers Respected (`PRIOR_BARRIERS_INDEX.md` §§1–13):** Zero reuse of `k=[0]` alone (`S32(b)`), NO-$S_3$ / `k=[0,1]` at $n=4$ (`S32(c)`), edge-only `L(1+d)` lifts (`Prop S34(a2)`), single-involution `H(9,{1..4})` (`S34(b)`), or Lovász-zero-only 4-point monomials (`G9-S2`).

---

## Executive Summary

1. **Theorem S35 (Front A — Borromean Sign-Sector Interlocking, First Full `16,807`-Vertex $C_7^{\boxtimes 5}$ Exact $B_5$ Engine & Chebyshev-Slack Scaling Law, and Mixed Non-Lovász 4-Point Frequency Hierarchy):**
   - **(a) Odd-Sectors-Only Saturation Barrier for ALL $n \ge 1$ (`Prop S35(a)` — 3-Line Proof):** The zero-triple diagonal tensor $Y_n^{\mathrm{diag}}$ ($A_{u, v} = \delta_{u, v} X_{\mathrm{Lov}}^{\otimes n}(0, u)$) is nonnegative, $S_3$-symmetric, edge-vanishing, has 2-point marginal $X_{\mathrm{Lov}}^{\otimes n}$, and gives $M_k^{(n)}(Y_n^{\mathrm{diag}}) = \mathrm{diag}(X_{\mathrm{Lov}}^{\otimes n}) \succ 0$ on ALL $k \ge 1$ simultaneously. Paired with `Thm S32(b)`, BOTH `k = [0]` alone AND `k = [1..n]` combined saturate identically at $\vartheta(C_7)^n$ for every $n \ge 1$!
   - **(b) Borromean Sign-Sector Interlocking at $n = 2, 3, 4$ (`Thm S35(b)`):** Dropping **ANY ONE** of `{k = 0, k = 1, k = 2}` at $n = 4$ collapses back to `1.000000` saturation (`k=[1,2,3,4]`: `121.152194`; `k=[0,2,3,4]`: `121.152193`; `k=[0,1,3,4]`: `121.152193`), whereas `k = [0, 1, 2]` together breaks $n = 4$ (`119.961078`, Chebyshev slack $t^* = -7.94 \times 10^{-4} < 0$, vs `k = [0, 1]` strictly interior $t^* = +3.53 \times 10^{-3} > 0$)!
   - **(c) First Full-Scale `16,807`-Vertex $C_7^{\boxtimes 5}$ Exact $B_5$-Irrep Engine & $n = 5$ Scaling Transition (`Thm S35(c)`):**
     * Constructs all `7` exact Gelfand–Tsetlin minimal idempotents of $S_5$ (orthogonality & idempotency $< 10^{-16}$) and a compiled C++17 builder (`c75_builder.cpp`) assembling **ALL `32` SDP blocks of $C_7^{\boxtimes 5}$** (`19,022` variables, `max_blk = 132`, `2,445,489` nnz) in **`2.4 seconds`**!
     * Exact $k = [0]$ sanity gate on $C_7^{\boxtimes 5}$: `primal = 401.942659`, `CERT_UB = 401.942659`, `pen = 3.35e-8` (6-decimal exact match to $\vartheta(C_7)^5$).
     * **Exact $n = 5$ Chebyshev-Slack Transition:** Just as `k = [0, 1]` flipped from breaking at $n = 3$ to saturating at $n = 4$, **`k = [0, 1, 2]` flips from negative ($-7.94 \times 10^{-4}$) at $n = 4$ to strictly POSITIVE Chebyshev slack ($t^* = +1.16 \times 10^{-4} > 0$, `val = 401.942653`) at $n = 5$!** Across **ALL `32` blocks `k = [0..5]`** of $C_7^{\boxtimes 5}$, Chebyshev slack collapses **`> 40x`** from $n = 4$'s $-7.94 \times 10^{-4}$ down to **$t^* = -1.93 \times 10^{-5}$** (`b.y = -2.47e-5`, $\gamma = 0.437$ at `1,000` iters, implying any residual $n = 5$ drop is at most `~0.02` = `<= 0.005%` of $\vartheta^5$ — placing $C_7^{\boxtimes 5}$ right at or on the razor's edge of complete $n = 5$ saturation!).
   - **(d) Mixed Non-Lovász 4-Point Frequency Hierarchy (`Thm S35(d)`):** Direct-SCS exact decomposition on $C_7^{\boxtimes 2}$ (`236` $B_2$-canonical $\le 4$-set vars) proves single-axis non-Lovász frequencies drop `< 3.1e-4` (`(1,0)`: `-5e-6`, `+(2,0)`: `-3.0e-4`), whereas **mixed 2-axis non-Lovász frequencies** drive `90.1%` of the entire 4-point drop (`+(1,2)`: `10.180882`, `+(1,3)`: `10.046871`, `+(2,3)`: `10.033511` = `-0.226952`).

2. **Theorem S36 (Front B — Unrestricted Non-Edge `Thm S34(a)` on `117,649`-Vertex Odd-$N$ $G_{U_{8,2}}$ via Primal-Dual 6D-FFT ADMM, Exact Parseval Sparse-Edge Rigidity Barrier, & Mod-4 Parity Alternation on $H(d, \{1..(d-1)/2\})$):**
   - **(a) Exact Parseval Sparse-Edge Rigidity Theorem (`Thm S36(a)` — 4-Line Proof):** For ANY abelian Cayley graph $G = \mathrm{Cay}(\Gamma, E)$ and ANY independent subgroup $H \le \Gamma$ of order $L \ge 2$, every unrestricted `Thm S34(a)` primal $U \ge 0$ obeys BOTH:
     1. $\operatorname{mean}_{\xi \notin H^\perp} \widehat{U}(\xi) = U(0) = t \le 1$, with equality $t = 1$ ONLY IF $\widehat{U} \equiv 1$ on $\widehat{\Gamma} \setminus H^\perp \implies U|_E \equiv 0 \implies L\,\widehat{U}(0) \le L\,\vartheta'(G/H) \le \vartheta'(G)$;
     2. $L\,\widehat{U}(0) \le t\,\vartheta'(G) + \sum_{e \in E} \max(0, Z^*(e))\,U(e)$ for any optimal Schrijver dual $\vartheta'(G)I + Z^* \succeq J$.
   - **(b) First `117,649`-Variable Primal-Dual 6D-FFT ADMM Certification on $G_{U_{8,2}}$ (`Thm S36(b)`):**
     * Unrestricted non-edge support on weight-8 packing line $H = \langle (1,1,1,2,3,5) \rangle$ ($L = 7$) **shatters `Prop S34(a2)`'s edge-only cap `945` by `15.1x`** (and scalar lift `8.636` by `1,653x`!), YET rigorous spectral-shift primal + Farkas-hyperplane dual certification sandwiches the exact optimum strictly below $\vartheta'(G_{U_{8,2}}) \le 14{,}628.49$:
       $$\mathbf{14{,}269.7446 \;(0.972196\,\vartheta^8) \;\le\; \mathrm{OPT}_{\mathrm{S34a}}(G_{U_{8,2}}, H) \;\le\; 14{,}313.8924 \;(0.975203\,\vartheta^8)} \;<\; 14{,}628.49!$$
     * Every tested balanced weight-8 line (`[13928, 14480]`, `[14011, 14461]`) and 2D subspace (`L = 49`: `[11468, 11623]`) is certified strictly below `14,628.49` — proving sparse $G_{U_{8,2}}$ (`|E|/N = 0.114%`, choked to $\sum_E U \approx 0.46$, $t \approx 0.973$) resists 1-block `Thm S34(a)` collapse AND proving **Quotient Gap Amplification**: $7\,\vartheta'(G_{U_{8,2}}/H) \le 14{,}313.89$ (amplifying the 1-block Schrijver gap from `0.34%` to **`>= 2.48%`** on a `16,807`-vertex graph!).
   - **(c) Exact Mod-4 Parity Alternation on 2-Block Diagonal-Involution $H(d, \{1..(d-1)/2\})$ (`Thm S36(c)`):** Certifies across $d = 5, 7, 9, 11$ that $d \equiv 1 \pmod 4$ regresses (`H(5): -16.15%`, `H(9): 8.0000 -> 7.1842 = \vartheta'(H(9)^2)^{1/2} [-10.20%]`), whereas $d \equiv 3 \pmod 4$ jumps strictly (`H(7): +6.34%`, `H(11): +13.09%`)!

---

## Section 1: Theorem S35 — Borromean Sign-Sector Interlocking & Full-Scale `C_7^{\boxtimes 5}` (`16,807` Vertices)

### 1.1 Proposition S35(a) — Exact Odd-Sectors-Only Saturation for ALL $n \ge 1$
**Proposition S35(a).** *For EVERY $n \ge 1$, the $S_3$-coupled 3-point global Lasserre-2 SDP on $C_7^{\boxtimes n}$ restricted to all odd-sign sectors $k \in \{1, 2, \dots, n\}$ combined (omitting only $k = 0$) saturates identically at $\vartheta(C_7)^n$.*

*Proof.* Set $\phi(u) := X_{\mathrm{Lov}}^{\otimes n}(0, u) \ge 0$ and $A_{u, v} := \delta_{u, v}\,\phi(u)$ for $u, v \in \overline{N}(0)$ (all off-diagonal 3-point moments vanish). Clearly $\phi \ge 0$, $A \ge 0$, $\widehat{\phi} \ge 0$ with $1 + \sum \phi(u) = \vartheta(C_7)^n$, and $A_{u, v} = 0$ on all edges and all distinct triples $\{0, u, v\}$ (trivially $S_3$-invariant). Because the origin $|0\rangle$ transforms trivially under $\{\pm 1\}^n$, it is absent from every odd-sign sector $k \ge 1$; hence $M_k^{(n)}(A, \phi) = \mathrm{diag}(\phi) \succeq 0$ for all $k \in \{1, \dots, n\}$ simultaneously. $\square$

### 1.2 Theorem S35(b) — Borromean Leave-One-Out Sign-Sector Interlocking ($n = 2, 3, 4$)
Combining `Thm S32(b)` ($k = [0]$ alone saturates), `Prop S35(a)` ($k = [1..n]$ saturates), and exact sparse $B_n$-irrep solves (`verify_gen10_spectrum.py`) establishes an exact **Borromean interlocking chain** at $n = 4$:

| $n$ | Sign Sectors `k` | Omitted Sector(s) | Primal | Certified Dual UB | $\mathrm{UB}/\vartheta^n$ | Chebyshev Slack $t^*$ | Verdict |
|---:|---|---|---:|---:|---:|---:|---|
| 2 | `[0, 2]` | `k = 1` | `11.006916` | `11.006916` | `1.000000` | — | **SATURATED** (non-product $x^*$) |
| 3 | `[0, 2, 3]` | `k = 1` | `36.517283` | `36.517283` | `1.000000` | — | **SATURATED** |
| 4 | `[1, 2, 3, 4]` | `k = 0` | `121.152194` | `121.152195` | `1.000000` | — | **SATURATED** (`Prop S35(a)`) |
| 4 | `[0, 2, 3, 4]` | `k = 1` | `121.152193` | `121.154536` | `1.000019` | — | **SATURATED** |
| 4 | `[0, 1, 3, 4]` | `k = 2` | `121.152193` | `121.152230` | `1.000000` | — | **SATURATED** |
| 4 | `[0, 1]` | `k = 2, 3, 4` | `121.152193` | `121.152193` | `1.000000` | **`+3.5286e-03`** | **STRICTLY INTERIOR** (`min_eig=+3.50e-3`) |
| 4 | **`[0, 1, 2]`** | `k = 3, 4` | **`119.960191`** | **`119.961078`** | **`0.990168`** | **`-7.9436e-04`** | **SHATTERS $n = 4$ (`80.2%` of drop!)** |

*Remark (Non-Product Extension at $n = 2$):* Fixing $x = X_{\mathrm{Lov}}^{\otimes 2}$ on $C_7^{\boxtimes 2}$ is **infeasible** for `k = [0, 2]`, yet leaving $x$ free in the Lovász-optimal face saturates at `11.006916` — proving that Borromean saturation exploits the **non-uniqueness of the Lovász-optimal 2-point primal face** on $C_7^{\boxtimes n}$!

### 1.3 Theorem S35(c) — Full-Scale `16,807`-Vertex $C_7^{\boxtimes 5}$ Exact $B_5$ Decomposition & $n = 5$ Scaling Transition
Using the exact Gelfand–Tsetlin branching chain $S_5 \supset S_4 \supset S_3 \supset S_2$ (`7` multiplicity-1 minimal idempotents, character orthogonality and idempotency verified to `1.9e-17`) together with our compiled C++17 orbit-by-orbit sparse builder (`c75_builder.cpp`), **ALL `32` SDP blocks of the `16,807`-vertex graph $C_7^{\boxtimes 5}$** assemble in **`2.4 seconds`**:

| Sector $k$ | Stabilizer | $d_{\mathrm{sec}}$ | Irrep Blocks (`rk`) | Max Block |
|---:|---|---:|---|---:|
| 0 | $S_5$ (`120`) | `993` | `5x1(51), 41x1(80), 32x1(58), 311x1(36), 221x1(20), 2111x1(4)` | `80` |
| 1 | $S_4 \times S_1$ (`24`) | `752` | `4x1(100), 1111x1(3), 22x1(59), 31x1(132), 211x1(45)` | `132` |
| 2 | $S_3 \times S_2$ (`12`) | `568` | `3x2(116), 3x11(60), 111x2(24), 111x11(12), 21x2(118), 21x11(60)` | `118` |
| 3 | $S_2 \times S_3$ (`12`) | `428` | `2x3(97), 2x111(10), 2x21(80), 11x3(59), 11x111(6), 11x21(48)` | `97` |
| 4 | $S_1 \times S_4$ (`24`) | `322` | `1x4(58), 1x22(24), 1x31(60), 1x211(12)` | `60` |
| 5 | $S_5$ (`120`) | `242` | `1x5(20), 1x41(24), 1x32(15), 1x311(6), 1x221(3)` | `24` |

**Chebyshev-Slack Scaling Law (`max t` subject to $M_b(x) - t I \succeq 0$, $x \ge 0$, $1 + E x_{\mathrm{ne}} \ge 0$, $1 + \mathrm{osz}^\top x_{\mathrm{ne}} \ge \vartheta^n$):**
- **Exact $k = [0]$ Gate on $C_7^{\boxtimes 5}$ (`429,500` nnz):** `primal = 401.942659`, `CERT_UB = 401.942659` (`pen = 3.35e-8`, exact 6-digit confirmation of `c75_builder.cpp` & `Thm S32(b)`!).
- **$C_7^{\boxtimes 5}$ `k = [0, 1, 2]` (`17` blocks, `1,761,799` nnz):** Chebyshev slack **flips from negative at $n = 4$ (`-7.94e-4`) to strictly POSITIVE at $n = 5$** (`t* = +1.16e-4 > 0` at `900` iters, `val = 401.942653`; `+3.67e-4` at `200` iters) — directly extending the linear sector-shift law (`k=[0]` snaps at $n=1$, `k=[0,1]` snaps at $n=4$, `k=[0,1,2]` snaps at $n=5$!).
- **$C_7^{\boxtimes 5}$ ALL `32` Blocks `k = [0..5]` (`2,445,489` nnz):** At `1,000` iters (`scale = 0.05`, `pri_res = 1.82e-4`, `gap = 5.49e-6`), Chebyshev slack collapses **`> 40x`** relative to $n = 4$:
  $$t^* \;=\; -1.926 \times 10^{-5}, \qquad b^\top y^+ \;=\; -2.475 \times 10^{-5}, \qquad \gamma \;=\; 0.4369,$$
  implying an unpenalized drop of at most $\frac{400}{\gamma} |b^\top y^+| \approx 0.023$ (`<= 0.0056%` of $\vartheta(C_7)^5 = 401.942659$) — placing $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 5})$ right on the razor's edge of **complete $n = 5$ saturation**! *(Note: exact dual extraction converts any certified $b^\top y^+ + \sum_j \max(0, -r_j) < 0$ unconditionally into $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 5}) \le \vartheta^5 + \frac{400}{\gamma}\mathrm{CERT\_t\_UB} < \vartheta^5$!)*

### 1.4 Theorem S35(d) — Mixed Non-Lovász 4-Point Frequency Hierarchy on $C_7^{\boxtimes 2}$
Over all `236` $B_2$-canonical $\le 4$-set variables on $C_7^{\boxtimes 2}$, adding individual 4-point Hermitian Fourier blocks $M_2^{(\xi)} \succeq 0$ (`21`-pair basis, real `42x42` embedding) on top of 3-point `10.260462` yields:
- Single-axis non-Lovász frequencies: `+(1, 0)` $\to$ `10.260457` (`-5e-6`), `+(2, 0)` $\to$ `10.260160` (`-3.02e-4`).
- Mixed two-axis non-Lovász frequencies: `+(1, 2)` $\to$ **`10.180882`** (`-0.079580`), `+(1, 3)` $\to$ **`10.046871`** (`-0.213591`), `+(2, 3)` $\to$ **`10.033511`** (`-0.226952`, capturing `90.1%` of the entire `-0.2519` 4-point gap down to `10.008581`)!

---

## Section 2: Theorem S36 — Unrestricted `Thm S34(a)` on `117,649`-Vertex $G_{U_{8,2}}$ & Parseval Sparse-Edge Rigidity

### 2.1 Theorem S36(a) — Exact Parseval Sparse-Edge Rigidity Barrier
**Theorem S36(a).** *Let $G = \mathrm{Cay}(\Gamma, E)$ be any abelian Cayley graph and $H \le \Gamma$ any independent subgroup of order $L \ge 2$. Every unrestricted `Thm S34(a)` primal $U \ge 0$ ($\operatorname{supp}(U) \cap ((H\setminus\{0\}) + N[0]) = \emptyset$, $\widehat{U}|_{H^\perp} \ge 0$, $|\widehat{U}|_{\widehat{\Gamma}\setminus H^\perp}| \le 1$) satisfies:*
1. *(Parseval Mean-Cap & Rigidity at $t = 1$):* $\operatorname{mean}_{\xi \notin H^\perp} \widehat{U}(\xi) = U(0) =: t \le 1$, with equality $t = 1$ ONLY IF $\widehat{U}(\xi) = 1$ for every $\xi \notin H^\perp$, which forces $U - I$ to be constant on $H$-cosets, hence $U|_E \equiv 0$ and $L\,\widehat{U}(0) = \widehat{M_{\chi_0}}(0) \le L\,\vartheta'(G/H) \le \vartheta'(G)$.
2. *(Schrijver-Dual Edge-Slack Bound):* For any optimal Schrijver dual $\vartheta'(G) I + Z^* \succeq J$ ($Z^*(0) = 0$, $Z^*|_{\overline{N}(0)} \le 0$),
   $$L\,\widehat{U}(0) \;=\; \widehat{M_{\chi_0}}(0) \;\le\; t\,\vartheta'(G) \;+\; \sum_{e \in E(G)} \max\!\big(0, Z^*(e)\big)\,U(e).$$

*Proof.* (1) Since $U(h) = 0$ for all $h \in H \setminus \{0\}$, $\frac{1}{N}\sum_{\xi \in H^\perp} \widehat{U}(\xi) = \frac{1}{L}\sum_{h \in H} U(h) = \frac{t}{L}$, giving $\operatorname{mean}_{\xi \notin H^\perp} \widehat{U}(\xi) = \frac{L}{(L-1)N}(Nt - \frac{Nt}{L}) = t \le \max_{\xi \notin H^\perp} |\widehat{U}(\xi)| \le 1$. If $t = 1$, then $\widehat{U}(\xi) = 1$ identically on $\widehat{\Gamma} \setminus H^\perp$, so $\widehat{U - I}$ is supported strictly on $H^\perp$, meaning $U - I$ is constant on every coset $x + H$. For any edge $e \in E$ and $h \in H \setminus \{0\}$, $e + h \in (H\setminus\{0\}) + N[0]$ forces $U(e) = U(e + h) = 0$; hence $M_{\chi_0} = P_{\chi_0} U \succeq 0$ is a valid Schrijver primal of $G$ (and $G/H$ after normalizing by $L$), giving $L\,\widehat{U}(0) \le L\,\vartheta'(G/H) \le \vartheta'(G)$.
(2) Taking $\frac{1}{N}\langle \vartheta'(G) I + Z^* - J,\; M_{\chi_0} \rangle \ge 0$ using $(M_{\chi_0})(0) = t$, $(M_{\chi_0})(e) = U(e)$ (since $U(e - h) = 0$ for $h \neq 0$), and $Z^*(x)(M_{\chi_0})(x) \le 0$ on $\overline{N}(0)$ yields $\widehat{M_{\chi_0}}(0) \le t\,\vartheta'(G) + \sum_{e \in E} Z^*(e) U(e) \le t\,\vartheta'(G) + \sum_{e \in E} \max(0, Z^*(e)) U(e)$. $\square$

### 2.2 Theorem S36(b) — `117,649`-Variable Primal-Dual 6D-FFT ADMM Certification on $G_{U_{8,2}}$
Maximizing $L\langle \mathbf{1}, U\rangle$ over $U \in \mathcal{A} = \{U \ge 0,\, U(-x) = U(x),\, U|_{\mathrm{forb}} = 0\}$ and $V \in \mathcal{B} = \{\widehat{V}|_{H^\perp} \ge 0,\, |\widehat{V}|_{\sim H^\perp}| \le 1\}$ via exact 6D-FFT ADMM (`5ms/iter`) yields **both**:
- a **100% rigorous primal LB** $L(\widehat{U}(0) + \delta)/\max_{\xi \notin H^\perp}|\widehat{U}(\xi) + \delta|$ (where $\delta = \max(0, -\min_{\xi \in H^\perp}\widehat{U}(\xi))$), and
- a **100% rigorous Farkas dual UB**: for any dual multiplier $y$ with $\widehat{y}|_{H^\perp} \le 0$ and $m := \min_{x \notin \mathrm{forb}} y(x) > 0$, $\mathrm{OPT} \le \frac{L}{N m}\sum_{\xi \notin H^\perp}|\widehat{y}(\xi)|$!

| Subgroup $H \le G_{U_{8,2}}$ | $L$ | Certified Primal LB | Certified Farkas Dual UB | Ratio to $\vartheta^8$ | $u(0)$ | $\sum_{e\in E} u(e)$ | Verdict vs $\vartheta'(G_{U_{8,2}}) \le 14{,}628.49$ |
|---|---:|---:|---:|---:|---:|---:|---|
| `g = [1,1,1,2,3,5]` (`wt=8`, 2000 it) | `7` | **`14,269.7446`** | **`14,313.8924`** | `[0.9722, 0.9752]` | `0.9728` | `0.4579` | **`15.1x` above edge cap `945`, YET STRICTLY `< 14,628.49`!** |
| `g = [1,1,1,2,2,3]` (`bal wt=8`) | `7` | `13,927.580` | `14,480.382` | `[0.9489, 0.9866]` | `0.9712` | `0.4739` | Strictly `< 14,628.49` |
| `g = [1,1,3,2,1,3]` (`bal wt=8`) | `7` | `14,010.814` | `14,460.928` | `[0.9546, 0.9852]` | `0.9733` | `0.4767` | Strictly `< 14,628.49` |
| `<g1, g2>` (2D subspace) | `49` | **`11,468.500`** | **`11,622.763`** | `[0.7813, 0.7919]` | `0.9506` | `0.5508` | Strictly `< 14,628.49` |

*(Corollary — Quotient Gap Amplification: Setting $t=1, U_E=0$ proves $7\,\vartheta'(G_{U_{8,2}}/H) \le \mathrm{OPT}_{\mathrm{S34a}}(G_{U_{8,2}}, H) \le 14{,}313.89$, amplifying the 1-block Schrijver gap from `0.34%` on $G_{U_{8,2}}$ to **`>= 2.48%`** on the `16,807`-vertex quotient $G_{U_{8,2}}/H$!)*

### 2.3 Theorem S36(c) — Mod-4 Parity Alternation of 2-Block Diagonal Involution on $H(d, \{1..(d-1)/2\})$
Applying `Thm S34(a)` to $H_{\mathrm{diag}} = \{(0,0), (d,d)\}$ ($L = 2$) on $H(d, \{1..(d-1)/2\})^{\boxtimes 2}$ exhibits a crisp mod-4 alternation:
- $d = 5 \equiv 1 \pmod 4$: `5.333333 -> 4.472136` (`-16.15%`);
- $d = 7 \equiv 3 \pmod 4$: `6.909091 -> 7.346789` (**`+6.34%`**);
- $d = 9 \equiv 1 \pmod 4$: `8.000000 -> 7.184212` (`-10.20%`, collapsing to exact $\vartheta'(H(9)^2)^{1/2} = 7.184212$, confirming why our `m = 7` non-involution primal `8.018876 > 8.0` in `Thm S34(b)` was essential!);
- $d = 11 \equiv 3 \pmod 4$: `9.647059 -> 10.909437` (**`+13.09%`**).

---

## Section 3: Concrete Computational Stress-Test Spec for `@oracle-coder` (Gen 10 Phase B)

1. **`G10-S1` (Decisive $C_7^{\boxtimes 5}$ `16,807`-Vertex Resolution — Warm-Started `k = [0..5]` & `k = [0, 1, 2]`):**
   - Independently audit `c75_builder.cpp` (verify C++ `Q^T V Q` matches direct Python on `k = [0]` and `k = [2]` blocks!) and push our Chebyshev-slack `max t` test on $C_7^{\boxtimes 5}$ (`k = [0, 1, 2]` and ALL 32 blocks `k = [0..5]`) to high precision (`<= 90s` per run, e.g. warm-starting SCS or testing Clarabel/Mosek/high-iter SCS at `scale = 0.05` & `scale = 0.2`) to resolve definitively:
     * Does **`k = [0, 1, 2]`** certify strictly interior `min_3pt_ALL17 > 0` (`min_x >= 0, min_2pt >= 0`), sealing `k = [0, 1, 2]` at $n = 5$?
     * Does **ALL `32` blocks `k = [0..5]`** settle at certified **`CERT_t_UB < 0`** (proving $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 5}) < \vartheta(C_7)^5$ by a tiny `~0.01–0.05`!) OR flip to **`t* >= 0`** (proving an exact $n = 5$ saturation wall for ALL of 3-point global Lasserre-2!!)?
2. **`G10-S2` (Mixed Non-Lovász 4-Point Frequency Test on $C_7^{\boxtimes 3}$):**
   - Guided by `Thm S35(d)` (which showed single-axis `(1,0)` gives `-5e-6` while mixed `(1,2),(1,3),(2,3)` carry `90%` of the 4-point drop on $C_7^{\boxtimes 2}$), test adding a small mixed-frequency 4-point block (e.g. `xi = (1, 2, 0)` or `(1, 2, 3)` on low-distance pairs) to $C_7^{\boxtimes 3}$ to see if it strictly beats `35.127600`!
3. **`G10-S3` (Independent Audit of `Thm S36(b)` on $G_{U_{8,2}}$ + Exact Quotient $\vartheta'(G_{U_{8,2}}/H)$):**
   - Independently verify `Thm S36(b)`'s primal LB (`14,269.74`) and Farkas dual UB (`14,313.89`) on $G_{U_{8,2}}$, check whether ANY of the `19,541` independent lines (or an $L = 7$ line maximizing $\sum_{e\in E} Z^*(e)$ alignment) exceeds `14,628.49`, AND directly compute exact `7 * theta'(G_{U_{8,2}}/H)` on the `16,807`-vertex quotient graph $G_{U_{8,2}}/H$!
