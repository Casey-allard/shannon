# Convocation 7 — Chair T3 (Constructive Combinatorics & Equality Theorist)

**Date:** 2026-12-24 · **Chair:** T3 (Post-Move-30 Equality, `u_1`-Face & Constructive Blackboard)  
**Certified Corridor (Unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (log-gap `0.0178903522`). **Both `<` and `=` remain open.**

---

## 1. First-Principles Diagnostic Discoveries (Verified Locally, Zero Duplication of Conv 6 `T3-1, T3-2`)

Before formulating `T3-1` and `T3-2`, three exact algebraic diagnostics clarify the post-Move-30 paradoxes (verified locally single-threaded, `-B -W error`, zero files written):

1. **Exact Chiral Non-PSD Fourier Anatomy of `p_2*` (Paradox 1):**  
   Using Move 24B's closed-form 5-value `p_2*` (`b = u_1 = 1/(2 cos(pi/7)) = 0.554958132087`, `s = vt_7/49`), its 2D DFT is **purely real yet indefinite** (`min phat = -0.59100905 < 0`, `max |imag| = 0`):
   - `±(3, -1)` (`(3,6),(4,1)`): `phat = -0.59100905`, contributing **`0.28011019` (`80.0%` of `Gamma(p_2*) = 0.35026027`)**
   - `±(3, -2)` (`(3,5),(4,2)`): `phat = +0.38008036`, contributing `0.05155756`
   - `±(3, 0)`: `phat = -0.11705659` (`0.01370225`); `±(3, 2)`: `+0.11705659` (`0.00489027`)
   - **`±(3, +1)` (`(3,1),(4,6)`): identically `0.00000000`.**  
   *Consequence:* `p_2*` is **not** a Fejér dual (`phat < 0`) and deliberately breaks reflection symmetry to pack boundary energy onto `±(3, -1)`. Any adversarial search for a `p_n*` beating `p_2*`-tensor or `7^{-2n/3}` must escape both **PSD Fejér duals** (`Move 26B`) and **flat-top / Galois-symmetric subspaces** (`2026-12-19` `Thms 4 & 6`).

2. **Exact `alpha_lin(Cbar_7^n) = 7^{floor(n/3)}` & Why Naive `[8,3]` Linear Codes Fail (Paradox 1):**  
   A linear code $S \le \mathbb{F}_7^n$ satisfies $S \cap B_0 = \{0\}$ (equivalently $3S \in \mathcal{I}(\overline{C_7}^{\boxtimes n})$) iff every projective nonzero codeword contains all three Lee norms $\{1, 2, 3\}$. By the Eisenstein $\mathfrak{p}$-adic Flat-Top Theorem (`2026-12-19` Thm 4) applied to $p = 7^{k-n}\mathbf{1}_{S^\perp}$, $3(n-k) \ge 2n \iff \mathbf{k \le \lfloor n/3 \rfloor}$, attained by $H_3^{\otimes \lfloor n/3 \rfloor}$. This explains in 1 line why fast bitmask SA hits `min bad = 1` on both `[7, 3]` and `[8, 3]` (exact `0` unattainable!).

3. **Exact Structural Properties of `H_9 <= C_7` (Paradox 2 & Paradox 4):**  
   Inspecting Move 26A's vertex-critical `H_9` (`9v, 16e`, fibers `[[0,1],[2],[3],[4,5],[6],[7],[8]]`, `|Aut|=2`: `0↔5, 1↔4, 2↔3, 6↔8, 7↔7`, `10` maximal cliques, `alpha(H_9)=3, alpha(H_9^2)=10, alpha(H_9^3)=33`, `minrk_{F_p}(H_9)=4`):
   - **Exact 3-colorable:** `I_0={0,3,6}`, `I_1={1,4,7}`, `I_2={2,5,8}` (`chi(H_9) = alpha(H_9) = vartheta_bar(H_9) = 3.0`).
   - **Non-edge co-homomorphism verified:** `0` bad non-edges (`H_9 <= C_7` strictly; `3` extra chiral edges `(0,5),(1,6),(4,8)` on top of the `C_7` clique chain).
   - **5 induced `C_5` subgraphs** (incl. `Aut`-invariant `(0,5,6,7,8)` containing deg-2 vertex `7` and extra edge `(0,5)`) and **`0` induced `C_7`s**.

---

## 2. Prior-Art Query Receipts (Run Before Finalizing Both Proposals)

| Tool & Exact Query | Diagnostic Result |
|---|---|
| `atlas_query.py --open-seams` | Returned `S1`–`S6` (`S1`: all-$n$ $u_1$-face; `S3`: non-PSD Vrana; `S4`: `Q_H`/high-$d$ LBs; `S6`: Track M/W). |
| `atlas_query.py --search "linear"` / `"H_8"` / `"Schrijver"` / `"Rényi"` | Buckets `10, 20, 26, 36, 37, 39, 43, 45, 47`; zero hits on `Rényi` or defect-modulated codes. |
| `atlas_query.py --search "C23 lower bound construction cyclic Cayley"` / `"H_3 p_2 u_1 face entropy Renyi"` / `"block triangular BT linear quasi-cyclic"` | `0 bucket(s), 0 open seam(s)`. |
| `archive_search.py "T36-2.4"` / `"p_2* H_3"` / `"BT4 BT6 BT8"` | Confirmed Conv 6 `T3-1` (`C_5[M,a,b,a,M]` Poisson limit) & `T3-2` (period-3 chiral dislocations) — **not duplicated here**. |
| `archive_search.py "Fejer dual Renyi"` / `"all nonzero codewords Lee 1 2 3"` / `"Cbar_7 linear code"` | Found `2026-12-19_p0-fejer-holder-and-dual-c7c-energy` (`Thm 4` flat-top Eisenstein, `Thm 6` 3-conjugate Galois). |
| `archive_search.py "defect modulated subspace coset"` | `8` hits (`W1_NUM`, `B1-d`, `R3` char-7); **zero** prior hits on `r*(D)`-defect Eisenstein bounds or `D_3` 4-point chiral `0.977926x` laws. |
| `archive_search.py "H_9 transfer matrix switching"` / `"Q_H nonlinear coset"` / `"Toeplitz convolutional quasi-cyclic block triangular"` | Found `Move 5`, `Move 6b` (`G_{C5}`: `3.0 -> 3.1635 -> 3.1685`), `Move 24A` (`BT4/6/8`), `cycle18_sift`; **zero** prior hits on `H_9`-outer-graph weighted blowup / `H_9 ⊠ H_9bar ⊠ C_7` switching or the exact `BT` Parseval-frame identity. |

---

## 3. Proposal `T3-1` — Defect-Modulated Linear-Code Family $p_{S,f}$, Exact $r^*(D)$-Defect Eisenstein Bound, & the 4-Point Chiral `D_3` Law (`0.977926×`)

- **Scope Tag:** **`Unrestricted Theta(C_7) < vartheta` counterexample hunt** (adversarial equality attack on Paradox 1: trying to **break** `||p||_2^2 <= 7^{-2n/3}` and/or `min_mu/n = 0.194034` on $\mathcal{P}_n$ for $n \ge 6$).
- **Broken Closed Bucket(s) & Assumption(s) (1 sentence):** This escapes `2026-12-19` `Thm 4` (flat-top $p = M^{-1}\mathbf{1}_S$), `Thm 6` (Galois-symmetric $\mathcal{P}_{0,\mathrm{Gal}}$), `Move 26B` (PSD Fejér duals $p_{S,w}$), and `Bucket 45` / `Move 24B` (fixed-$k$ `IDel_k^joint`) by modulating a linear subspace $S^\perp$ across cosets with an **arbitrary non-flat-top, non-PSD, chiral** low-dimensional distribution $f$ that cancels **only** the tiny $B_0$-defect $D(S) := (S \cap B_0) \setminus \{0\}$.

### 3.1 Exact Construction & Equations

For any $[n, k]$ linear code $S \le \mathbb{F}_7^n$, let its **$B_0$-defect** be $D(S) := (S \cap B_0) \setminus \{0\}$ (`|D(S)| = 2d` antipodal pairs, where $B_0 = \{0, \pm 1, \pm 2\}^n$), let $U = \mathrm{span}_{\mathbb{F}_7}(D(S))$ with $d_0 = \dim U$, and pick dual coset representatives $\{u_t : t \in \mathbb{F}_7^{d_0}\}$ with $\pi_U(s) \cdot u_t$ indexing the quotient $\mathbb{F}_7^n / S^\perp$. For any $f \in \Delta(\mathbb{F}_7^{d_0})$ satisfying $\hat{f}(s) = 0$ for all $s \in D(S)$, define:
$$p_{S, f}(x) \;:=\; \frac{1}{|S^\perp|} \sum_{t \in \mathbb{F}_7^{d_0}} f(t)\,\mathbf{1}_{S^\perp + u_t}(x).$$
Then $p_{S, f} \in \mathcal{P}_n$ **exactly** ($\hat{p}_{S, f}(s) = \hat{f}(\pi_U(s))$ for $s \in S$ and $0$ for $s \notin S$), with exact Rényi-2 norm and boundary energy:
$$\frac{\|p_{S, f}\|_2^2}{7^{-2n/3}} \;=\; 7^{k - n/3}\,\|f\|_2^2, \qquad \Gamma(p_{S, f}) \;=\; \frac{1}{n}\sum_{s \in S} |\hat{f}(\pi_U(s))|^2 \sum_{j : s_j = 3} \prod_{i \neq j} w_n(s_i).$$

**Theorem T3-1a (Exact $r^*(D)$-Defect Eisenstein Obstruction, `proved (written)` — NEW).**  
Define $r^*(D)$ as the minimum $r$ such that linear functionals $\ell_1, \dots, \ell_r : S \to \mathbb{F}_7$ satisfy $\forall v \in D,\,\exists a \in [r],\, \ell_a(v) \in \{\pm 3\}$. Appending $(\ell_1(s),\dots,\ell_r(s))$ produces an $[n+r, k]$ linear code $\tilde S$ with $D(\tilde S) = \emptyset$. Applying the Eisenstein $\mathfrak{p}$-adic Flat-Top Theorem (`2026-12-19` Thm 4) to $\tilde S^\perp$ gives:
$$3\big((n + r) - k\big) \ge 2(n + r) \;\;\Longleftrightarrow\;\; \mathbf{r^*(D(S)) \ge 3k - n}.$$
*Immediate corollaries:*
1. **$D(S) = \emptyset \implies k \le \lfloor n/3 \rfloor$** ($\alpha_{\mathrm{lin}}(\overline{C_7}^{\boxtimes n}) = 7^{\lfloor n/3 \rfloor}$ exact for all $n \ge 1$).
2. **On $[3m+1, m+1]$ (`[4,2], [7,3], [10,4], ...`), $r^*(D(S)) \ge 2$:** this **unconditionally kills all `|D| = 2` codes** — even though a single pair $\hat{f}(\pm a) = 0$ achieves $\|f^*\|_2^2 = 1 - 4\tau + 6\tau^2 = \mathbf{0.36767778}$ ($\tau = \frac{\cos(2\pi/7)}{\cos(2\pi/7)-\cos(6\pi/7)} = 0.408991$, which would break `7^{-2n/3}` by **`1.345445×`**!). It also kills all 2-independent-line `|D| = 4` codes.
3. **Why `r^* = 2` escapes Theorem T3-1a:** When $D$ contains three non-collinear pairs like $D_3 = \{\pm(1,0),\,\pm(0,1),\,\pm(1,3)\} \subset \mathbb{F}_7^2$, **no** single functional maps all three into $\{\pm 3\}$ (`3+9 ≡ 5, 3-9 ≡ 1`), so $r^*(D_3) = 2$ — allowed on $[3m+1, m+1]$!

### 3.2 Calibration Check (Verified Locally)

| Target | Exact Status Under `T3-1` | Value / Ratio |
|---|---|---|
| **`C_5^2 G1`** | `[2,1]` $S = \langle(1,2)\rangle$, $D = \emptyset$ ($2(2-1)\ge 2$ tight); `[3,2]` `G=[[1,0,0],[0,2,1]]` has `|D|=2` (`I_5 ⊗ p_1(C_5)`) | `1.000000` (`D=∅`); `0.78885×` (`0.8 - 1/√5 = 0.352786`) |
| **`p_2*`** | Full `C_7^2` ($24$ bad modes, non-PSD chiral) | `0.845921×` (`||p_2*||_2^2 = 0.063173`), `mu/2 = 0.194034` |
| **`H_3`** | `[3,1]` $S = \langle(1,2,3)\rangle$, $D = \emptyset$ ($3k-n=0$ tight) | `1.000000×` (`||p||_2^2 = 1/49`), `mu/3 = 0.254749` |
| **`D_3` law (NEW)** | Exhaustive $\mathrm{GL}(2,7)$ scan of all minimal `r*=2` 3-pair subsets of $\mathbb{F}_7^2$: **`D_3 = {(1,0),(0,1),(1,3)}`** (+ 5 equiv.) | **`||f||_2^2 = 0.26724377 = 0.977927×`** (`H_2=1.319594, H=1.349071`) |
| **`W32.3` / `G_27` / `C23`** | Scope check: `T3-1` is a **counterexample hunt inside $\mathcal{P}_n$** (not a graph-invariant UB or $\alpha(C_7^n)$ LB); `W32.3` and `G_27` are untouched (`<= vartheta`). | Compatible; `C23 = 3.258841` untouched. |

*(Exact 4-point support of `f_{D_3}^*`: `(1,6): 0.14596718`, `(2,2): 0.26302377`, `(4,3): 0.26302377`, `(6,6): 0.32798528`; Fourier residuals `<= 4.24e-16`. In $\mathbb{F}_7^3$, `D = {e1, e2, e3, e1+e2+2e3}` also has `r*=2` and hits exact `0.26724377`! Exhaustive ALL `21,609` rank-2 `[4,2]` codes over $\mathbb{F}_7$ give `min |D(S)| = 4` (`p_1 ⊗ H_3`, `0.844754×`), confirming `D_3` is NOT realized at `n = 4`.)*

### 3.3 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local) + `wick` 32c Plan

- **Weakest lemma:** *For every defect $D \subset \mathbb{F}_7^{d_0}$ with $r^*(D) = r \ge 2$, $\max_{\hat{f}|_D = 0,\, f\in\Delta} \|f\|_2^2 \le 7^{-2r/3}$* (at $r=2$: $0.273276$; already **`97.79%` saturated** by `D_3` at $d_0=2$! At $r=3$: $7^{-4/3} = 0.074675$ — wait: for $k = m+2, n = 3m+2$, threshold is $7^{-4/3} = 0.074675$!).
- **Local `< 10 s` test:** (1) Check all minimal `r*=2` 4-pair subsets in $\mathbb{F}_7^3$ not contained in any $\mathbb{F}_7^2$ (`max ||f||_2^2` via `highs` FW; win if **any** hits `> 0.273276`). (2) Check all minimal `r*=3` 4-pair/5-pair subsets in $\mathbb{F}_7^3$ (win if **any** hits `> 7^{-4/3} = 0.074675`). (3) Check `min |D(S)|` on `[7,3]` targeting `D(S) \cong D_3` (`6` bad modes), which yields an explicit `supp = 9,604` law in $\mathcal{P}_7$ at **`0.977927×`**!
- **`wick` 32c + `uint8 Z/256Z` plan:** Pack each projective line's `{1,2,3}` Lee-coverage bitmasks in `uint64` arrays (only `171` cols for `k=3`, `1,200` cols for `k=4`), sweep `[7,3]`, `[10,4]`, `[8,4]`, and `[11,5]` across all 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`) searching for `D(S)` with `r*(D) = 3k - n`, and evaluate `max ||f||_2^2` (and `max Gamma(p_{S,f})`) via pure-FFT Dykstra PGA on `f`. **A single hit with $7^{k - n/3}\|f\|_2^2 > 1$ permanently refutes `||p||_2^2 <= 7^{-2n/3}` (and its tensor powers diverge exponentially)!** Conversely, proving $\max_{r^*(D)=r} \|f\|_2^2 \le 7^{-2r/3}$ for all $r$ seals the entire defect-modulated subspace family unconditionally.

---

## 4. Proposal `T3-2` — `H_9`-Outer-Graph Weighted Substitution & Non-Perron `H_9 ⊠ H_9bar ⊠ C_7^k` Switching

- **Scope Tag:** **`Asymptotic LB > C23`** (constructive equality push on Paradox 4, with direct two-way link to Paradox 2's Schrijver gap $\vartheta'(H_9) = 3.308519 < \vartheta(H_9) = 3.313539$).
- **Broken Closed Bucket(s) & Assumption(s) (1 sentence):** This escapes `NonPerronBarrier.lean` (single finite nonnegative Perron transfer matrix), `Stage 36 Thm T36-2.2` / `H_6[w]`'s tight cap (`3.258910`, only `6.95e-5` above `C23`), and `Stage 36 Thm T36-2.4` (period-2 parity shifts) by replacing the `H_6` / `C_5` outer graph with the **3-colorable, vertex-critical pinch graph `H_9 <= C_7`** (`9.3×` more $\vartheta$-headroom above `C23` than `C_5[P^*]`).

### 4.1 Exact Construction & Equations

Recall Move 26A's `H_9` (`9` vertices, `16` edges, `10` maximal cliques, `I_0={0,3,6}`, `I_1={1,4,7}`, `I_2={2,5,8}`, `Aut` order `2`, fibers `[[0,1],[2],[3],[4,5],[6],[7],[8]]`, extra chiral edges `{(0,5),(1,6),(4,8)}`). Because every non-edge of `H_9` maps to a non-edge of `C_7` (`0` bad pairs), we obtain **two** exact lower-bound engines into $\Theta(C_7)$:

1. **Weighted Outer-Graph Blowup $H_9[w] \hookrightarrow C_7^{\boxtimes d_0}$ (Generalizing `Track W` Beyond `3.258910`):**  
   For any weight vector $w \in \mathbb{Z}_{\ge 0}^9$ and injective independent-set embedding $\phi : V(H_9[w]) \hookrightarrow V(C_7^{\boxtimes d_0})$ (non-edges of $H_9[w]$ map to non-edges of $C_7^{\boxtimes d_0}$):
   $$\Theta_w\bigl(H_9[w]\bigr)^{1/d_0} \;\le\; \Theta(C_7), \qquad \vartheta_w\bigl(H_9[w]\bigr)^{1/d_0} \;\ge\; \Theta_w\bigl(H_9[w]\bigr)^{1/d_0}.$$
   Crucially, `H_9` contains the **`Aut`-symmetric induced `C_5` `(0, 5, 6, 7, 8)`** (so every `C_5[P^*]`-type embedding sits inside `H_9[w]` as a special face $w_1=w_2=w_3=w_4=0$!), while the remaining 4 vertices `{1,2,3,4}` allow **asymmetric heavy-weight relief** along the 3-coloring `I_0, I_1, I_2` — lifting the `H_6[w]` cap `3.258910` upward toward `3.26+` (and potentially testing whether $\Theta(H_9)$ climbs past `vt'(H_9) = 3.308519` or stays strictly below `3.313539`, linking Paradox 2 and Paradox 4!).

2. **Valid-Matrix Non-Perron Switching on $\mathcal{M}_k(H_9) \subseteq \mathcal{I}(H_9 \boxtimes \overline{H_9} \boxtimes C_7^{\boxtimes k})$:**  
   Each independent set $M \subseteq V(H_9) \times V(H_9) \times V(C_7^k)$ defines a $9 \times 9$ nonnegative integer transfer matrix $M_{uv} = |\{x \in C_7^k : (u,v,x) \in M\}|$. Because any closed product $M_{i_1} M_{i_2} \cdots M_{i_L}$ counts valid independent sets in $C_7^{\boxtimes kL}$ (`Move 5/6b` twisted-transpose proof):
   $$\operatorname{JSR}\bigl(\mathcal{M}_k(H_9)\bigr)^{1/k} \;\le\; \Theta(C_7) \quad\text{and}\quad \operatorname{JSR}\bigl(\mathcal{M}_k^{\mathrm{hom}}(H_9)\bigr)^{1/k} \;\le\; \Theta(H_9) \le \Theta(C_7)$$
   (where $\mathcal{M}_k^{\mathrm{hom}}$ replaces $C_7^k$ with $H_9^k$). Notice that `H_9`'s **3-colorable structure** splits any $9 \times 9$ transfer matrix into $3 \times 3$ blocks across $(I_0, I_1, I_2)$ — where **`I_0, I_1, I_2` are exact independent sets of size 3** (unlike `C_5`, which is NOT 3-colorable and has `alpha(C_5)=2`).

### 4.2 Calibration Check

| Benchmark | Exact Relation to `T3-2` | Verified Value |
|---|---|---|
| **`C_5^2 G1` / `G_{C5}`** | Sub-face of `T3-2` via induced `C_5 = (0,5,6,7,8) ⊂ H_9` (`Move 6b`: `L=1 -> L=2 -> L=4`) | `3.0000 -> 3.1635 -> 3.168483` (`> √10`) |
| **`H_9` vs `C_7` (`Move 26A`)** | Exact equality through $k=3$ + strict Schrijver gap | `alpha = 3, 10, 33`; `vt'=3.308519 < vt=3.313539` |
| **`C23` (`d = 700`)** | Target to beat (`Track W` `H_6[w]` capped at `3.258910`) | `3.2588407547461085` (gap to `vt(H_9)`: `+0.054698`) |
| **`W32.3` / `G_27` / `p_2*` / `H_3`** | Pure constructive lower-bound / JSR family (never exceeds $\Theta(C_7) \le \vartheta(H_9)$); orthogonal to $\mathcal{P}_n$ upper bounds. | Strictly sound (`JSR <= Theta(H_9) <= 3.313539`). |

### 4.3 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local) + `wick` 32c Plan

- **Weakest lemma (two crisp sub-tests):**
  1. **Weighted embedding (`H_9[w] <= C_7^5`):** Starting from the `d = 5` `I_367` champion (or `C_5[359,19,8,8,348]` embedded on `(0,5,6,7,8)`), optimize nonzero weights on `{1,2,3,4}` preserving $H_9[w]$ non-edges in $C_7^5$ and compute $\vartheta_w(H_9[w])^{1/5}$. **Win** if $\vartheta_w(H_9[w])^{1/5} > \vartheta_w(H_6[P^*])^{1/5} = \mathbf{3.2589102249}$ (breaking `H_6`'s ceiling!). **Clean kill** (for $d_0=5$ `I_367`-anchored embeddings) if every $H_9[w] \hookrightarrow C_7^5$ extension collapses back to $\le 3.258910$.
  2. **Non-Perron switching (`k = 1`, `H_9 ⊠ H_9bar ⊠ C_7`, `567` verts):** Harvest `Aut`-closed valid $9 \times 9$ transfer matrices using `uint64` bitmask local search (`10` maximal cliques makes `H_9` super sparse) and check `L = 2, 3, 4` JSR. **Win** if `L=1` beats `3.0` or `L=2, 4` beats `G_{C5}` (`3.1635 / 3.1685`), justifying a `k = 2` (`3,969` verts) `wick` push.
- **`wick` 32c + `uint8 Z/256Z` plan:** Encode $V(H_9 \boxtimes \overline{H_9} \boxtimes C_7^2)$ (`3,969` verts, `k=2`) and `C_7^5` (`16,807` verts, for `H_9[w]` embeddings) as `uint8 Z/256Z` / bitset adjacency words across all 32 CPU cores; run parallel `Aut`-closed valid-matrix harvesting + `L <= 8` beam JSR search and exact `CLARABEL` $\vartheta_w(H_9[w])^{1/d_0}$ screening (`d_0 = 5, 6, 7`) plus Gripenberg/polytope JSR upper bounds.

---

## 5. Paradox 3 Exact Note — `Theorem BT-Parseval` (`Theta_lin(C_7)` Scope Only)

Checking `Move 24A`'s `E_+*` objective (`log(E_+*)/r`: `0.055 -> 0.031 -> 0.022 -> 0.012`) yields an **exact machine-precision (`6.66e-16` / `3.11e-15`) structural identity** explaining why `BT` towers crush generic dense codes:

For **every** edge-free $[2r, r]$ linear code $C_M = \{u[I_r \mid M] : u \in \mathbb{F}_7^r\}$, let $W(u) = \prod_{j=1}^{2r} W_7[(uP)_j]$ and $Z = \{z \in \mathbb{F}_7^r : \widehat{W}(z) = 0\}$. Because edge-freeness forces $C_M^\perp \cap B_0^{(2r)} = \{0\}$ and $\hat{W}_7(\pm 3) = 0$, we have $\sum_u W(u) = F_0^r$ identically ($\mathrm{sc} := \sum_{u\neq 0} W(u) = F_0^r - 1$), $\mathbb{E}_{u\sim p_{\mathrm{core}}}[Y(u)] = 1$ identically, and:
$$E_+^* \;=\; \mathbb{E}[Y_+^2] \;\ge\; \bigl(1 + \mathbb{E}[Y_-]\bigr)^2 \;\ge\; 1, \qquad \mathbb{E}[Y^2] \;=\; 1 + \mathrm{Var}(Y) \;=\; (F_0^r - 1)\!\left(\tilde{\mu}^\top \widehat{W}_Z \tilde{\mu} - 1\right),$$
where $\tilde{\mu}(z) = \mu_z/2$ on $Z \setminus \{0\}$ (`sum tilde_mu = 1`, symmetric) and $\widehat{W}_Z[z, z'] = \widehat{W}(z - z')$.

| Code (`r`) | `F_0^r` (`sc`) | `n_Z` | `supp(mu)` | `E_+*` | `E[Y^2]` | `E[Y_-]` | `log(E_+*)/r` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `R2_MIN` (`2`) | `2.472` (`1.472`) | `7` | `3` | `1.17037` | `1.18895` | `0.02023` | `0.07866` |
| `R3_MIN` (`3`) | `3.888` (`2.888`) | `65` | `9` | `1.10802` | `1.11138` | `0.00797` | `0.03419` |
| `BT4_0` (`4`, `B=0`) | `6.113` (`5.113`) | `552` | `276` | `1.24737` | `1.28436` | `0.02820` | `0.05526` |
| `BT4*` (`4`, `B=B*`) | `6.113` (`5.113`) | `396` | `60` | `1.12220` | `1.18261` | `0.01759` | `0.02882` |
| **`S41_11_ORIG` (`4`)** | `6.113` (`5.113`) | **`260`** | **`28`** | **`1.06047`** | **`1.06246`** | **`0.00299`** | **`0.01468`** |
| `Circulant 4x4` (best/31) | `6.113` (`5.113`) | `48` | — | `1.53661` | `1.55734` | — | `0.10739` |
| `Double-circ 2x2` (best/13) | `6.113` (`5.113`) | `64` | — | `2.71243` | `2.92560` | — | `0.24946` |
| `Dense random r=5` | `9.613` (`8.613`) | `128` | `27` | `2.82768` | `3.27808` | `0.24546` | `0.20789` |

**Diagnosis:** `E_+*` is **not** converging to `0` — it is hard-bounded below by **`1.0`**, and `BT` towers push `|Z|` at rate **`~5.4^r >> F_0^{2r} = 2.47^r`**, turning `Z` into an exponentially overcomplete frame that drives `E[Y_-]` (`0.020 -> 0.008 -> 0.003`) and `Var(Y)` (`0.189 -> 0.111 -> 0.062`) steadily toward **`0`** (`E_+* -> 1`). Conversely, generic dense `r = 5` and quasi-cyclic/circulant `r = 4` codes keep tiny `n_Z` and large `E_+*` (`1.54–2.83`). **Scope caution:** `C_M` itself has rate $7^{1/2} = 2.6458$ (a `Theta_lin` upper-bound adversary, **not** a lower-bound family above `C23`). Settling `BT` towers means determining whether $\min_{\tilde\mu \in \Delta_{\mathrm{sym}}(Z)} \tilde\mu^\top \widehat{W}_Z \tilde\mu \to 1 + 1/(F_0^r - 1)$ on Toeplitz/banded towers $T_m(A, B^*)$ — which **kills** `Route B`'s `L2` positivity floor if true!

---

## 6. Summary Matrix (Zero Finite-Power Trophy Drift)

| ID | Scope Tag | Core Mechanism | Broken Wall(s) / Assumption(s) | `< 10 s` Falsifier |
|---|---|---|---|---|
| **`T3-1`** | `Unrestricted Theta(C_7) < vartheta` counterexample hunt | Defect-modulated subspace cosets $p_{S,f}$ + **`Thm T3-1a`** (`r*(D) >= 3k-n`) + 4-point chiral **`D_3`** law (`0.977927×`) | `2026-12-19` `Thm 4` (flat-top), `Thm 6` (Galois), `Move 26B` (PSD Fejér), `B45`/`Move 24B` (`IDel_k^joint`) | `r*=2` in $\mathbb{F}_7^3$ `> 0.273276` or `r*=3` `> 0.074675` (permanent `7^{-2n/3}` break!); realize `D_3` in `[7,3]` |
| **`T3-2`** | `Asymptotic LB > C23` (Paradox 4 + links Paradox 2 `H_9`) | 3-colorable **`H_9 <= C_7`** weighted outer-graph blowup $H_9[w] \hookrightarrow C_7^{d_0}$ & valid-matrix non-Perron switching $\mathcal{M}_k(H_9)$ | `NonPerronBarrier.lean`, `H_6[w]` cap (`3.258910`), `T36-2.4` (period-2 parity) | Extend `C_5[P^*]` onto `H_9[w]` (`vt_w^{1/5} > 3.258910`) & `k=1` `H_9 ⊠ H_9bar ⊠ C_7` JSR (`> 3.1685`) |
| **`BT-Parseval`** *(§5 note)* | `Theta_lin(C_7) < vartheta` (Paradox 3) | Exact `E_+* >= (1+E[Y_-])^2 >= 1` & `E[Y^2] = (F_0^r-1)(mu^T W_Z mu - 1)` identity (`6.66e-16`) | Explains `BT` (`|Z| ~ 5.4^r`) vs dense `r=5` (`2.828`) & circulants (`1.537`) | Screen Toeplitz/banded `T_m(S41, B*)` for `tilde_mu^T W_Z tilde_mu -> 1 + 1/(F_0^r-1)` |
