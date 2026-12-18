# Generation 10 Phase A Proposal (`@theorist-fourier`)

**Targets (`#131`):**
- **Front A (`Thm G31`):** Introduce the **2-Line Hyperplane-Subgraph Lovász Obstruction** ($\rho(V_N) \le \vartheta(C_7^{\boxtimes t}[U^\perp])/\vartheta(C_7)^t$ for ANY $j$-dim dual subcode $U \le W_R$ of support $t$), giving:
  1. A **100% pen-and-paper closed-form proof** (via $7\,\mathrm{Hex}_7$ & $7\,(C_7 \boxtimes C_7)$ embeddings!) that **EVERY** linear independent set $V_N = W_R^\perp$ with $\rho(V_N) > \frac{343(3-\alpha_1^2)}{(9-\alpha_1^2)\vartheta^4} = \mathbf{0.8768404344}$ has **$d_1(W_R) \ge 5$** — **UNCONDITIONALLY KILLING $d_1(W_5) = 4$ on `(13, 8)`** and tightening `(13, 8)`'s Wei/MacWilliams profile to $d_1 \in \{5, 6, 7, 8\}, d_2 \in \{8, 9, 10\}, d_3 \in \{10, 11\}, d_4 = 12, d_5 = 13$ and active dual count **`[24, 264]`**!
  2. A **100% exhaustive certification** of ALL 2-dimensional dual subcodes $U_2 \le \mathbb{F}_7^7$ (`32` MDS `[6, 2]_7` + `1,056` `[7, 2]_7` $B_7$-orbits), proving the exact universal ceiling **`0.9916920374 < 1`** — hence **$d_2(W_R) \ge 8$ UNCONDITIONALLY FOR ALL $N \ge 8$** whenever $\rho(V_N) > 0.99169204$!
- **Front B (`Thm G32`):** Prove the **3-Line Permanent Macroscopic Wei Barrier** (random $[n, r]_7$ codes already hit the Generalized Singleton bound $1 - (1-\beta)R_W > \beta$, sealing macroscopic Wei-vs-MRRW/Plotkin collisions), quantify the dense **$57.80\%$ microscopic $+1$ jump** of $d_i(V_n)$, and map the sporadic `(8, 4)` landscape (discovering **non-decomposable** `(8, 4)` codes attaining exact `0.8533555519 = 7^3/\vartheta^5`).

All proofs and assertions are verified by [verify_gen10_phase_a.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/fourier/verify_gen10_phase_a.py) (`7.37s`, exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Front A — Theorem G31: The Hyperplane-Subgraph Lovász Obstruction (Universal $d_1(W_R) \ge 5$, $d_2(W_R) \ge 8$, & Tightened `(13, 8)` Profile)

### Lemma G31.0 (2-Line Hyperplane-Subgraph Lovász Inequality & Restricted-Lovász Analytic Bound)
*Let $V_N = W_R^\perp \le \mathbb{F}_7^N$ be ANY linear independent set of $C_7^{\boxtimes N}$, and let $U \le W_R$ be ANY $j$-dimensional dual subcode supported on a coordinate subset $T \subset [N]$ of size $|T| = t$. Viewing $U \le \mathbb{F}_7^t$ with orthogonal complement $U^\perp \le \mathbb{F}_7^t$:*
1. **Induced-subgraph product bound:** Every $v = (v_T, v_{[N]\setminus T}) \in V_N$ obeys $v_T \in U^\perp$, so $V_N$ is an independent set of the induced subgraph $C_7^{\boxtimes t}[U^\perp] \boxtimes C_7^{\boxtimes(N - t)}$. By Lovász multiplicativity:
   $$\rho(V_N) \;=\; \frac{|V_N|}{\vartheta(C_7)^N} \;\le\; \frac{\vartheta\!\big(C_7^{\boxtimes t}[U^\perp]\big)}{\vartheta(C_7)^t}. \tag{1}$$
2. **Disjoint-block penalty:** If $W_R$ contains $m$ pairwise support-disjoint subcodes $U_1, \dots, U_m$ on blocks $T_1, \dots, T_m$ ($|T_\ell| = t_\ell$), then
   $$\rho(V_N) \;\le\; \prod_{\ell=1}^m \frac{\vartheta\!\big(C_7^{\boxtimes t_\ell}[U_\ell^\perp]\big)}{\vartheta(C_7)^{t_\ell}}. \tag{2}$$
3. **1-Line Analytic Restricted-Lovász Upper Bound:** Restricting $f = \psi_1^{\otimes t}$ to $U^\perp$ yields a feasible Lovász dual witness on $C_7^{\boxtimes t}[U^\perp]$ with $\widehat{f|_{U^\perp}}(0) = \frac{(1+2\alpha_1)^t}{7^j}(1 + c(U))$ and $\widehat{f|_{U^\perp}}(\xi) = \frac{1}{|U|}\sum_{u \in U} \widehat{f}(\xi + u) \ge 0$ for all $\xi \in \mathbb{F}_7^t / U$, proving
   $$\frac{\vartheta\!\big(C_7^{\boxtimes t}[U^\perp]\big)}{\vartheta(C_7)^t} \;\le\; \frac{1}{1 + c(U)}. \tag{3}$$
*(Proof of (1)–(3): 100% immediate from $V_N \subseteq U^\perp \times \mathbb{F}_7^{N-t}$, $\vartheta(G \boxtimes H) = \vartheta(G)\vartheta(H)$, and Poisson summation on $U^\perp$. $\blacksquare$)*

---

### Theorem G31(a) (100% Pen-and-Paper Closed-Form Proof of Universal $d_1(W_R) \ge 5$ — Kills $d_1(W_5) = 4$ on `(13, 8)`!)
*Let $\mathrm{Hex}_7 := \mathrm{Cay}(\mathbb{F}_7^2, \{\pm(1,0), \pm(0,1), \pm(1,1)\})$, whose minimum eigenvalue is $\lambda_{\min}(\mathrm{Hex}_7) = 4\cos\frac{4\pi}{7} + 2\cos\frac{6\pi}{7} = -(3 - \alpha_1^2) \approx -2.69202147$, giving Hoffman/Lovász bound*
$$\vartheta(\mathrm{Hex}_7) \;=\; \frac{49(3 - \alpha_1^2)}{9 - \alpha_1^2} \;\approx\; 15.17587739.$$
1. **Weight $t = 3$ (all 4 $B_3 \times \mathbb{F}_7^*$ types — 1-line proof):** Every weight-3 dual vector $w_0 \in \mathbb{F}_7^3$ admits a nonzero edge $e \in w_0^\perp \cap \{0, \pm 1\}^3$ (explicitly $(1,-1,0)$ for $(1,1,1),(1,1,2)$; $(0,1,-1)$ for $(1,2,2)$; $(1,1,-1)$ for $(1,2,3)$), partitioning $w_0^\perp$ into $7$ disjoint copies of $C_7$. Hence $\vartheta(C_7^{\boxtimes 3}[w_0^\perp]) / \vartheta(C_7)^3 \le \frac{7}{\vartheta(C_7)^2} = \mathbf{0.63596381}$ (tightening Gen 9 `Thm G30(c2)`'s $d_1 \ge 4$ threshold from `0.670915` down to `0.635964`!).
2. **Weight $t = 4$ (all 5 $B_4 \times \mathbb{F}_7^*$ types — 1-line pen-and-paper proof!):**
   - For $w_0 \in \{(1,1,2,3),\, (1,2,2,2),\, (1,1,1,2),\, (1,1,1,1)\}$, the hyperplane $w_0^\perp$ contains a 2D $\mathrm{Hex}_7$ edge triple $\{e_1, e_2, e_1 + e_2\} \subset w_0^\perp \cap \{0, \pm 1\}^4$:
     * $(1,1,2,3)$ (unique inactive wt-4!): $e_1 = (1,0,1,-1),\; e_2 = (-1,1,0,0),\; e_1 + e_2 = (0,1,1,-1)$;
     * $(1,2,2,2)$: $e_1 = (0,1,-1,0),\; e_2 = (0,0,1,-1),\; e_1 + e_2 = (0,1,0,-1)$;
     * $(1,1,1,2)$ & $(1,1,1,1)$: $e_1 = (1,-1,0,0),\; e_2 = (0,1,-1,0),\; e_1 + e_2 = (1,0,-1,0)$.
     Thus $C_7^{\boxtimes 4}[w_0^\perp]$ contains $7$ disjoint copies of $\mathrm{Hex}_7$, forcing
     $$\frac{\vartheta\!\big(C_7^{\boxtimes 4}[w_0^\perp]\big)}{\vartheta(C_7)^4} \;\le\; \frac{7\,\vartheta(\mathrm{Hex}_7)}{\vartheta(C_7)^4} \;=\; \frac{343(3 - \alpha_1^2)}{(9 - \alpha_1^2)\vartheta(C_7)^4} \;=\; \mathbf{0.8768404344} \;<\; 1!$$
   - For the 5th type $w_0 = (1,1,2,2)$: $e_1 = (1,-1,0,0)$ and $e_2 = (0,0,1,-1)$ span $7$ disjoint copies of $C_7 \boxtimes C_7$ inside $w_0^\perp$, forcing $\vartheta(C_7^{\boxtimes 4}[w_0^\perp]) / \vartheta(C_7)^4 \le \frac{7}{\vartheta(C_7)^2} = \mathbf{0.63596381} < 0.8768404344$!
   *(Exact Abelian Cayley LPs confirm `0.8768404344` is exact for $(1,1,2,3)$ and $(1,2,2,2)$, and `0.63596381` is exact for $(1,1,2,2)$!)*
3. **Weight $t = 5$ (all 7 $B_5 \times \mathbb{F}_7^*$ types, exact LP):** All 5 active types satisfy $\le 0.95165010$; inactive $(1,1,3)$ satisfies **`0.9827259459 < 1`**; ONLY inactive $(1,2,2)$ attains `1.0000000000`.
4. **Immediate Universal Corollary:** **EVERY linear independent set $V_N = W_R^\perp$ of $C_7^{\boxtimes N}$ with $\rho(V_N) > \mathbf{0.8768404344}$ satisfies $d_1(W_R) \ge 5$!** (Note why optimal $V_5$ (`(5, 3)`, $\rho = 0.853356 < 0.876840$) barely escapes with MDS $d(W_2) = 4$!) In particular, **$d_1(W_5) = 4$ is 100% KILLED on `(13, 8)`** ($\rho(V_{13}) = 0.977142 > 0.876840$).

---

### Theorem G31(b) (100% Exhaustive Certification of ALL 2-Dim Dual Subcodes $U_2 \le \mathbb{F}_7^7$ — Universal $d_2(W_R) \ge 8$!)
*Every 2-dimensional subspace $U_2 \le \mathbb{F}_7^7$ falls into exactly one of three exhaustive cases:*
1. **$d_1(U_2) \le 4$:** $U_2$ contains a vector $w_0$ of weight $\le 4$, so by `Thm G31(a)` $\vartheta(C_7^{\boxtimes 7}[U_2^\perp])/\vartheta(C_7)^7 \le \mathbf{0.8768404344}$.
2. **$d_1(U_2) \ge 5$ with a zero column:** Since `[5, 2]_7` has Singleton $d_1 \le 4$, $U_2$ has exactly one zero column and is an MDS `[6, 2]_7` code on 6 coordinates (`1` $\mathrm{PGL}(2, 7)$-orbit $\implies$ **32 $B_6$-orbits**, 100% certified by exact Lovász LP in `0.11s`):
   $$\max_{\text{MDS } [6,2]_7} \frac{\vartheta\!\big(C_7^{\boxtimes 6}[\widetilde{U}_2^\perp]\big)}{\vartheta(C_7)^6} \;=\; \mathbf{0.8533555519} \;=\; \frac{7^3}{\vartheta(C_7)^5}!$$
   *(Combining Cases 1 & 2 gives **$d_2(W_R) \ge 7$ for ALL $\rho(V_N) > 0.87684044$**, beating Gen 9 `Thm G30(c2)`'s `0.900254`!)*
3. **$d_1(U_2) \ge 5$ with NO zero column:** All 7 columns are points of $\mathrm{PG}(1, 7)$ with max multiplicity $\le 2$ (`7` $\mathrm{PGL}(2, 7)$-orbits $\implies$ **exact `1,056` $B_7$-orbits** = `26` MDS `d_1 = 6` + `1,030` `d_1 = 5`). Of these, **`915/1,056`** are certified analytically $\le 0.96$ by Lemma G31.0(3) ($1/(1+c(U_2)) \le 0.96$), and all **`141/1,056`** remaining orbits are certified by exact `8,403 x m_E` Abelian Cayley LPs (`6.62s`):
   $$\max_{U_2 \le \mathbb{F}_7^7,\,\dim U_2 = 2} \frac{\vartheta\!\big(C_7^{\boxtimes 7}[U_2^\perp]\big)}{\vartheta(C_7)^7} \;=\; \mathbf{0.9916920374} \;<\; \mathbf{1}!$$
   - All `26/26` MDS `d_1 = 6` orbits satisfy $\le 0.88130183$;
   - **ONE UNIQUE $B_7$-ORBIT** exceeds `0.99`: pure-inactive $H^* = \begin{pmatrix}1 & 2 & 0 & 0 & 2 & 3 & 3 \\ 0 & 0 & 1 & 2 & 2 & 3 & 6\end{pmatrix}$ ($c(U_2^*) = 0$, $|E| = 44$), which packs three weight-5 `(1, 2, 2)` vectors into 7 coordinates yet still loses `-0.831%` to mutual interference!

#### Universal Tier 2 Corollaries (`Thm G31(c)–(d)`)
- **All-Dimension $d_2 \ge 8$ (`Thm G31(c)`):** For **EVERY** $N \ge 8$ and **EVERY** linear independent set $V_N = W_R^\perp$ with $\rho(V_N) > \mathbf{0.99169204}$ (e.g. `(86, 53)` at `0.996721`, and EVERY asymptotic sequence with $\rho(V_N) \to 1$), **$d_1(W_R) \ge 5$ AND $d_2(W_R) \ge 8$ unconditionally!** Furthermore, every near-Lovász linear sequence with $|V_N| = (\vartheta(C_7) - o(1))^N$ has at most $o(N)$ pairwise support-disjoint wt-4 dual vectors, $o(N)$ disjoint wt-5 `(1,1,3)` vectors, and $o(N)$ disjoint `[7, 2]_7` dual subcodes!
- **Sharpened `(13, 8)` Complete Obstruction Profile (`Thm G31(d)`):**
  - Combining `Thm G31(a)` ($d_1 \ge 5$), `Thm G30(b)` (no `(6, 3)` $\implies d_2 \ge 8$), **Gen 8 `Thm G27(c)`** (100% of `(4, 2)` codes have $\rho_4 \le 0.853356 < 0.977142 \implies$ ZERO `(4, 2)` subcodes in $V_{13}$, which by Wei duality $|T| = 4, |S| = 9$ proves **$d_3(W_5) \ge 10$** and **$d_2(V_{13}) \ge 5$**!), and `Thm G29(c)` ($d_1 \le 8$):
    $$d_1(W_5) \in \{5, 6, 7, 8\}, \quad d_2(W_5) \in \{8, 9, 10\}, \quad \mathbf{d_3(W_5) \in \{10, 11\}}, \quad \mathbf{d_4(W_5) = 12}, \quad \mathbf{d_5(W_5) = 13};$$
  - Updated 190-orbit MacWilliams LP (`44/189` dual classes forbidden) tightens active dual count from `[24, 270]` to **`[24 (exact Z[alpha] MILP), 264 (LP)]`**! *(Coupled Global-Lee + Split-Hamming MacWilliams LP verified feasible for each individual $d_1 = 5, 6, 7, 8$ with max active `264, 240, 220, 206` respectively.)*

---

## 2. Front B — Theorem G32: Permanent Macroscopic Wei Barrier & `(8, 4)` Sporadic Landscape

### Theorem G32(a) (Permanent Macroscopic Wei Barrier vs Random GV/Singleton & Dense $57.80\%$ Microscopic Jump)
*Let $V_n = W_r^\perp \le \mathbb{F}_7^n$ be any near-Lovász linear sequence with $\rho(V_n) \to 1$, $k/n \to R_* = \log_7\vartheta(C_7) = 0.61629870$, $r/n \to R_W = 1 - R_* = 0.38370130$.*
1. **Macroscopic $K$-Forcing Wei Floor:** `Thm G30(c2)` yields $d_j(W_r) \ge \frac{j + \log_7(2\rho)}{R_W} \implies \frac{d_{\beta r}(W_r)}{n} \ge \beta - o(1)$ for all $\beta \in (0, 1]$ (dually $\frac{d_{\alpha k}(V_n)}{n} \ge \alpha - o(1)$).
2. **Dense $57.80\%$ Microscopic $+1$ Jump:** For every $i \ge 1$ with $\{i/R_*\} \in (1 - \log_7(2)/R_*, 1) = (0.422022, 1)$ (exact density $\log_7(2)/R_* = \mathbf{57.7978\%}$!), $K$-forcing strictly lifts $d_i(V_n) \ge \lceil i / R_* \rceil + 1$ above the Lovász bound.
3. **Permanent 3-Line Macroscopic Wei Barrier:** For ANY fixed $\beta \in (0, 1)$, the expected number of $(\beta r)$-dim subcodes of a random $[n, r]_7$ code supported on $\delta n$ coordinates is $\binom{n}{\delta n}\binom{r}{\beta r}_7 7^{-(1-\delta)n \cdot \beta r} = 7^{n^2[\beta(1-\beta)R_W^2 - (1-\delta)\beta R_W] + O(n)}$, whose $O(n^2)$ exponent vanishes at $\delta_{\mathrm{GV}}(R_W, \beta) = 1 - (1 - \beta) R_W = 0.616299 + 0.383701\,\beta$ — the **Generalized Singleton bound**! Because $\beta < 1 - (1-\beta)R_W$ for ALL $\beta \in [0, 1)$, **NO macroscopic Wei lower bound $d_{\beta r}/n \ge \beta$ can ever contradict Singleton, Plotkin, Griesmer, or Ashikhmin–Barg/MRRW!** All genuine capacity-beating power lives in the **microscopic hyperplane regime** (`Thm G31(a)–(b)`), which already beats $K$-forcing at $j = 1$ ($5 > 4$) and $j = 2$ ($8 > 7$)!

### Theorem G32(b) (Non-Decomposable `(8, 4)` Attainment of `0.8533555519` & Sporadic Hunt Status)
- Across `300` sparsity-minimized `(8, 4)` codes (`|E|` down to `1028/2400`), `15` formally self-dual ($P = P^\top$, `max = 0.6517`), and `15` high-distance ($d(D) \ge 4$, `max = 0.5725`), **ZERO** codes exceeded `0.8533555519 = 7^3/\vartheta^5`.
- However, we found explicit **non-decomposable** `(8, 4)` codes attaining the exact decomposable maximum **`0.8533555519`**, e.g. $P_{\mathrm{nd}} = \begin{pmatrix}4&2&3&1\\6&2&1&4\\6&5&1&1\\6&0&1&2\end{pmatrix}$ (`|E| = 1590/2400`, verified non-decomposable across all $2^7 - 1 = 127$ coordinate bipartitions!).

---

## 3. Mandatory Sanity Gates (Zero False Refutations)

| Gate | Behavior of `Thm G31` & `Thm G32` | Status |
|---|---|---|
| **$C_5^{\boxtimes 2m}$ ($\Theta(C_5) = \sqrt{5}$)** | On $C_5^{\boxtimes 2}$, the optimal `(2, 1)` code's dual is $w_0 = (1, 2)$. Its hyperplane $(1, 2)^\perp = \{(2t, -t)\}$ has **ZERO edges** in $C_5^{\boxtimes 2}$, so $\vartheta(C_5^{\boxtimes 2}[(1,2)^\perp])/\vartheta(C_5)^2 = 5 / 5 = \mathbf{1.00000000}$ identically! | **PASS** |
| **$(C_7 \boxtimes C_7^c)^{\boxtimes m}$ ($\Theta = 7$)** | Hyperplane bounds apply strictly to $C_7^{\boxtimes t}[U^\perp]$; mixed product $C_7 \boxtimes C_7^c$ has diagonal $H = \langle(1, 1)\rangle$ with zero edges, ratio $7/7 = 1$. | **PASS** |
| **$V_5$ (`(5, 3)`), $U_{(5,2)}$, $D_{\mathrm{sp}}$ (`(6, 3)`), `(10, 6)`** | $V_5$ has $\rho = 0.853356 < 0.876840$ (escapes `G31(a)` with MDS $d(W_2) = 4$!); `(10, 6)` has $\rho = 0.7282 < 0.876840$; $U_{(5,2)}$ has $\rho = 0.1219$. Zero contradictions! | **PASS** |

---

## 4. Concrete Probes for `@oracle-coder` (Gen 10 Phase B)

1. **`G10-F1` — Independent Audit of `Thm G31(b)` + Decisive `j = 2, t = 8` (`[8, 2]_7`) & `j = 3, t = 9` Hyperplane Push!**
   - Independently cross-check our `32` MDS `[6, 2]_7` + `1,056` `[7, 2]_7` exhaustive certification (`max = 0.9916920374` at `H*`) AND verify whether **`H*` (or a `[8, 2]_7` dual subcode $U_2 \le \mathbb{F}_7^8$ with $d_1 \ge 5$)** stays `< 1` or hits `1.00000000` at $t = 8$!
   - *(Specifically: sample pure-inactive `[8, 2]_7` dual subcodes $U_2 \le \mathbb{F}_7^8$ with $d_1(U_2) \ge 5$ — does $C_7^{\boxtimes 8}[U_2^\perp]$ have $\vartheta / \vartheta^8 < 0.977142$ or $= 1.0$? If `< 0.977142`, that would attack $d_2(W_5) = 8$ on `(13, 8)`!!)*
2. **`G10-F2` — Mid-Density `(8, 4)` Sporadic Hunt (`|E| in [1650, 2250]`) & `d(W_5) = 5..8` `(13, 8)` MILP/CP-SAT:**
   - Because greedy `|E|`-minimization pulls `(8, 4)` codes into `C_7[K_{343}]` (`1028`) or `H_{(1,2,3)}[K_{49}]` (`1562`), run targeted SA maximizing $\vartheta(H_D)$ (or sampling mid-density `|E| in [1650, 2250]`, matching `D_sp`'s `87.1%` edge density!) to test whether ANY sporadic `(8, 4)` code beats `0.8533555519`!
   - Test our updated `(13, 8)` 190-orbit MacWilliams MILP (`d_1 >= 5`, `44/189` forbidden, active in `[24, 264]`) with `A_j in 6Z_>=0` using OR-Tools CP-SAT / HiGHS on the individual $d_1 = 5, 6, 7, 8$ slices (`d_1 = 8` has only `~90` active-allowed orbits!).
3. **`G10-F3` — Exact Closed-Form/Symmetry Anatomy of `H*` (`0.9916920374`) & Higher-Codim `j = 3, t = 8..9` Test:**
   - Extract the optimal LP edge weights on the unique `[7, 2]_7` extremum $H^* = \begin{pmatrix}1&2&0&0&2&3&3\\0&0&1&2&2&3&6\end{pmatrix}$ (`|E| = 44`) to see if `0.9916920374` has an analytic closed form (just like `Hex_7` gave `0.8768404344`!), and probe `[9, 3]_7` dual subcodes ($d_1 \ge 5, d_2 \ge 8$) on $C_7^{\boxtimes 9}[U_3^\perp]$ (`N = 7^6`, `~3^9/343 ~ 57` edges!).
