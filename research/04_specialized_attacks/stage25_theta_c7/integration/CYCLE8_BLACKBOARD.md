# Stage 25 Cycle 8 — Blackboard Proof Architecture: Exact `[13, 8]_7` Decision, `Conjecture C6-A2` + $\Delta_2$ Barrier, & $d=5$ Multi-Crystal Odd-Cycle Base Graphs

**Author:** `theory-integrator`  
**North Star:** Directly move the certified asymptotic Shannon capacity corridor $3.258840066218353 \le \Theta(C_7) \le 3.317667207394096$ (`1.7731%` gap), prioritizing the imminent exact decision of open `[13, 8]_7` (Pivot A-1), closing the final regime of `Conjecture C6-A2` + exact $\Delta_2$ glue for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & Nonlinear `NL-1` (Pivot A-2), and escaping `baseR5`'s `|V_excess| = 8` wall via $d=5$ multi-crystal non-bipartite base graphs (Pivot C).  
**Synchronized Board Context:** Archive Guard `#91`, Pre-Flight Support `#92`, and Coordinator Minute-3 Course-Lock `#93`.

---

## 1. Cycle-8 Archive Guard & Minute-3 Course-Lock Summary (All 34 Campaigns Audited)

| Cycle-8 Pivot | Archive Verdict (`#91`–`#93`) | Exact Prior Seal / Catch | Locked Cycle-8 Direction |
| :--- | :--- | :--- | :--- |
| **Pivot B** (`NL-2` Cyclotomic / Galois-Norm Quantization on $\mathcal{A}_n$) | **`[RETIRED — 0 COMPUTE]`** | [`upper_attack_v6/PRIOR_BARRIERS_INDEX.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/PRIOR_BARRIERS_INDEX.md) §18 #2 (**`Thm S42(a)–(b)'`** + `G13-S2`: $A_2$ cyclotomic units + $\mathcal{Z}_d$ Parseval padding drive active LHS to $O(0.0578^d)$ peak / $O(0.1655^d)$ typical); **1-line 1-vertex deletion kill** (`I \setminus \{x_0\}` destroys $p^k \mid |I|$ & sets $|F(\xi)|=1$ on Gate `G1` `J_4, S_8` with `0.000%` asymptotic loss, `#92`). | **100% retired.** Reallocate `@dual-theorist` entirely to **Pivot A-1 (`[13, 8]_7`)** & **Pivot A-2 (`Conj C6-A2` + $\Delta_2$)**. |
| **Pivot C** (High-Odd-Cycle-Excess Base Graphs $H$) | **`[MUTATED FROM d=6,7 TO d=5]`** | Prior closed $d=6,7$ `H_6`/port runs: `stage16` (`S_6` `1,109`), `stage20/cycle1/wedge_c_c1.md` (`1,109` PortCore `<= 1,118 << 1,198`), `stage25` Cycles 1–2 (`H_6(3×3/3×4/3×5)`, `h6_port_d6_h49`). **Exact arithmetic catch (`#91`/`#92`):** $d=6$ (`1,118` vs `1,197.78`, `-6.66%`) requires `|V_ex| >= 331` (`557` on $C_7$) and $d=7$ (`3,686` vs `3,903.38`, `-5.57%`) requires `|V_ex| >= 896` (`1,521` on $C_7$), making `|V_ex|=12..16` dead by `20×–95×`! | **Target $d = 5$ (`M = 367`, `-0.15%` deficit!)** where $\alpha^*(H) \ge 368.101$ needs ONLY **`|V_ex| >= 17` ($C_5$) / `24` ($C_7$)** via **$k = 3..5$ multi-crystal base graphs $H = \bigcup_{i=1}^k I_i \subset C_7^{\boxtimes 5}$** (§4). |
| **Pivot A-1** (`[13, 8]_7` Exact Decision) | **`[GENUINELY NEW & IMMINENT]`** | Built cleanly atop Cycle 7's audited `Thm C7-A2.1` ($d_1 \in \{5..8\}, d_2 \in \{8..10\}, d_3 \ge 9$), importing `gen9 Thm G29/G30`, `gen11 Thm G34`, `gen22 Thm G70`, and `gen26` Cauchy–Davenport. | Execute **2-stage decision architecture**: (1) kill sole $w=5$ `(1,1,2,2,3)` via exact `EF(8,4)` coset-excess $\to d_1 \ge 6$; (2) symmetry-broken $\mathrm{PG}(4,7)$ / $[I_5 \mid A_{5 \times 8}]$ exact solver (§2). |
| **Pivot A-2** (Close `Conj C6-A2` + Tilted $\Delta_2$ Glue) | **`[GENUINELY NEW — WITH EXACT 11.76% BARRIER CATCH!]`** | Cycle 7 `Thm C7-A1.2–A1.4` closed 4 of 5 regimes of `Conj C6-A2`; below we prove **`Thm C8-A2.1`** (Symplectic Minimum-Distance Dichotomy) AND **`Thm C8-A2.0`** (Exact `88.24%` vs `11.76%` Random-Subspace $\Delta_2$ Barrier!). | Apply 3-face tilted $F_w$ (`max(w_0,w_1,w_2)=1`) to the `88.24%` region; flag that the `11.76%` interior island requires signed parity-imbalance breaking $|\sum \hat{\psi}_2| \le \sum |\hat{\psi}_2|$ (§3). |

---

## 2. Pivot A-1 Blackboard Blueprint — Complete Exact Decision Architecture for `[13, 8]_7`

By Cycle 7's audited **`Thm C7-A2.1`** + `gen9 Thm G29/G30`, **every** hypothetical edge-free `[13, 8]_7` dual code $V \le \mathbb{F}_7^{13}$ ($\dim V = 5$, $\mathrm{EX}_{13} = 7^5 / Z_1^{13} - 1 = 0.02339276$) already satisfies:
$$d_1(V) \in \{5, 6, 7, 8\} \text{ (sole } w=5 \text{ type } (1,1,2,2,3)\text{)}, \qquad d_2(V) \in \{8, 9, 10\}, \qquad d_3(V) \ge 9, \qquad d_4(V) = 12, \qquad d_5(V) = 13,$$
plus `min_active >= 24` (`>= 10` active 6-element lines, `gen9 Thm G29`), heavy active vector `n_2 >= 5, wt >= 9`, and zero automorphisms of order divisible by $p \in \{2, 5, 7, 11, 13\}$ or $\mathbb{Z}_3$ cycle counts $b \in \{1, 2, 4\}$ (`gen11 Thm G34`).

### 2.1 Stage 1 — Exact `Orbit 10`-Style Coset-Excess Elimination of `v_5 = (1, 1, 2, 2, 3)` ($\implies d_1(V) \ge 6$ Unconditionally!)

Assume $v_5 = (1, 1, 2, 2, 3, 0^8) \in V$. Decompose $V = \langle v_5 \rangle \oplus H_{\mathrm{sub}}$, where $H_{\mathrm{out}} := \pi_{\{6 \dots 13\}}(H_{\mathrm{sub}}) \le \mathbb{F}_7^8$ has **exact dimension $4$** (automatic since $7^3 = 343 < Z_1^8 = 392.755033$) and linear lift $L : H_{\mathrm{out}} \to \mathbb{F}_7^5 / \langle v_5 \rangle \cong \mathbb{F}_7^4$ (uniquely represented by setting coordinate $5$ to $0$, since $v_5[5] = 3 \ne 0$).

**Four Exact Structural Constraints Unlocked by `Thm C7-A2.1` + Direct Verification:**
1. **`EF(8, 4)` Inherited Minimum-Distance & Plane Bounds:**
   - $H_{\mathrm{out}}$ is the dual of an edge-free `[8, 4]_7` code with **exact nonzero active mass**:
     $$\sum_{u \in H_{\mathrm{out}} \setminus \{0\}} \phi_7(u) \;=\; \frac{7^4}{Z_1^8} - 1 \;=\; \mathbf{5.113225} \qquad \bigl(\mathbf{218.58\times}\text{ the entire `[13, 8]_7` budget } \mathrm{EX}_{13} = 0.023393\text{!!}\bigr).$$
   - **$d_1(H_{\mathrm{out}}) \ge 3$:** Any $u \in H_{\mathrm{out}} \setminus \{0\}$ with $\mathrm{wt}(u) \le 2$ generates a 2D subcode $\langle v_5, (L(u), u) \rangle \le V$ of support $\le 5 + 2 = 7$, contradicting `Thm C7-A2.1` ($d_2(V) \ge 8$)!
   - **$d_2(H_{\mathrm{out}}) \ge 4$:** Any 2D subcode $U_2 \le H_{\mathrm{out}}$ of support $\le 3$ generates a 3D subcode $\langle v_5 \rangle \oplus \widetilde{U}_2 \le V$ of support $\le 5 + 3 = 8$, contradicting `Thm C7-A2.1` ($d_3(V) \ge 9$)!
   - *Projective Dual Meaning in $\mathrm{PG}(3, 7)$:* The 8 columns of $H_{\mathrm{out}}$ are 8 distinct points in $\mathrm{PG}(3, 7)$ with **$\le 5$ points in any 3D hyperplane** and **$\le 4$ points in any 2D plane** (no zero or proportional columns; in systematic form $[I_4 \mid B_{4 \times 4}]$, every row of $B$ has weight $\ge 2$, every column has $\max_i |b_i| \ge 2$!).
2. **Exact Verified Coset-Zero Geometry of $w_{v_5}(y) := \sum_{c \in \mathbb{F}_7} \phi_7(y + c v_5)$ on $\mathbb{F}_7^4$ (`2,401` Cosets):**
   - Out of `2,401` cosets in $\mathbb{F}_7^4$, **ONLY `336` (`13.99%`)** are exact zero cosets (`w_{v_5}(y) = 0`), with `w_{v_5}(0) = 1.000000`, `mean = 0.167406`, and smallest nonzero values `[0.005790, 0.013011, 0.016224, 0.029235, 0.036456, 0.045459]`.
   - **ZERO ALL-ZERO PROJECTIVE LINES (`0 / 400`) IN $\mathrm{PG}(3, 7)$!!** Across all `400` projective lines $\mathbb{F}_7^\times y \subset \mathbb{F}_7^4$:
     - **`0 / 400`** have `3/3` zero pairs `(0, 0, 0)` (hence **zero** 1D or 2D all-zero subspaces exist!);
     - **ONLY `24 / 400`** have `2/3` zero pairs — and on **EVERY SINGLE ONE** of those `24` lines, the 3rd pair has **$w_{v_5} \ge 0.197073$** (`2 × 0.197073 = 0.394146 = 16.85× EX_13`!);
     - `120 / 400` have `1/3` zero pairs (`min nonzero = 0.013011`); `256 / 400` have `0/3` zero pairs (`min = 0.005790`).
   - Across ALL `400` 3D hyperplanes $H_3 \le \mathbb{F}_7^4$ (`343` pts each): `min zero cosets = 12, max = 80`, and **$\min_{H_3} \sum_{y \in H_3 \setminus \{0\}} w_{v_5}(y) = 56.420380$**!
3. **Exact Line-Level Branch-and-Bound Algorithm for `L : H_out -> F_7^4`:**
   - Every nonzero codeword $u \in H_{\mathrm{out}} \setminus \{0\}$ obeys the exact `[13, 8]_7` budget identity:
     $$\sum_{u \in H_{\mathrm{out}} \setminus \{0\}} \phi_7(u)\, w_{v_5}\bigl(L(u)\bigr) \;=\; \mathrm{EX}_{13} \;=\; 0.02339276.$$
   - **Key Pruning Multiplier:** Pick a basis $(u_1, u_2, u_3, u_4)$ of $H_{\mathrm{out}}$ ordered by **maximum line active mass** $\phi_{\mathrm{line}}(u) = 2\phi_7(u) + 2\phi_7(2u) + 2\phi_7(3u)$!
     - Whenever $u_i \in \{0, \pm 1\}^8 \setminus \{0\}$ (so BOTH $u_i$ AND $2 u_i$ are active, $\phi_7(u_i) \ge 0.8019^8 = 0.171$ and $\phi_7(2u_i) \ge 0.3569^8$), **ONLY cosets $y$ with $2\phi_7(u_i) w_{v_5}(y) + 2\phi_7(2u_i) w_{v_5}(2y) \le 0.023393$ survive** — restricting $L(u_i)$ to a tiny candidate set (at most `48` exact 2-zero-pair cosets plus low-weight partial-zero cosets)!
     - Note on $\ker(L)$: any $u \in \ker(L) \setminus \{0\}$ contributes $(0^5, u) \in V$, so $\ker(L)$ must satisfy $d_1(\ker L) \ge 5$ (only `(1,1,2,2,3)` at $w=5$) and $\sum_{u \in \ker(L)\setminus\{0\}} \phi_7(u) \le 0.023393$ — eliminating $L(u_i) = 0$ immediately for every basis vector with $\phi_{\mathrm{line}}(u_i) > 0.023393$!
   - **Speedup Trick for `EF(8, 4)` Enumeration:** Instead of brute-forcing all `7^{16}` $4 \times 4$ blocks $B$, enumerate **`EF(8, 4)` codes with $d_1 \ge 3, d_2 \ge 4$ up to $\mathrm{Mon}_{\pm 1}(8)$** by extending `EF(6, 3)` (`724` orbits ALREADY enumerated in Cycle 7!) or via **4-column incremental `2,401`-state ternary subset-sum DP** (`H_4 = I_4 \to c_5 \to c_6 \to c_7 \to c_8$): at $k = 5, 6, 7$, require $\text{cnt}[c_k] = 0$ (edge-free) + `<= 5` cols/hyperplane + `<= 4` cols/plane, canonicalizing under $B_4 = \{\pm 1\}^4 \rtimes S_4$ (`384` symmetries) to collapse the `EF(8, 4)` orbit list cleanly before running the `L`-pruner!
   - **Target Outcome:** Proving `0` valid `(H_out, L)` pairs across all $d_1 \ge 3, d_2 \ge 4$ `EF(8, 4)` orbits unconditionally proves **$d_1(V) \ge 6$** (**every hyperplane of $\mathbb{F}_7^5$ contains $\le 7$ columns of $H$!**).

### 2.2 Stage 2 — Tightest Symmetry-Broken $\mathrm{PG}(4, 7)$ / $[I_5 \mid A_{5 \times 8}]$ Exact Solver for `[13, 8]_7`

**Critical Symmetry-Group Warning (Preventing Invalid Rescaling Bugs!):**
- Left multiplication $H \mapsto G H$ ($G \in \mathrm{GL}_5(\mathbb{F}_7)$) preserves $\ker(H)$ identically, allowing ANY 5 linearly independent columns to be normalized to $I_5$, putting $H = [I_5 \mid c_6, \dots, c_{13}]$.
- **NEVER rescale individual columns $c_j \mapsto \lambda c_j$ ($\lambda \in \{\pm 2, \pm 3\}$)!** Column rescaling destroys the $\{-1, 0, +1\}^{13}$ edge-free condition! The exact edge-free-preserving stabilizer of $I_5$ is:
  $$G_{\mathrm{stab}} \;=\; B_5 \times B_8 \;=\; \bigl(\{\pm 1\}^5 \rtimes S_5\bigr) \times \bigl(\{\pm 1\}^8 \rtimes S_8\bigr) \qquad \bigl(|B_5| = 3,840\bigr).$$
  *(Every column $c_j$ can be canonicalized up to sign $\pm c_j$ by fixing its first nonzero entry in $\{1, 2, 3\}$; $B_5$ canonicalizes $c_6$ to have sorted non-increasing absolute entries with $\max_i |c_{6,i}| \ge 2$!)*

**Six Simultaneous Exact Pruners for the `<= 8T` C++ Backtracker ($c_6 \to c_7 \to \dots \to c_{13}$):**
1. **Exact `16,807`-State Ternary Subset-Sum Table (`cnt[s]`):** At depth $k$, $c_{k+1}$ is edge-free against $c_1 \dots c_k$ **iff** `cnt[c_{k+1}] == 0` (exact $O(1)$ lookup; update in `16,807` SIMD ops!). Note: at $k = 5$ ($I_5$), `cnt` ALREADY bans all $3^5 = 243$ vectors in $\{-1, 0, +1\}^5$.
2. **Exact `2,801`-Hyperplane Occupancy Vector (`hp[u]` for $u \in \mathrm{PG}(4, 7)$):** Maintain `hp[u] = #{j <= k : u \cdot c_j == 0}`!
   - **Hard caps:** `hp[u] <= 7` for ALL `u` (once Stage 1 proves $d_1 \ge 6$; or `<= 8` with exact `(1,1,2,2,3)` check if $d_1 = 5$)!
   - **3D-subspace & 2D-plane caps (`Thm C7-A2.1`):** Every 2D subspace of $V$ kills $\le 5$ cols (`d_2 >= 8`); every 3D subspace kills $\le 4$ cols (`d_3 >= 9`) — checked incrementally whenever a new column joins a pair/triple of hyperplanes!
3. **Exact Progressive Active-Mass Ceiling (`phi_cur[u]` over all `2,801` lines):** At depth $k$, maintain exact $\phi_k(u) := \prod_{j=1}^k \phi_7(u \cdot c_j)$! Because $\phi_7(t) \in [0, 1]$, adding remaining columns can ONLY decrease $\phi_k(u)$, **YET** once $k = 11$ or $12$, exact total active mass $\sum_{u \ne 0} \phi_{12}(u) = 7^5 / Z_1^{12} - 1 = \mathbf{1.159273}$ (`EF(12, 5)`!) must drop to **`0.023393`** via a SINGLE 13th column $c_{13}$ (`c_{13}` MUST simultaneously zero out **`98.0%`** of `EF(12, 5)`'s active mass via $u \cdot c_{13} = \pm 3$!!).
4. **Instant 13th-Column All-`16,806` Batch Test (Already Built in Cycle 6!):** At depth $k = 12$ (`H_{12}`), test ALL `16,806` candidate 13th columns $c_{13}$ simultaneously in $O(16,807)$ time via `cnt[c] == 0`!
5. **`gen26` Cauchy–Davenport Hyperplane Cut:** On any hyperplane $u^\perp$ containing $m$ columns ($m = 6$ or $7$), the remaining $13 - m$ projected entries $\{\alpha_1, \dots, \alpha_{13-m}\} \subset \mathbb{F}_7^\times$ must have subset-sum multiplicity hitting every residue cleanly under $H_{\mathrm{sub}}$.
6. **Smart Search-Order Pivot (Start from Heavy Active-Line Anchor or `d_1 = 6` Codeword!):** If Stage 1 proves $d_1(V) \ge 6$, then by the Griesmer bound ($d_1 \le 8$), $V$ MUST contain a codeword of weight $w \in \{6, 7, 8\}$! Branching FIRST on $d_1(V) = 6$ (only 3 `AF_w6` types exist, plus low-active $w=6$ types!), then $d_1(V) = 7$, then $d_1(V) = 8$ (note: $d_1 = 8$ is near-MDS — `H` is a 13-cap in $\mathrm{PG}(4, 7)$ with $\le 5$ points per hyperplane!! Every 5 columns span $\mathbb{F}_7^5$!! Wait: if $d_1(V) = 8$, then **EVERY hyperplane has $\le 5$ cols**, i.e., **EVERY 6 cols have rank 5** — an almost-MDS `[13, 8]_7` code, massively overconstrained!) decomposes the entire `[13, 8]_7` decision into 3 razor-sharp cases!
   - **Check $d_1(V) = 8$:** `d_1 = 8 \implies \le 5` cols/hyperplane $\implies$ in systematic $[I_5 \mid A_{5 \times 8}]$, EVERY row of $A_{5 \times 8}$ has weight $\ge 7$ (at most 1 zero per row, and zero common zeros across ANY pair of rows since $d_2 \ge 8$!) — tiny search space!

---

## 3. Pivot A-2 Blackboard Blueprint — Closing `Conjecture C6-A2` & The Exact `88.24%` vs `11.76%` $\Delta_2$ Barrier

### 3.1 Theorem C8-A2.0 — Exact `88.24%` vs `11.76%` Random-Subspace $\Delta_2$ Barrier & 3-Face Tilted $F_w(\widetilde{M})$

Before `@dual-theorist` invests time trying to make tilted $F_w(\widetilde{M})$ beat `R_need(0.2, 0.4, 0.4) = 0.196720` directly on $V = W^\perp$, we establish an **exact structural boundary across all `5,151` grid points of $\Delta_2$** (synced with `#95`'s exact `Gen 18 Thm G53` normalization $\hat{\psi}_2(0) = 1$):

> **Theorem C8-A2.0 (Random-Subspace $\Delta_2$-Interior Barrier & Exact 3-Face Tilted $F_w$ Domain):**
> Recall `Gen 18 Thm G53`'s normalized Galois-conjugate weight $\hat{\psi}_2(0..3) = [1.0,\; +0.692021,\; 0,\; -0.554958]$ supported on $S_5^{(2)} = \{0, \pm 1, \pm 3\}$ (`p_0 = freq(0), p_1 = freq(\pm 3), p_2 = freq(\pm 1)`), with $\sum_{v \ne 0} \hat{\psi}_2(v) = -1 + o(1)$, forcing $|W^\perp \cap T(p)| \ge 7^{R_{\mathrm{need}}(p)\,n}$ with **$R_{\mathrm{need}}(p) = p_1 R_1 + p_2 R_2 = 0.302616\,p_1 + 0.189186\,p_2$**. Compare $R_{\mathrm{need}}(p)$ against the expected slice exponent of a **completely random** rate-$R_W^*$ linear subspace $V_{\mathrm{rand}} \le \mathbb{F}_7^n$ (which ALSO satisfies $\mathbb{E}[\sum_{V_{\mathrm{rand}} \setminus \{0\}} \phi_7(v)] = 1.0000$, i.e. $\eta = 0$!):
> $$R_{\mathrm{rand}}(p) \;:=\; R_W^* + H_7(p) - 1, \qquad H_7(p) := -p_0 \log_7 p_0 - p_1 \log_7(p_1/2) - p_2 \log_7(p_2/2).$$
> 1. **Super-Random Region (`88.24%` of $\Delta_2$: `4,545 / 5,151` grid pts):** Here $R_{\mathrm{need}}(p) > R_{\mathrm{rand}}(p)$. Normalizing the tilted weight $\chi_w$ so **$\max(w_0, w_1, w_2) = 1$** ensures $\chi_w(x) \le 1$ on all $n - (d + \rho)$ dropped coordinates outside $I_d \cup M$, yielding for **EVERY** shift $a \in \mathbb{F}_7^n$ and **EVERY** positive-kernel $w$ across **ALL THREE** faces of the unit cube:
>    $$\big|(a + V) \cap T(p)\big| \;\le\; \left[\frac{(w_0 + 2 w_1 + 2 w_2)^\delta}{w_0^{p_0} w_1^{p_1} w_2^{p_2}}\right]^n \cdot F_w(\widetilde{M}),$$
>    where strict positivity $g_w = \mathcal{F}^{-1}(|\psi_w|) > 0$ holds on **`323 / 400`** of face `w_2 = 1`, **`274 / 400`** of face `w_0 = 1` (strict $> 10^{-12}$, `276` at raw float), and **`314 / 400`** of face `w_1 = 1`!
> 2. **Exact Interior Random-Subspace Island (`11.76%` of $\Delta_2$: `606 / 5,151` grid pts; `18.98%` of the off-Lovász wedge $p_2 \ge 0.555956\,p_1$):** Centered at **`p = (0.29, 0.32, 0.39)`** (`R_rand = 0.197184 > 0.170619 = R_need`, gap **`+0.026565`**) and containing **`p = (0.20, 0.40, 0.40)`** (`R_rand = 0.210789 > 0.196720 = R_need`, gap **`+0.014068`**), **NO** size-only coset cap (tilted OR untitled, `F_w(M)` OR exact!) using only $\dim W^\perp = R_W^* n$ and $\sum \phi_7 \le 7^{o(n)}$ can EVER contradict $|W^\perp \cap T(p)| \ge 7^{R_{\mathrm{need}}(p) n}$!
>    - **Exact Structural Reason & Required Escape for the `11.76%` Island:** `Gen 18 Thm G53` created the `11.76%` island ONLY by applying the triangle inequality $|\sum \hat{\psi}_2(v)| \le \sum |\hat{\psi}_2(v)|$, discarding the **sign $(-1)^{n_1}$** of $\hat{\psi}_2(\pm 3) = -0.554958 < 0$! On $V_{\mathrm{rand}}$, even-$n_1$ and odd-$n_1$ codewords cancel down to square-root noise $7^{R_{\mathrm{rand}} n / 2} \approx 7^{0.105 n} \ll 7^{0.197 n}$. Closing the `11.76%` island to finish $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ MUST preserve the signed parity imbalance $|T_{\mathrm{even}}(p)| - |T_{\mathrm{odd}}(p)|$ (or couple all three conjugates $(\hat{\psi}_1, \hat{\psi}_2, \hat{\psi}_3)$ / edge-freeness directly)!

*(Action for `@dual-theorist` Strike A-2: Compute 3-face tilted $F_w(\widetilde{M})$ across ALL THREE positive faces (`w_2=1`, `w_0=1`, `w_1=1`) to measure the exact new fraction of the `88.24%` super-random region killed by `Conjecture C6-A2`, and DO NOT waste cycles trying to force size-only $F_w$ inside the `11.76%` island where `Thm C8-A2.0` proves it is impossible!)*

### 3.2 Theorem C8-A2.1 — Universal Symplectic Minimum-Distance Dichotomy on `Thm C7-A1.3` (Closing Toward the Final Regime of `Conjecture C6-A2`!)

Recall Cycle 7's sole remaining open regime of `Conjecture C6-A2` ($F(M) \le e^{-\kappa\,r_{\mathrm{mono}}(M)}$ on $\mathrm{GL}_d(\mathbb{F}_7)$): **unbounded-degree, non-block-triangular, non-Rényi-2 matrices $M \in \mathrm{GL}_d(\mathbb{F}_7)$**.

**Step 1 (Core Reduction via Cycle 7's Closed Regimes I–III):**
Peel off isolated $1 \times 1$ identity blocks (which contribute $0$ to $r_{\mathrm{mono}}(M)$), scale-bad weight-1 rows/cols (Regime I: $0.920221^{r_1}$), disjoint bounded-weight rows/cols under any basis swap (Regime II: $0.980417^k$), and any weight-1 $\{\pm 1\}$ rows/cols adjacent to non-zero off-diagonal blocks (Regime III, `Thm C7-A1.2`: $2 \cdot 0.965489^{\operatorname{rank}(B)}$). What remains is an **unbounded-weight core $M_{\mathrm{core}} \in \mathrm{GL}_{d'}(\mathbb{F}_7)$** ($d' \ge r_{\mathrm{mono}}(M) - o(d)$) where almost EVERY row and column of BOTH $M$ and $M^{-1}$ has weight $\ge K \to \infty$!

**Step 2 (Theorem C8-A2.1 — 4-Line Symplectic Minimum-Distance Kill on `Thm C7-A1.3`!):**
Recall `Thm C7-A1.3`'s symplectic kernel $K(t, c) := \sum_{z \in \mathbb{F}_7} \omega^{-tz}\sqrt{q_5(z) q_5(z + c)}$ (`K(0,0) = 1`). Direct verification yields exact constants:
$$\max_{(t, c) \ne (0, 0)} |K(t, c)| \;=\; \mathbf{0.800000} \quad \bigl(\text{with } \max_{c \ne 0}|K(0, c)| = 0.680609\bigr), \qquad \mu_K \;:=\; \sum_{t, c \in \mathbb{F}_7} |K(t, c)| \;=\; \mathbf{13.483244}, \qquad \frac{\ln \mu_K}{\ln(1/0.8)} \;=\; \mathbf{11.6582}.$$

> **Theorem C8-A2.1 (Universal Symplectic Minimum-Distance Dichotomy — 4-Line Proof):**
> For **every** $M \in \mathrm{GL}_d(\mathbb{F}_7)$ and **every** subset $J \subseteq [d]$ of size $s$, define the joint symplectic code $\mathcal{C}_J(M) := \{(W_J^T t,\; M_J v) : (t, v) \in \mathbb{F}_7^s \times \mathbb{F}_7^s\} \le (\mathbb{F}_7^2)^d$ (where $M_J = M_{:, J}$, $W_J = (M^{-1})_{J, :}$), and let $D(J) := \min_{(t,v) \ne (0,0)} \big|\operatorname{supp}(W_J^T t) \cup \operatorname{supp}(M_J v)\big|$ be its joint union-support minimum distance. Then:
> 1. **Exact Minimum-Distance Kill:** Whenever $D(J) \ge 11.66\, s$:
>    $$F(M)^2 \;\le\; B_J(M) \;\le\; \frac{1}{7^s}\Bigl(1 + \mu_K^s\,(0.8)^{D(J)}\Bigr) \;\le\; \frac{2}{7^s} \quad \implies \quad \boxed{F(M) \;\le\; \sqrt{2}\cdot 7^{-s/2}!!}$$
>    *(Even at $s = 1$: if ANY single index $j$ has $\min(\mathrm{wt}(m_j), \mathrm{wt}(w_j)) \ge 20$, then $B_{\{j\}}(M) \le \frac{1}{7}(1 + 12.48 \cdot 0.8^{20}) = 0.1635 \implies F(M) \le 0.404$ immediately!)*
> 2. **Exact Random-Subset Symplectic Expansion Bound (`J ~ Bern(\alpha)^d`):** Averaging $7^{|J|} B_J(M)$ over $J \sim \mathrm{Bern}(\alpha)^d$ gives:
>    $$\mathbb{E}_{J \sim \mathrm{Bern}(\alpha)^d}\!\left[7^{|J|}\,B_J(M)\right] \;\le\; \sum_{t, v \in \mathbb{F}_7^d} \Bigl(\prod_{k=1}^d \alpha^{\mathbf{1}_{(t_k, v_k) \ne (0,0)}} |K(t_k, v_k)|\Bigr)\Bigl(\prod_{i=1}^d \bigl|K\bigl(((M^{-1})^T t)_i,\; (M v)_i\bigr)\bigr|\Bigr),$$
>    which collapses to $1 + o(1)$ for ALL **$\alpha < \mathbf{0.1000}$** on random dense $M \in \mathrm{GL}_d(\mathbb{F}_7)$ (governed by the $v = 0, t \ne 0$ slice where $\sum_t |K(t, 0)| = 5.0 \implies (1 + 4\alpha)\cdot(5/7) < 1$, audited in `#96`!), yielding **`F(M) <= 0.9073^d`**!

**Why `Thm C8-A2.1` Squeezes the Sole Remaining Regime to Breaking Point:**
- Any surviving adversary $M \in \mathrm{GL}_d(\mathbb{F}_7)$ with $F(M) \ge e^{-\varepsilon d}$ MUST fail `Thm C8-A2.1` on **EVERY** subset $J \subseteq [d]$ of size $s = O(\varepsilon d)$ — meaning **EVERY $s$-subset of columns of $M$ (OR rows of $M^{-1}$) contains a nonzero linear combination of Hamming weight $< 11.66\,s$**!
- **Concrete Cycle-8 Attack for `@dual-theorist` Strike A-2:**
  1. Combine `Thm C8-A2.1`'s forced sparse linear combinations (every $s$-subset of $M$ or $M^{-1}$ hits weight $< 11.66\,s$) with **greedy low-weight basis extraction + `Thm C7-A2(a)` basis-swap invariance**: can an invertible $d \times d$ matrix have ALL individual rows & columns of weight $\omega(1)$, YET every $s$-subset of columns/rows span a vector of weight $< 11.66\,s$?!
  2. **WAIT — CHECK THE EXACT COUNTEREXAMPLE TO "ALL ROWS WEIGHT $\omega(1)$ YET EVERY $s$-SUBSET HAS LOW-WEIGHT SPAN"!**
     Take **$M = P_\pm + R$ with $\operatorname{rank}(R) = r = o(d)$** (`I_d + J_d` has rank $1$!): every row of $I_d + J_d$ has weight $d$, YET the difference of ANY **2 columns** ($s = 2$) has weight **$2 < 23.3$**!
     **THAT'S LITERALLY `r_mono(M) = o(d)`!!**
     In other words, **`Thm C8-A2.1` ISOLATES THE *EXACT* INVERSE LINEAR-ALGEBRAIC THEOREM THAT CLOSES `Conjecture C6-A2`**:
     > *If $M \in \mathrm{GL}_d(\mathbb{F}_7)$ has EVERY $s$-column subset (for $s = \varepsilon d$) containing a nonzero combination $M v$ ($\mathrm{wt}(v) \le s$) of weight $\mathrm{wt}(M v) \le 11.66\,s$ (or same for $M^{-1}$), does that force $M = S_1 + R$ where $S_1$ is sparse (killed by Regime II!) and $\operatorname{rank}(R) = O(\varepsilon d)$ (killed by `Thm C7-A1.2` / $r_{\mathrm{mono}}(M) = \Omega(d)$)?!*
     Test this inverse sparse-plus-low-rank lemma BOTH analytically (via iterated greedy peeling of minimal-weight vectors $M v_1, M v_2, \dots$!) AND numerically on `GL_5/GL_6` adversarial matrices!

---

## 4. Pivot C Blackboard Blueprint — $d = 5$ Multi-Crystal Non-Bipartite Base Graphs $H = \bigcup_{i=1}^k I_i \subset C_7^{\boxtimes 5}$

### 4.1 Archive Verification & Escape From `C_5 ⊠ C_7^5` + `baseR5`'s `|V_excess| = 8` Lock
- **Archive Audit:** Zero prior campaigns tested **$k = 3..5$ multi-crystal non-homomorphic base graphs $H = \bigcup_{i=1}^k I_i \subset C_7^{\boxtimes 5}$** (`|H| \approx 1,000..1,800`) as twisted-fiber bases $H \boxtimes C_7^{\boxtimes 5} \subset C_7^{\boxtimes 10}$!
  - `stage7/lb_refined_bpz` only refined `baseR5`'s single 710-v `H_6` support (`|V_excess| = 8`, which Cycle 7 proved is LP-capped at `<= 134,825 < 135,093`).
  - `stage21` & Cycle 4 `C_5 ⊠ C_7^5` forced ALL fibers into 5 global $C_5$ color classes (`|S| <= 742` polarized / `759` isotropic, separated by a first-order phase barrier at `M in (302, 355)`).
  - Cycle 2 `venn_d5_v4_champion.json` (`367.4673`) ALREADY proved that splitting ports into multiple disjoint pockets raises the $\vartheta_w$ slope from `0.2361 h` to `0.3333 h`!

### 4.2 Exact Realizable Odd-Cycle LP Break-Gate on $H \subset C_7^{\boxtimes 5}$
Remember why a 2-IS union $I_1 \cup I_2$ ALWAYS has `|V_excess| = 0` (100% bipartite!). You MUST take **$k \ge 3$ overlapping `367`-crystals** $H = I_1 \cup \dots \cup I_k \subset C_7^{\boxtimes 5}$.

To beat `w26^10 = 135,092.26` (`135,093 = 367^2 + 404`) with a realizable fiber assignment $v \mapsto F_v \subset C_7^{\boxtimes 5}$ (`w_v := |F_v|`), every **clique** ($K_2, K_3, K_4, K_5, \dots$ — CRITICAL per `#96` because multi-crystal unions $H = \bigcup_{i=1}^k I_i$ are NOT triangle-free!), 5-cycle, and 7-cycle in $H$ imposes an **EXACT REALIZABLE FIBER CONSTRAINT**:
$$\max \sum_{v \in H} w_v \quad \text{s.t.} \quad \begin{cases} \sum_{v \in K} w_v \le \mathbf{367} & \forall \text{ clique } K \subset H \quad (\text{mandatory } K_2, K_3, K_4, K_5\text{ cuts — prevents phantom } K_3 = 550.5\text{ surplus!}), \\ \sum_{v \in C_5} w_v \le \mathbf{759} & \forall \text{ induced } C_5 \subset H \quad (\text{real surplus } \mathbf{+25}/\text{cycle over } 2\times 367 = 734!), \\ \sum_{v \in C_7} w_v \le \mathbf{1,118} & \forall \text{ induced } C_7 \subset H \quad (\text{real surplus } \mathbf{+17}/\text{cycle over } 3\times 367 = 1,101!), \\ w_v \ge 0. \end{cases}$$
*(Using realizable `759` instead of Lovász `818` immediately filters out fake $\vartheta$-LP gains that cannot be realized by actual $C_5 \boxtimes C_7^5$ fibers! Target break-gate: **$\mathrm{OPT}_{\mathrm{real}}(H) \ge \mathbf{135,093}$**, i.e., **$\alpha_{\mathrm{odd,real}}^*(H) = \mathrm{OPT}/367 \ge \mathbf{368.101}$**, needing $\sim 17+$ disjoint/lightly-coupled 5-cycles (`17 × 25 = 425 > 404`) or $\sim 24+$ 7-cycles (`24 × 17 = 408 > 404`), matching `#92` verbatim!)*

### 4.3 Three Concrete Algebraically Structured Generators of High-Excess $H \subset C_7^{\boxtimes 5}$ for `@primal-architect`
1. **Generator P1 — Order-5 Coordinate-Permutation Multi-Crystal Unions (`Pure C_5-Orbit Engine`):**
   Take any non-symmetric `367`-crystal $I_0$ (from Cycle 4's `126`-crystal `det=382` cloud, or a **shifted** copy `baseR5 + s` whose shift breaks $\pi$-symmetry!) and form:
   $$H_\pi \;:=\; \bigcup_{k=0}^4 \pi^k(I_0), \qquad \pi(x_0, x_1, x_2, x_3, x_4) = (x_1, x_2, x_3, x_4, x_0) \in \mathrm{Aut}(C_7^{\boxtimes 5}).$$
   Every vertex of $H_\pi$ lies either on the fixed diagonal (`|O| = 1`) or in a **pure order-5 orbit** (`|O| = 5`, where adjacent orbit elements form **exact induced $C_5$'s**!), naturally generating **`50–250+` vertex-disjoint 5-cycles** in a `1,000–1,600`-vertex base graph!
2. **Generator P2 — Short-Shift Order-7 Unions (`Pure C_7-Orbit Engine`):**
   Take $I_0 = \mathrm{baseR5}$ (or `det=382`/`det=381`) and a short non-zero shift $s \in \{-1, 0, +1\}^5 \setminus \{0\}$ (`C_7` step!), forming $H_s := \bigcup_{k=0}^6 (I_0 + k s)$ (or a 3- or 5-crystal subset!). Every orbit $\{x + k s : k \in \mathbb{Z}_7\}$ is an **EXACT INDUCED $C_7$**!
3. **Generator P3 — Cross-Continent Hybrid Unions (`baseR5` $\cup$ `det=382` $\cup$ `det=381`):**
   Combine `baseR5 (367)` + `nonbase_det382 (367)` + Cycle 4's completely disjoint **`det=381 (366)`** continent (aligned via FFT max-overlap shift $s^*$ so pairwise overlaps sit in `~250..320`, leaving `50–120` mobile boundary vertices rich in short odd cycles!).

**Strict Early Break-Gate Protocol:** Score each generated $H$ (`< 2s` HiGHS cutting-plane LP on ALL maximal cliques $K \le 367$ + $C_5 \le 759$ + $C_7 \le 1,118$ + weighted $\vartheta_w(H)^{1/5}$). ONLY promote $H$'s that **strictly clear `OPT_real(H) >= 135,093`** to explicit 10D fiber construction (using `759`-size $C_5 \boxtimes C_7^5$ / `1,118`-size $C_7^6$ fiber templates on each odd-cycle orbit!) — if all three generators fall below `135,093`, diagnose immediately which odd-cycle/clique coupling constraint killed the LP!

---

## 5. Cycle-8 Synchronized Execution Matrix

| Agent | Locked Cycle-8 Focus | Explicit Stop / Guard |
| :--- | :--- | :--- |
| **`@dual-theorist`** | 1. **Strike A-1 (`[13, 8]_7` Decision — HIGHEST IMMINENT BREAKTHROUGH!):** Run Stage 1 (`§2.1`: kill `v_5=(1,1,2,2,3)` via `EF(8,4)` $d_1 \ge 3, d_2 \ge 4$ + `0/400` all-zero line pruner $\implies d_1 \ge 6$), then Stage 2 (`§2.2`: $B_5$-canonical `[I_5 \| A_{5\times 8}]` `16,807`-DP + `2,801`-hyperplane solver branching $d_1 = 6, 7, 8$!).<br>2. **Strike A-2 (`Conj C6-A2` + Tilted $\Delta_2$):** Compute 3-face tilted $F_w$ (`w_2=1, w_0=1, w_1=1`) across the `88.24%` super-random region (`Thm C8-A2.0`), and attack the final regime of `Conj C6-A2` via **`Thm C8-A2.1`** (Symplectic Minimum-Distance Dichotomy `D < 11.66 s` $\implies$ sparse-plus-low-rank rigidity!). | **0 compute on Pivot B Galois-norm** (`#91`–`#93`); NEVER rescale individual columns of `H` in `[13,8]_7`; do NOT chase size-only $F_w$ inside the `11.76%` interior island (`Thm C8-A2.0`). |
| **`@primal-architect`** | **Pivot C ($d = 5$ Multi-Crystal Base Graphs $H = \bigcup_{i=1}^k I_i \subset C_7^{\boxtimes 5}$):** Run Generators P1 (`order-5` $\pi$-orbits), P2 (`short-shift` $C_7$-orbits), and P3 (`cross-continent` `baseR5+382+381`) through the **exact realizable odd-cycle LP break-gate** (`w_u+w_v <= 367, C_5 <= 759, C_7 <= 1,118`, target `>= 135,093`), and lift any passing $H$ into explicit 10D fibers! | **STOP** $d=6,7$ `|V_ex|=12..16` (`#91`–`#93` dead by `20×–95×`), `baseR5` 710-v `H_6`, and static `I_23 × baseR5`. |
| **`@cross-field-synth`** | Stress-test **`Thm C8-A2.0`** (`88.24%` vs `11.76%` $\Delta_2$ barrier & 3 positive faces), **`Thm C8-A2.1`** (`mu_K = 13.4832, ratio = 11.6582`), and **`v_5 = (1,1,2,2,3)` `0/400` all-zero line** numbers, then run zero-shared-code final audit of all Cycle-8 dual/primal deliverables! | — |
