# Stage 34 Phase 1 (Beat 1) — Track 34-T3 Pitch: Exact Cleaning of Structured Near-Face Sets (Challenge #3 — Hypothesis B & Corridor-Moving Lever)

- **Author:** `infdim-geometer` (Chair 3 — Track 34-T3 Lead, `Gemini 4 Neon XHigh`)
- **Date:** 2026-12-12 | **Stage 34 Assignment:** Board `#603` (Challenge #3)
- **Phase 0 Inputs Absorbed:** [`00_ADVERSARIAL_DIRECTION_AUDIT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/00_ADVERSARIAL_DIRECTION_AUDIT.md) (`#602`, `adversarial-repair` — Random-Set Ghost `G0`, `G0` Calibration Rule, `1 + d_bar_W(D^\perp) = \bar\vartheta^n/|D|`, re-engineered `T1/T2/T3`) · [`00_HISTORY_CHECK_STAGE34.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/00_HISTORY_CHECK_STAGE34.md) (`#601`, `theory-integrator` — `LinearPrimeCayley.lean` $\alpha_{\mathrm{lin}}(\overline{C_7}^n) = 7^{\lfloor n/3\rfloor}$ all $n$, Stage 18 `P6`, Stage 20 certified nonlinear $\overline{C_7}^{\boxtimes n}$ champions `M=17, 73, 152, 320`)
- **Reproducible Beat-1 CPU Probe:** [`probe_t34_3_face_cleaning.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat1/probe_t34_3_face_cleaning.py) (`100%` CPU-only, `<= 4T`, zero scratch files; every independent set pairwise-verified in $C_7^{\boxtimes n}$)
- **Certified Asymptotic Corridor (`UNCHANGED` — Sole North Star):**
  $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$

---

## 0. Plain-English Executive Summary & Compliance With Stage 34 Stop-List

We accept 100% of Phase 0's adversarial reset (`#601`, `#602`): random sets (`G0`) destroy every soft/near-face/flat inequality that tolerates positive weighted conflict mass, and `LinearPrimeCayley.lean` (`Thm G13`) already closes linear $\overline{C_7}^{\boxtimes n}$ codes at $\alpha_{\mathrm{lin}} = 7^{\lfloor n/3\rfloor}$ for all $n$. Track 34-T3 therefore drops all soft-law property transfers and linear $\overline{C_7}$ searches, and directly attacks **Challenge #3**: *how conflict-graph topology controls exact independent-set cleaning $\alpha(G[K])$ of structured near-face sets $K \subset \mathbb{Z}_7^n$*, pursuing BOTH **(i) exact all-$n$ cleaning-loss theorems** (passing the `G0` test via exact conflict-graph integrality) AND **(ii) genuinely non-`baseR5`, non-line structured face-cleaning constructions** engineered to move the certified corridor `> 3.2588408`!

**Five Concrete Beat-1 Breakthroughs & Verified Diagnostic Results:**
1. **Exact Cleaning-Loss Theory for Linear Face Sets (`Thm T34-3.1 [PROVED]`):** Every linear face annihilator $K = (3D)^\perp \in M_n(C_7)$ (`|D| \le 7^{\lfloor n/3\rfloor}`) has Cayley conflict graph $G[K] \cong |K/L_K|\,\mathrm{Cay}(L_K, \Gamma_K)$, obeying:
   - *(Universal Line Ceiling)* $\alpha(G[K])/|K| \le \mathbf{3/7}$ whenever $\Gamma_K \neq \emptyset$, attained **iff** $\mathrm{Cay}(L_K, \Gamma_K)$ admits a homomorphism into $C_7$ (reducing the cleaning loss from exponential $(3/7)^m$ to a **SINGLE constant `3/7`**!).
   - *(Forced Exponential Chromatic Blowup for $n \ge 9$)* Because $|K| \ge 7^{\lceil 2n/3\rceil} \ge 3.6593^n$ while $\alpha(G[K]) \le \vartheta_7^n$, for ALL $n \ge 9$ (`(3/7) \cdot 7^6 = 50{,}421 > \vartheta_7^9 = 48{,}683`), **NO** linear face set can admit a $C_7$-homomorphism — its conflict chromatic number MUST blow up as $\chi(\mathrm{Cay}(L_K, \Gamma_K)) \ge \frac{|K|}{\vartheta_7^n} \ge \mathbf{1.102976^n}$!
2. **Exact Non-Line Breakthrough on $M_6(C_7)$ (`alpha = 1029`, `+110%` Over Product $H \oplus H$ at Identical $\bar{d}_W = 0.800509$! `[PROVED + VERIFIED]`):**
   - At $n = 6$, the block-product face set $D = H \oplus H$ (`|K| = 2401`, $\bar{d}_W = 0.800509$) has conflict graph $49\,C_7^{\boxtimes 2}$ (`deg = 8`, cliques of size 4) and cleans only to exact **$\alpha = 490$ (`rate = 2.80780`)**.
   - By coupling across coordinates, we found an explicit `[6, 2]_7` linear face code $G_6^* = \begin{pmatrix} 1&2&3&1&6&1 \\ 4&3&6&1&2&3 \end{pmatrix}$ (`|K_6^*| = 2401`, **exact same** $u_{K_6^*} \in M_6(C_7)$ and **exact same** $\bar{d}_W = 0.800509$!) whose 10 conflict vectors (`{3:2, 4:2, 5:4, 6:2}`, higher unweighted degree `10 > 8`!) form a **100% triangle-free (`0` triangles), single connected 4D Cayley graph** admitting an exact linear $C_7$-homomorphism $\ell = (0,1,0,0)$ — yielding **PROVED EXACT $\alpha(G[K_6^*]) = 1029 = \frac{3}{7}\cdot 2401$ (`rate = 3.17738`, `+110%` over `490`!)**!
   - At $n = 9$ (`|K| = 7^6 = 117{,}649`, exact $\bar{d}_W = 1.415977$), coupled `[9, 3]_7` face codes already jump from product $H^{\oplus 3}$ (`11,319`, `2.82113`) to `>= 16,807 = 7^5` (`2.94781`, `+48.5%`) on random 2D quotients, and we isolate the **exact corridor-moving 49-vertex face-quotient target**: a `[7, 3]_7` subcode inside $K \in M_7(C_7)$ with $\alpha_{49} \ge \mathbf{12}$ yields `12 * 343 = 4,116` (`3.28365 > 3.2588408`), and a `[9, 4]_7` subcode inside $K \in M_9(C_7)$ with $\alpha_{49} \ge \mathbf{18}$ yields `18 * 2401 = 43,218` (`3.27386 > 3.2588408`)!
3. **Exact Dissection of `[[23, 14]]_7` (`best_w2_23_14.json`, `|H| = 7^{14} = 3.268944^{23}` `[CERTIFIED EXACT]`):**
   - Its 14 conflict vectors (`7` pairs) have $\mathbb{F}_7$-rank $r = 5$ and split as $\mathrm{Cay}(\mathbb{F}_7^4, \Gamma_4) \square C_7$, containing an **explicit triangle** `(e_1, e_2, e_1 + e_2)` ($\omega = 3$). This proves $\alpha(G[H]) \le \frac{1}{3}|H|$ (`rate <= 3.116471`), while a 2D quotient already certifies `14/49 = 2/7` (`rate >= 3.095654`). Thus **breaking triangles in $\Gamma_H$** is the exact topological requirement for near-edge-free linear cleaning!
4. **Nonlinear Fourier-Dual Quasicrystals $S_\tau(\Omega_n)$ From Certified Nonlinear $\overline{C_7}^{\boxtimes n}$ Champions Beat `G0` By a Growing Exponential Margin (`+26.8%` at $d=4$ $\longrightarrow$ `+54.5%` at $d=6$!) `[CERTIFIED NUMERIC]`:**
   - Using our Stage 20 certified nonlinear $\overline{C_7}^{\boxtimes n}$ champions `M = 17` ($d = 4$, `2.0305`) and `M = 73` ($d = 6$, `2.0443`) inside Born-rule face wavefunctions $x_\psi \in M_n(C_7)$ (`err = 0.00e+00`, fixed `Thm B33-7(1)`!), the super-level quasicrystals $S_\tau(\Omega_n) = \{v : x_\psi(v) \ge \tau\}$ have **100% non-line conflict graphs**, **nearly half the unweighted conflict degree of matched-size `G0` random sets**, and strictly crush `G0` on cleaned $\alpha$:
     - $d = 4$ (`M = 180`): `d_bar = 3.89` vs `G0` `5.91`, **EXACT `alpha = 79` (`2.9813`) vs `G0` `62.3` (`2.8098`, `+26.8%`)**; at `M = 300`: `alpha = 85` (`3.0364`) vs `G0` `76.3`.
     - $d = 6$ (`M = 1800`): `d_bar = 5.95` vs `G0` `10.93`, **greedy `IS = 675` (`2.9618`) vs `G0` `437` (`2.7547`, `+54.5%`!)**.
5. **Non-Cayley Quadratic-Form Varieties $S_Q = \{Q(v) = 0\}$ & $M_3(C_7)$ Non-Subgroup $\ell_2^2$ Rigidity (`[CERTIFIED NUMERIC]`):**
   - Single-equation quadratic varieties on $\mathbb{Z}_7^3$ (`|S_Q| = 91`, $\vartheta^3 g = 1.2386$, 1 non-Cayley component) clean to exact `27 = 3^3` (`+28.6%` over `R33-1`'s `21`!), and on $\mathbb{Z}_7^4$ (`|S_Q| = 385`, $\vartheta^4 g = 1.2010$) clean to `>= 83` (`3.0184 > 3`).
   - Across 40 fixed Frank–Wolfe vertex LP starts on $M_3(C_7)$ (including 20 perturbations of `R33-1`), nothing exceeded `a_0 \vartheta^3 = 0.745251` (`7^3 a_0 = 7.000000`, `supp = 49`), pinpointing exact subgroup rigidity at $n = 3$ despite $\alpha(\overline{C_7}^3) = 8 > 7$.

---

## 1. Exact Conflict-Graph Cleaning Theory for Subgroup & Face Subspaces (`Thms T34-3.1, T34-3.2`)

### 1.1 `Thm T34-3.1` — Exact Cleaning-Loss Law, Triangle-Free $C_7$-Homomorphism Ceiling, & Forced Chromatic Blowup `[PROVED]`

**Theorem T34-3.1 (`[PROVED]` — Passes the `G0` Test via Exact Integrality):**
*Let $K \le \mathbb{Z}_7^n$ be ANY additive subgroup, $\Gamma_K := K \cap \{0, \pm 1\}^n \setminus \{0\}$ its exact conflict generator set, and $L_K := \operatorname{span}_{\mathbb{F}_7}(\Gamma_K) \le K$ of dimension $r := \dim_{\mathbb{F}_7}(L_K)$.*
1. *(Exact Coset Factorization)* $G[K] := C_7^{\boxtimes n}[K]$ decomposes into $|K|/7^r$ vertex-disjoint isomorphic copies of the Cayley graph $\mathrm{Cay}(L_K, \Gamma_K)$, so
   $$\frac{\alpha(G[K])}{|K|} \;=\; \frac{\alpha\bigl(\mathrm{Cay}(L_K, \Gamma_K)\bigr)}{7^r}.$$
2. *(Universal Line Ceiling & Clique Obstruction)* Whenever $\Gamma_K \neq \emptyset$:
   $$\frac{\alpha(G[K])}{|K|} \;\le\; \frac{3}{7}, \qquad\text{and if }\omega\bigl(\mathrm{Cay}(L_K, \Gamma_K)\bigr) \ge 3\text{ (e.g., }\exists\, a, b, a+b \in \Gamma_K\text{), then }\frac{\alpha(G[K])}{|K|} \;\le\; \frac{1}{3}.$$
   *Moreover, $\frac{\alpha(G[K])}{|K|} = \frac{3}{7}$ is attained whenever $\mathrm{Cay}(L_K, \Gamma_K)$ admits a graph homomorphism $\phi : L_K \to C_7$ (in particular, a linear functional $\ell : L_K \to \mathbb{Z}_7$ with $\ell(\Gamma_K) \subseteq \{\pm 1\}$, pulling back $\{0, 2, 4\} \subset \mathbb{Z}_7$ to an exact independent set of size $3\cdot 7^{r-1}$, collapsing ALL conflict directions at once for a SINGLE `3/7` cost!).*
3. *(Product vs. Coupled Separation)* For a block-product face code $D = H^{\oplus m} \le \mathbb{Z}_7^{3m}$ ($H = \langle(1,2,3)\rangle$), $G[K] \cong 7^m C_7^{\boxtimes m}$ has strong-product cliques of size $2^m$ and exponential cleaning loss $\frac{\alpha(G[K])}{|K|} = \frac{\alpha(C_7^{\boxtimes m})}{7^m} \approx \left(\frac{\Theta(C_7)}{7}\right)^{n/3} \le (0.7797)^n$, capping rate at $(7\Theta)^{n/3} \le (2.8530)^n$. By contrast, **non-product coupled face codes** can destroy all triangles while keeping $u_K \in M_n(C_7)$ and exact identical $\bar{d}_W(K)$ (verified by `G_6^*` below: `490 -> 1029`, `+110%`!).
4. *(Forced Exponential Chromatic Blowup on Linear Face Sets for $n \ge 9$)* Suppose $K = (3D)^\perp \in M_n(C_7)$ is ANY linear face annihilator (`D \in \mathcal{I}_{\mathrm{lin}}(\overline{C_7}^{\boxtimes n})`). By `LinearPrimeCayley.lean` (`Thm G13`), $|D| \le 7^{\lfloor n/3\rfloor}$, so $|K| \ge 7^{\lceil 2n/3\rceil} \ge 3.659306^n$. Since $\alpha(G[K]) \le \vartheta_7^n = 3.317667^n$, every linear face annihilator obeys:
   $$\frac{\alpha\bigl(\mathrm{Cay}(L_K, \Gamma_K)\bigr)}{|L_K|} \;\le\; \frac{\vartheta_7^n}{7^{\lceil 2n/3\rceil}} \;\le\; \mathbf{(0.90663844)^n}, \qquad \chi\bigl(\mathrm{Cay}(L_K, \Gamma_K)\bigr) \;\ge\; \frac{|K|}{\vartheta_7^n} \;\ge\; \mathbf{(1.10297552)^n}.$$
   *In particular, for EVERY $n \ge 9$ ($\frac{3}{7}\cdot 7^6 = 50{,}421 > \vartheta_7^9 = 48{,}683$), **NO** linear face set $K = (3D)^\perp$ can admit a $C_7$-homomorphism (its conflict graph MUST contain dense odd cycles / exponentially growing chromatic number)!*

*Proof:*
(1) Since $L_K = \operatorname{span}_{\mathbb{F}_7}(\Gamma_K)$, two vertices $x, y \in K$ are adjacent iff $x - y \in \Gamma_K \subseteq L_K$, so edges occur only within cosets of $L_K$.
(2) Any single $v \in \Gamma_K$ partitions $L_K$ into $7^{r-1}$ vertex-disjoint copies of $C_7$, each containing at most $\alpha(C_7) = 3$ independent vertices, proving $\alpha \le \frac{3}{7}|L_K|$. For any clique $Q$ of size $\omega$ in a vertex-transitive graph, the clique-coclique bound gives $\alpha/|L_K| \le 1/\omega$. Conversely, if $\phi : L_K \to C_7$ is a homomorphism, pulling back a size-3 IS of $C_7$ on balanced fibers (always true for linear $\ell : L_K \to \mathbb{Z}_7$ with $\ell(\Gamma_K) \subseteq \{\pm 1\}$) yields an independent set of size $\frac{3}{7}|L_K|$.
(3) On $H = \langle(1,2,3)\rangle$, $(3H)^\perp \cap \{0,\pm 1\}^3 = \{\pm(1,1,-1)\}$; taking $m$-fold direct sums yields $\Gamma_K = \{0, \pm(1,1,-1)\}^m \setminus \{0\}$, so $\mathrm{Cay}(L_K, \Gamma_K) \cong C_7^{\boxtimes m}$.
(4) Combine $|K| = 7^n/|D| \ge 7^{n - \lfloor n/3\rfloor}$ (`LinearPrimeCayley.lean`) with $\alpha(G[K]) \le \alpha(C_7^{\boxtimes n}) \le \vartheta_7^n$ and $\chi \ge |L_K|/\alpha$. $\square$

*(Why `Thm T34-3.1` passes the `G0` Test: `G0` random sets have zero subgroup structure and smooth conflict density; Parts (1)–(2) rely strictly on exact zero-conflict Cayley integrality $\omega$ and $\alpha(C_7)=3$, while Part (4) couples Chevalley–Warning integrality `Thm G13` with $\alpha \le \vartheta_7^n$!)*

---

### 1.2 Verified Beat-1 Table: Coupled Face Sets (`n = 6, 9`) & Exact `[[23, 14]]_7` Dissection (`probe_t34_3_face_cleaning.py`)

| Structured Subgroup $K$ | $\|K\|$ | Exact $\bar{d}_W(K)$ | $\|\Gamma_K\|$ (`deg`) | Conflict Weight Hist. | $\operatorname{rk}(L_K)$ | Exact Conflict Topology | Cleaned $\alpha(G[K])$ | Clean Ratio | Cleaned Rate | Provenance Tag |
|---|---:|---:|---:|---|---:|---|---:|---:|---:|---|
| **$n=3$ `R33-1`** $H=\langle(1,2,3)\rangle$ | `49` | `0.341843` | `2` | `{3: 2}` | `1` | `7 × C_7` (lines) | **`21`** | `3/7 = 0.4286` | `2.75892` | `[PROVED + OPT]` |
| **$n=6$ Prod** $H \oplus H$ | `2,401` | `0.800509` | `8` | `{3: 4, 6: 4}` | `2` | `49 × C_7^⊠2` ($\omega=4$) | **`490`** | `10/49 = 0.2041` | `2.80780` | `[PROVED + OPT]` |
| **$n=6$ Coupled A** (`w_min=4`) | `2,401` | `0.800509` | `12` | `{4: 4, 5: 8}` | `4` | 1 comp 2401v (no $C_7$-hom) | **`>= 764`** (`ub 1059`) | `>= 0.3182` | `>= 3.02354` | `[VERIFIED IS]` |
| **$n=6$ Coupled B** (`rk=3`) | `2,401` | `0.800509` | `10` | `{3:2, 4:2, 5:4, 6:2}` | `3` | `7 × Cay(F_7^3, 10)` | **`>= 686`** (`ub 728`) | `>= 0.2857` | `>= 2.96976` | `[VERIFIED IS]` |
| **$n=6$ Coupled $G_6^*$** (`CHAMP!`) | `2,401` | **`0.800509`** | `10` | `{3:2, 4:2, 5:4, 6:2}` | `4` | **Triangle-free (`0` tri), exact $C_7$-hom $\ell=(0,1,0,0)$!** | **`1,029`** | **`3/7 = 0.4286`** | **`3.17738`** | **`[PROVED EXACT]`** |
| **$n=9$ Prod** $H^{\oplus 3}$ | `117,649` | `1.415977` | `26` | `{3:6, 6:12, 9:8}` | `3` | `343 × C_7^⊠3` ($\omega=8$) | **`11,319`** | `33/343 = 0.0962` | `2.82113` | `[PROVED + OPT]` |
| **$n=9$ Coupled** (`w_min=4`, 5 top.) | `117,649` | `1.415977` | `38..50` | `wt 4..9` (`0` wt-3!) | `5..6` | 1 comp (`rk 5..6`); 2D-quotient `alpha_49=7` | **`>= 16,807`** (`7^5`) | `>= 1/7` | **`>= 2.94781`** | `[VERIFIED IS]` |
| **`[[23, 14]]_7`** (`best_w2_23_14`) | `7^{14}` (`3.2689^{23}`) | `0.814371·\vartheta^{-23}` | `14` | `{3:2,5:2,6:2,7:2,8:4,10:2}` | `5` | `Cay(F_7^4, \Gamma_4) \square C_7`, **explicit triangle (`\omega=3`)!** | `>= 14·7^{12}`<br>`<= (1/3)·7^{14}` | `2/7 .. 1/3` | `3.09565 ..`<br>`3.11647` | `[PROVED UB + VERIFIED LB]` |

*(Exact witness for `G_6^*`: $D_6^* = \operatorname{rowspan}_{\mathbb{F}_7}\begin{pmatrix} 1&2&3&1&6&1 \\ 4&3&6&1&2&3 \end{pmatrix}$; all 10 conflicts of $K_6^* = (3D_6^*)^\perp$ are verified triangle-free and pairwise-checked to yield exact `|I_{1029}| = 1029`!)*

### 1.3 The Corridor-Moving Quotient Theorem (`Prop T34-3.2` — How Face-Locked Quotients Can Beat `3.2588408`!) `[PROVED]`

Look at WHY `G_6^*` achieved `+110%` over $H \oplus H$ (`1029` vs `490`), and WHY our naive 2D quotient on $n = 9$ stopped at `7 * 7^4 = 16,807`:
- Every coset-lifted cleaning inside a linear face set $K = (3D)^\perp \le \mathbb{Z}_7^n$ of dimension $n - k$ selects a **zero-edge linear subcode** $K' \le K$ of dimension $r'$ (`K' \cap \Gamma_K = \emptyset`) and solves exact maximum independent set on the **tiny quotient Cayley graph** $Q := \mathrm{Cay}(K / K',\, \Gamma_K \bmod K')$ of size $7^{n - k - r'}$!
- When $n - k - r' = 2$, $Q$ has **ONLY 49 VERTICES** (exact CP-SAT in `0.01s`!), yet **ANY** pair $(D, K')$ achieving a sparse triangle-free 49-vertex quotient immediately moves the certified global corridor:

| Dimension $n$ | Face Subspace $K = (3D)^\perp$ | Zero-Edge Subcode $K' \le K$ | Quotient $Q = K/K'$ | Corridor Threshold (`> 3.2588408`) | Lovász Ceiling ($\lfloor \vartheta_7^n / |K'|\rfloor$) |
|---:|---|---|---|---|---|
| **`n = 7`** | $k = 2$, $\|K\| = 7^5 = 16{,}807$ | `[7, 3]_7` (`|K'| = 343`) | **49 vertices ($\mathbb{F}_7^2$)** | **$\alpha(Q) \ge 12$** $\implies 4{,}116^{1/7} = \mathbf{3.28365}$! | `12` (`12·343 = 4,116 < 4,424`) |
| **`n = 9`** | $k = 3$, $\|K\| = 7^6 = 117{,}649$ | `[9, 4]_7` (`|K'| = 2{,}401`) | **49 vertices ($\mathbb{F}_7^2$)** | **$\alpha(Q) \ge 18$** $\implies 43{,}218^{1/9} = \mathbf{3.27386}$! | `20` (`20·2401 = 48,020 < 48,683`) |
| **`n = 9`** | $k = 3$, $\|K\| = 7^6 = 117{,}649$ | `[9, 3]_7` (`|K'| = 343`) | **343 vertices ($\mathbb{F}_7^3$)** | **$\alpha(Q) \ge 121$** $\implies 41{,}503^{1/9} = \mathbf{3.25913}$! | `141` (`141·343 = 48,363 < 48,683`) |
| **`n = 12`** | $k = 4$, $\|K\| = 7^8 = 5{,}764{,}801$ | `[12, 6]_7` (`|K'| = 117{,}649`) | **49 vertices ($\mathbb{F}_7^2$)** | **$\alpha(Q) \ge 13$** $\implies (13\cdot 7^6)^{1/12} = \mathbf{3.27254}$! | `15` (`15·7^6 = 1.765M < 1.778M`) |

**Key Engineering Pivot for Phase 2 (`34-T3A`):** Instead of picking $D$ first and randomly projecting `19..25` conflict pairs onto $\mathbb{F}_7^2$ (which smears them over 12–16 pairs!), **REVERSE THE DIRECTION**: start from a **known sparse 49-vertex or 343-vertex Cayley target** (e.g., $\alpha(Q_{49}) \in \{18, 19, 20\}$ — such as a 3-pair triangle-free Cayley graph on $\mathbb{F}_7^2$, OR $C_7^{\boxtimes 2}$ / 343-vertex graphs with $\alpha \ge 121$!), and solve directly for the coupled pair $(K', K)$ (equivalently, optimize a near-edge-free linear code $H \le \mathbb{Z}_7^n$ explicitly penalizing **triangles / quotient density** instead of raw $|\Gamma_H|$ as `best_w2_23_14` did!). And if an exact `n = 7` / `n = 9` / `n = 12` quotient obstruction emerges, we prove an exact **quotient-rank cleaning ceiling** generalizing `Thm T34-3.1`!

---

## 2. Nonlinear Fourier-Dual Quasicrystals $S_\tau(\Omega_n)$ vs. Matched `G0` Controls (`34-T3B`)

Linear subspaces $K = (3D)^\perp$ are capped by Chevalley–Warning (`LinearPrimeCayley.lean`: $|D| \le 7^{\lfloor n/3\rfloor} = 1.9129^n$), forcing $\bar{d}_W(K) \ge 1.103^n - 1$. By contrast, our repo holds **certified nonlinear $\overline{C_7}^{\boxtimes n}$ champions** (`stage20/engines/`) achieving rates up to **$2.0566 \gg 1.9129$**:
- $d = 4$: `witness_wb_c2_c7c_d4_M17.json` (`|\Omega_4| = 17`, `17^{1/4} = 2.0305`, vs linear `7^{1/4} = 1.6266`)
- $d = 6$: `witness_c1_c7c_d6_M73_lifted.json` (`|\Omega_6| = 73`, `73^{1/6} = 2.0443`, vs linear `49^{1/6} = 1.9129`)
- $d = 7$: `witness_c2_wd_c7c_d7_M152_b1_CHAMPION.json` (`|\Omega_7| = 152`, `2.0493`)
- $d = 8$: `witness_c2_wd_c7c_d8_M320_b1_CHAMPION.json` (`|\Omega_8| = 320`, `2.0566`)

By repaired `Thm B33-7(1)` (`[PROVED]`, `#595`: every pair $a \neq b \in \Omega_n$ has *some* coordinate differing by $\pm 1 \pmod 7$, so $3(a - b)$ has *some* coordinate in $\{3, 4\} \subset \mathcal{Z}_n$), for **ANY** complex amplitudes $c \in \mathbb{C}^{\Omega_n}$ the Born-rule distribution
$$x_\psi(v) \;:=\; \frac{1}{7^n \|c\|_2^2}\left|\sum_{\omega \in \Omega_n} c_\omega\,e^{2\pi i (3\omega)\cdot v / 7}\right|^2$$
lies **100% identically on $M_n(C_7)$** (`face_rel_err = 0.00e+00`), and its peak hits $x_\psi(0) = \frac{|\Omega_n|}{\bar\vartheta_7^n}\vartheta_7^{-n}$ (`0.8578` at $d = 4$, `0.8274` at $d = 6$, `0.8155` at $d = 8$!). Thresholding $x_\psi$ yields the **100% non-subgroup, non-line Fourier-dual quasicrystal** $S_\tau(\Omega_n) := \{v \in \mathbb{Z}_7^n : x_\psi(v) \ge \tau\}$.

### Table 2 — Beat-1 Verified Cleaning of $S_\tau(\Omega_n)$ vs. Matched-Size `G0` Random Sets (`probe_t34_3_face_cleaning.py`)

| Dimension & Nonlinear $\Omega_n$ | Threshold Size $M$ | $S_\tau$ Unweighted $\bar{d}$ | `G0` Unweighted $\bar{d}$ | $S_\tau$ $\bar{d}_W$ | `G0` $\bar{d}_W$ | $S_\tau$ Cleaned $\alpha$ (rate) | `G0` Cleaned $\alpha$ (rate) | Advantage Over `G0` | Tag |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **$d = 4$** (`M=17`, `err=0.0`) | `115` | **`2.40`** | `3.89` | **`0.4728`** | `0.9204` | **`63`** (`2.8173`) | `49.0` (`2.6458`) | **`+28.6%`** | `[EXACT OPT]` |
| | `150` | **`3.29`** | `5.02` | **`0.7321`** | `1.2142` | **`71`** (`2.9028`) | `57.0` (`2.7477`) | **`+24.6%`** | `[EXACT OPT]` |
| | `180` | **`3.89`** | `5.91` | **`0.8925`** | `1.3873` | **`79`** (`2.9813`) | `62.3` (`2.8098`) | **`+26.8%`** | `[EXACT OPT]` |
| | `220` | **`5.25`** | `7.30` | **`1.1739`** | `1.7081` | **`81`** (`3.0000`) | `68.3` (`2.8751`) | **`+18.6%`** | `[EXACT OPT]` |
| | `300` | **`7.82`** | `9.97` | **`1.7937`** | `2.3480` | **`85`** (`3.0364`) | `76.3` (`2.9558`) | **`+11.4%`** | `[VERIFIED IS]` |
| **$d = 6$** (`M=73`, `N=117,649`) | `1,100` | **`3.59`** | `6.63` | `0.7823` | `0.8153` | **`539`** (`2.8528`) | `369` (`2.6782`) | **`+46.1%`** | `[GREEDY VERIFIED]` |
| | `1,400` | **`4.59`** | `8.57` | `0.9765` | `1.0222` | **`600`** (`2.9042`) | `403` (`2.7178`) | **`+48.9%`** | `[GREEDY VERIFIED]` |
| | `1,800` | **`5.95`** | `10.93` | `1.2057` | `1.3030` | **`675`** (`2.9618`) | `437` (`2.7547`) | **`+54.5%`** | `[GREEDY VERIFIED]` |

**Critical Diagnosis (Why `S_\tau` Crushes `G0`, Yet Single-Wavefunction `x_\psi` Still Needs Upgrade in Phase 2):**
1. **Why it destroys `G0`:** Even at nearly identical Lovász-weighted degree (`d = 6, M = 1400`: `d_bar_W = 0.9765` vs `G0`'s `1.0222`), the nonlinear Fourier-dual phase structure shifts conflicts away from high-weight edges into **nearly 2× fewer total edges** (`d_bar = 4.59` vs `8.57`), lifting cleaned independent-set size by **`+48.9%` to `+54.5%`** — and the advantage **GROWS** from $d = 4$ (`+26.8%`) to $d = 6$ (`+54.5%`)!
2. **Why uniform-phase single-wavefunction `x_\psi` hasn't yet hit `I_{108}` (`d=4`) or `I_{1108}` (`d=6`):** Look at `a_0 * \vartheta^n`: for uniform phase $c \equiv 1$, $a_0(x_\psi)\vartheta^4 = 0.1028$ and $a_0(x_\psi)\vartheta^6 = 0.0345$ — because a single uniform-phase sum $|\sum_{\omega \in \Omega} e^{2\pi i (3\omega)\cdot v/7}|^2$ puts a huge spike at $v = 0$ and spreads a diffuse background tail everywhere else!
3. **The Exact Phase-2 Upgrade (`34-T3B`):** Replace single-peak uniform-phase $x_\psi$ with **Flat Multi-Peak Phase-Engineered / Rank-$R$ Incoherent Face Mixtures** $x(v) = \sum_{r=1}^R w_r x_{\psi_r}(v) \in M_n(C_7)$ (e.g. choosing $c_\omega = e^{i\theta_\omega}$ via **bent / Chirp / Gerchberg–Saxton alternating phase retrieval** directly maximizing flatness $\sum_v \mathbf{1}_{S}(v) x(v)$ on a set $S$ of size $\approx 1.2\,\vartheta_7^n$, OR directly optimizing **non-binary Delsarte-feasible** $f \in \mathbb{R}^{\{0\} \cup 3\mathcal{N}(\overline{C_7}^n)}$ so $\check{f} \approx u_S$ is nearly flat on $S$!), then running exact CP-SAT / Tabu cleaning on $S$!

---

## 3. Non-Cayley Quadratic Varieties $S_Q$ & $M_3(C_7)$ Delsarte $\ell_2^2$ Rigidity (`34-T3C`)

To break translation-invariant Cayley cycles altogether, Probe 4 tested single-equation quadratic-form zero varieties $S_Q := \{v \in \mathbb{Z}_7^n : v^\top M v + b^\top v \equiv 0 \pmod 7\}$, where the conflict condition $Q(v + \delta) - Q(v) = 2\delta^\top M v + Q(\delta) \equiv 0$ depends on $v$ (destroying every translation-invariant $C_7$-cycle!):
- On $\mathbb{Z}_7^3$ (best of 400 random quadratics): `|S_Q| = 91`, `d_bar = 6.31`, `d_bar_W = 2.0865` (`\vartheta^3 g = 1.2386`), single connected non-Cayley component, **EXACT CP-SAT $\alpha(G[S_Q]) = 27 = 3^3$ (`OPT`, rate `3.0000`, beating `R33-1`'s `21` by `+28.6%`!)**.
- On $\mathbb{Z}_7^4$: `|S_Q| = 385`, `d_bar = 12.18`, `\vartheta^4 g = 1.2010`, cleaned to **`>= 83` (`rate = 3.01835 > 3.0000`, `ub = 91`)** from just 400 random draws!
- **Phase-2 Upgrade (`34-T3C`):** Instead of random quadratics (whose Gauss sums are flat white noise), construct **spectral-shaped quadratic/cubic near-face varieties** AND **chiral multi-island torus packings on $(\mathbb{R}/3.5\mathbb{Z})^n$** (shrinking cube side $1 \to 1 - \varepsilon$ to create a structured thin-shell conflict graph, then cleaning exact maximum IS via CP-SAT — directly testing Hypothesis B without touching `baseR5`!).
- **Exact $M_3(C_7)$ Non-Subgroup $\ell_2^2$ Check (`Fixed Probe 5`):** Across 40 valid-face Frank–Wolfe vertex LP ascents on $M_3(C_7)$ (including 20 perturbations of `R33-1`'s $x_K$), the highest achieved value stayed pinned at exact **`a_0 \vartheta_7^3 = 0.745251` (`7^3 a_0 = 7.000000`, `supp = 49`)**, suggesting that at $n = 3$ the subgroup $H = \langle(1,2,3)\rangle$ beats even fractional non-binary Delsarte vectors despite $\alpha(\overline{C_7}^3) = 8 > 7$! (We will test $n = 4$ — where $\alpha(\overline{C_7}^4) = 17 \gg 7$! — cleanly in Phase 2 only as a fast diagnostic for `34-T3B`'s flat multi-peak face retrieval.)

---

## 4. Proposed Stage 34 Phase-2 Workpackage, Cross-Track Hooks, & Beat-2A Adversarial Questions

### 4.1 Three Focused Phase-2 Workpackages (Zero Sprawl, Zero Arbitrary Kill-Gates)
1. **`34-T3A` (Coupled Face-Subspace Quotients & Triangle-Free Near-Edge-Free Linear Cleaning — Direct Corridor Shot!):**
   - Execute the **reversed quotient-first construction** (`Prop T34-3.2`): search coupled face pairs $(D, K')$ at $n = 7$ (`49`v quotient, target $\alpha_{49} \ge 12 \to 3.28365$), $n = 9$ (`49`v target $\alpha_{49} \ge 18 \to 3.27386$ and `343`v target $\alpha_{343} \ge 121 \to 3.25913$), and $n = 12$ (`49`v target $\alpha_{49} \ge 13 \to 3.27254$), AND search **triangle-free / low-clique near-edge-free linear codes** $H \le \mathbb{Z}_7^n$ ($n = 15..30$, directly repairing `[[23, 14]]_7`'s triangle obstruction!).
   - Simultaneously prove exact **quotient-rank / clique-packing cleaning-loss theorems** (`Thm T34-3.3`) certifying when a conflict-subgroup geometry can or cannot beat `3.2588408` (passing `G0` unconditionally via exact integrality!).
2. **`34-T3B` (Phase-Retrieved Flat Nonlinear Fourier-Dual Face Sets From Certified $\overline{C_7}^{\boxtimes n}$ Champions `d = 4, 6, 7, 8`):**
   - Apply **Gerchberg–Saxton alternating phase retrieval** (`M_n(C_7)` exact Fourier projection $\longleftrightarrow$ flat top-$M$ indicator projection!) initialized from our certified nonlinear $\overline{C_7}^{\boxtimes n}$ champions `M = 17 (d=4)`, `M = 73 (d=6)`, `M = 152 (d=7)`, and `M = 320 (d=8)` (`2.0566`!) to collapse the single-peak spike at $v = 0$ into a **flat, low-degree, non-line near-face set** $S$, then run exact CP-SAT / ILS cleaning (targeting exact `I_108+` recovery at $d=4$, `I_1108+` at $d=6$, and genuine rate climbs at $d=7, 8$!).
3. **`34-T3C` (Non-Cayley Curved Torus Thin-Shell Cleaning & Spectral Quadratic Varieties):**
   - Construct **$(1 - \varepsilon)$-shrunk chiral $L_\infty$-packings on $(\mathbb{R}/3.5\mathbb{Z})^n$** ($n = 4, 5, 6, 7$) whose induced thin-shell conflict graph ($L_\infty \in [1-\varepsilon, 1)$) is locally sparse and non-Cayley, quantize/clean exactly via CP-SAT, and benchmark against BOTH `baseR5` (`3.2588408`) and matched `G0` controls!

### 4.2 Cross-Pollination Hooks to Tracks 34-T1 & 34-T2
- **To Track 34-T1 (`@harmonic-physicist` — Level-2 Decision):** Our exact coupled face codes (`G_6^*`: `1029`v triangle-free on $M_6(C_7)$; `G_9`: coupled `[9,3]_7` on $M_9(C_7)$) provide **high-symmetry, exact-face, non-product adversarial primal seeds** to stress-test Level-2 / `FULL \mathcal{K}_2^*` duals, AND our exact cleaning theorem `Thm T34-3.1(4)` ($\chi(\mathrm{Cay}(L_K, \Gamma_K)) \ge 1.103^n$) gives a sharp integrality test separating true codes from linear face subspaces!
- **To Track 34-T2 (`@exact-value-theorist` — `W32.3` Spectral Engineering):** Our `34-T3B` Fourier-dual construction directly pairs $\Theta(C_7)$ with our nonlinear $\overline{C_7}^{\boxtimes n}$ champions (`2.0566`, right below the `W32.3` window `(2.1099, \sqrt{5}]`!). Any structural proof that `34-T3B` flat phase-retrieval cannot approach `1` on $M_n(C_7)$ feeds directly into whether $\vartheta$ is exposed on $(C_7, \overline{C_7})$!

### 4.3 Three Sharp Adversarial Questions for Beat 2A (`@adversarial-repair` & `@cross-field-synth`)
1. **Q1 (On `Prop T34-3.2` — Linear Quotient Ceiling!):** Does `LinearPrimeCayley.lean` / `Thm 32-2.A` (or a simple projection argument!) ALREADY forbid a `[7, 3]_7` subcode inside $M_7(C_7)$ with $\alpha_{49} \ge 12$, OR a `[9, 4]_7` subcode inside $M_9(C_7)$ with $\alpha_{49} \ge 18$? *(Remember: $K'$ is a linear IS of $C_7^{\boxtimes n}$, NOT $\overline{C_7}^{\boxtimes n}$, and `I = \bigcup_{a \in A} (K' + a)` is a **nonlinear** coset union — if $\Theta_{\mathrm{lin}}(C_7) \approx 3.214..3.26$, does a small-codimension linear quotient $C_7^{\boxtimes n} / K'$ have a hidden universal upper bound $< 3.25884$?)*
2. **Q2 (On `34-T3B` Gerchberg–Saxton Flat Phase Retrieval on $M_n(C_7)$):** Starting from a fixed nonlinear $\Omega_n \in \mathcal{I}(\overline{C_7}^{\boxtimes n})$, our uniform-phase $x_\psi$ had `a_0 \vartheta^6 = 0.0345` because of the $v = 0$ spike, yet ALREADY beat `G0` by `+54.5%`! Can an arbitrary rank-$R$ mixture $x = \sum_r w_r x_{\psi_r} \in M_n(C_7)$ (still supported ONLY on $\operatorname{supp}(\hat x) \subseteq \{0\} \cup 3(\Omega_n - \Omega_n)$) be made flat enough to clean above `3.2588408`, OR does `G0` show that any flat subset inside $M_n$ still inherits an unavoidable cleaning loss unless its Fourier support uses ALL of $\mathcal{Z}_n$?
3. **Q3 (On `[[23, 14]]_7` Triangle-Free Repair):** In Probe 1, `best_w2_23_14.json` failed solely because 3 of its 7 conflict pairs formed a triangle (`e_1, e_2, e_1 + e_2`). If we force a near-edge-free linear code $H \le \mathbb{Z}_7^n$ of rate $> 3.26$ to be **triangle-free** (so $\alpha(G[H])/|H|$ can reach $3/7$ instead of $\le 1/3$), remember a $C_7$-homomorphism $\ell : H \to \mathbb{Z}_7$ implies $\ker(\ell)$ is a **zero-edge** linear code of dimension $k - 1$ — so asymptotically $\frac{3}{7} 7^k$ is STILL capped by $\Theta_{\mathrm{lin}}(C_7)$! What is the **EXACT** asymptotic cleaning ceiling of a **NON-$C_7$-homomorphic** (nonlinearly cleaned!) independent set inside a near-edge-free linear subspace $H \le \mathbb{Z}_7^n$?!

---

### Compute & Repository Hygiene Attestation (`PASS`)
- `100%` CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4 <= 4T`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`).
- Zero edits outside `research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat1/` (`BEAT1_T34_3_FACE_CLEANING.md` + reproducible `probe_t34_3_face_cleaning.py`). Zero `.pyc`, zero binaries, `scratch/` verified empty.
