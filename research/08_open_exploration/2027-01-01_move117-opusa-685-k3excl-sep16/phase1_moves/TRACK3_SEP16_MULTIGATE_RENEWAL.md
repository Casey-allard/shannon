# Move 117 Track 3 (`S4` Lower) — Multi-Gate Non-`baseR5` `SEP16` Renewal from `d6_M1120`

**Campaign:** Move 117 (`2027-01-01_move117-opusa-685-k3excl-sep16`) · **Status:** `PASS` (Corridor **unchanged**)
**Corridor:** $3.258858884021$ (Interpolated Ocean, $\text{Ocean}^5 = 367.559604$) $< \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Standalone Verifier:** [`checks/check_track3_sep16_renewal.py`](../checks/check_track3_sep16_renewal.py) (`340` lines) $\to$ [`data/track3_sep16_renewal.json`](../data/track3_sep16_renewal.json) (`PASS`, `1.173s`, single-threaded `python3 -B -W error`, zero matmul/BLAS/sympy/ortools).

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Claim Ledger

- **Prior-art queries:** `atlas_query.py --search "SEP16 d6_M1120 multi-gate Collatz-Wielandt"` returned `0` obstruction records. `archive_search.py "d6_M1120 1120 1198 multi-gate renewal"` surfaced `M116.T3.1` (`d6_M1120`: `M = 1,120`, `16/28` masks, max wt `2`, `max_adj = 353`, `b_eff/max_adj = 61/353 = 0.172805`), `M116.T3.3` (`M_d_sep7_m2_6st`: `366.891225`, rate `3.2576728244`), and `M116.T3.4` (single-gate `baseR5` Collatz–Wielandt ceiling $\le 367.0$ under $B+O \le \alpha, N+A+D \le \alpha$).
- **Broken assumption (one sentence):** Move 117 Track 3 breaks `M116.T3.4`'s single-gate `baseR5` hypothesis ($B+O \le \alpha, N+A+D \le \alpha$) and `M116.T3.1`'s interval-slice view (`max_adj = 353`) by reconstructing `d6_M1120`'s full 16-mask universal (`SEP16`) and actual (`ACT16`) separation graphs, uncovering non-interval `364`-cliques and `N+A+O` sums up to `503 >> 364`, and constructing genuine 2-gate strict `m = 2` renewal matrices.
- **Implication to $\Theta(C_7)$:** Beating Ocean from a $\Delta d = 5$ renewal matrix requires $\rho(M_d) > \text{Ocean}^5 = 367.559604$; beating Ocean from a single-block $\Delta d = 6$ code requires $|I_6| \ge 1198$.

| ID | Rigor Label | Verified | Headline Result |
|---|---|---:|---|
| **`M117.T3.1`** | `computer-assisted (exact arithmetic)` | `true` | **`SEP16` vs `ACT16` & Non-Interval `364`-Clique:** Reconstructs `d6_M1120`'s 16 masks (`ax0`, `|U_5|=772`), finds **1 extra actual separation edge `(9, 14)`** (`SEP16`: `91/120`, `13` max cliques; `ACT16`: `92/120`, `11` max cliques), and discovers non-interval clique $K_0 = \{1,2,5,6,9,10,11,12,13\}$ of size **`364`** (`+11` above `max_adj = 353`, rate `3.2525222541`, verified in $C_7^5$). Exact max biclique: `754` (`SEP16`), `765` (`ACT16`). Same `364` max clique holds on `d6_M1119` (`15` masks, extra edge `(8, 14)`). |
| **`M117.T3.2`** | `computer-assisted (exact arithmetic)` | `true` | **Genuine Multi-Gate Strict `m = 2` `SEP16`/`ACT16` Renewal Matrices:** Certifies 3 strict `m = 2` (failing `m = 1`) multi-gate models + 1 `m = 1` baseline on `d6_M1120`'s exact 16 blocks via exact equitable bisimulation, Berkowitz/CRT/Sturm roots, and `24` bitmask-verified `T = 3` (`dim = 15`) closed-walk codewords each (plus 2 negative traps caught). Peak: **`M_d_act16_m2_O12_O13`** (`14->7` quot., `|D1|=15, |D2|=3`, `max_row = 705`): **$\rho \approx 363.4122626422$** (`+0.0082688734` over `SEP16` via edge `(9, 14)`), rate `3.2514712295` (`< M116` `3.257673 < Ocean`). |
| **`M117.T3.3`** | `proved (written proof, independently reviewed)` | `true` | **1-Gate & 2-Gate Multi-Gate Collatz–Wielandt Ceilings + `M3` Tightness:** Proves that even when **`N + A > alpha_G`** genuinely breaks `M116.T3.4` (`359` `SEP16` / `314` `ACT16` triples, peaking at `N+A+O = 503` at `O=[14]`), both 1-gate `m = 2` `(B,N,A,O)` and 2-gate `m = 2` `(B,N,A,O1,O2)` obey $\rho(M_{\mathrm{inf}}) \le \alpha_G$ (strictly `< \alpha_G` for 2-gate with positive port weights). Exhaustive `common(O)` scans (`1,299`/`1,634`/`882` regions) all stay `< 364`. `M3` on `(10,13,15)` with `(220,147,220)` hits $\rho = \alpha_G = 367$ **exactly** via $v = (220, 367, 147)^\top$. |
| **`M117.T3.4`** | `computer-assisted (exact arithmetic)` | `true` | **Zero-Matmul `d6_M1120` Rigidity & Cavity LNS Audit:** Exact `uint8 Z/256Z` + bitmask audit of `d6_M1120` (`M = 1,120`, `max_hit = 19`, `238` `1`-blockers, `1,513` `2`-blockers across `1,364` `S`-pairs) proves **`0` `(1, >=2)`-swaps**, **`0` 1-step `(1,1)->free` moves**, and **`0` `(2, >=3)`-swaps** across all `1,364` pairs. Cavity LNS (`3` restarts $\times$ `200` iters, `k=3..6`, `349` plateau accepts) holds at `M = 1,120` (exploratory exact-MIS cavity run `5x250` also held at `1,120`). |

---

## 1. Exact `SEP16` vs `ACT16` Reconstruction (`M117.T3.1`)

Projecting `d6_M1120` along `ax0` partitions `U_5` (`772` vertices in $\mathbb{Z}_7^5$) into `16` nonempty $C_7$-IS mask classes (`max_wt = 2`):

| `idx` | `bits` | `w` | `idx` | `bits` | `w` | `idx` | `bits` | `w` | `idx` | `bits` | `w` |
|---:|:---|---:|---:|:---|---:|---:|:---|---:|---:|:---|---:|
| `0` | `[4]` | `212` | `4` | `[3]` | `54` | `8` | `[2]` | `13` | `12` | `[0,5]` | `6` |
| `1` | `[0,2]` | `173` | `5` | `[1,3]` | `22` | `9` | `[0]` | `11` | `13` | `[1,5]` | `3` |
| `2` | `[1,6]` | `113` | `6` | `[2,6]` | `22` | `10` | `[1]` | `7` | `14` | `[3,5]` | `1` |
| `3` | `[5]` | `112` | `7` | `[6]` | `15` | `11` | `[0,3]` | `7` | `15` | `[4,6]` | `1` |

- **Universal vs actual separation:** `SEP16` puts an edge $i \sim j$ ($i \neq j$) iff $N_{C_7}[m_i] \cap m_j \neq \emptyset$ (`91/120` edges, `13` maximal cliques). `ACT16` checks $S_i \perp S_j$ directly in $C_7^{\boxtimes 5}$ (`92/120` edges, `11` maximal cliques), revealing **1 extra actual separation edge `(9, 14)`** (`[0]` size `11` vs `[3,5]` size `1`).
- **Non-interval `364`-clique (`+11` over `max_adj = 353`):** Both `SEP16` and `ACT16` achieve maximum clique weight **`364`** on $K_0 = \{1,2,5,6,9,10,11,12,13\}$ (bitmask-verified zero-conflict in $C_7^{\boxtimes 5}$, rate $364^{1/5} = 3.2525222541$ vs `M116`'s `max_adj = 353` and `d6_M1120`'s $1120^{1/6} = 3.2225747786$). `d6_M1119` (`15` masks, extra edge `(8, 14)`) likewise reaches max clique `364`.
- **Exact maximum bicliques ($A \perp B$, not required to be cliques):** `SEP16`: $753 + 1 = 754$ ($B = \{14\}$); `ACT16`: $764 + 1 = 765$ ($B = \{14\}$).

---

## 2. Multi-Gate Strict `m = 2` `SEP16` / `ACT16` Renewal Matrices (`M117.T3.2`)

Every model below uses `d6_M1120`'s exact `16` blocks $S_0,\dots,S_{15} \subseteq \mathbb{Z}_7^5$, passes exact equitable bisimulation $MP = PQ$, passes $\chi_Q \mid \chi_M$ in $\mathbb{Z}[x]$ (pure-Python Berkowitz/CRT with holdout prime `1999`), passes exact Sturm root isolation (interval $\le 10^{-12}$), and passes direct $C_7^{\boxtimes 15}$ bitmask verification on `24` diverse $T = 3$ closed-walk codewords with pinned $(s_0, s_2, s_3)$ (per `M116.T3.2a`).

| Model (Graph) | Act $\to$ Quot | `m=1` / `m=2` | `|D1|` / `|D2|` | Max Row | Exact $\chi_Q(x)$ | Sturm $\rho(M)$ (lo) | Rate $\rho^{1/5}$ | Gap to `364` / `Ocean^5` |
| :--- | :---: | :---: | :---: | ---: | :--- | ---: | :---: | :---: |
| **`M_d_sep16_m2_O12_O13`** (`SEP16`) | `14 -> 7` | `F / T` | `16 / 3` | `705` | `x^7 - 364x^6 + 213x^5 + 1305x^4` | `363.4039937688` | `3.2514564330` | `0.596006` / `4.155610` |
| **`M_d_act16_m2_O12_O13`** (`ACT16`) | `14 -> 7` | `F / T` | `15 / 3` | `705` | `x^7 - 364x^6 + 210x^5 + 1305x^4` | **`363.4122626422`** | **`3.2514712295`** | `0.587737` / `4.147341` |
| **`M_d_sep16_m2_O11`** (`SEP16`) | `13 -> 6` | `F / T` | `13 / 5` | `632` | `x^6 - 364x^5 + 469x^4 + 124656x^3` | `361.7509648104` | `3.2484930325` | `2.249035` / `5.808639` |
| **`M_d_sep16_m1_port10`** (`SEP16`) | `10 -> 3` | `T / T` | `2 / 0` | `370` | `x^3 - 357x^2 - 91x` | `357.2547202174` | `3.2403774044` | `6.745280` / `10.304884` |

- **Exact quotient classes of `M_d_act16_m2_O12_O13` (`ACT16`):** `q0=[12]` ($O_1$), `q1=[13]` ($O_2$), `q2=[1,2,6,9,11]` ($B=326$), `q3=[5,10]` ($C=29$), `q4=[0,3]` ($N=324$), `q5=[14,15]` ($E=2$), `q6=[7]` ($A=15$), with `Q = [[6,3,326,29,324,2,15],[6,3,326,29,324,2,15],[0,3,326,29,324,2,0],[0,0,326,29,324,2,0],[6,0,0,0,0,0,15],[6,3,0,0,0,0,15],[0,3,0,0,0,0,0]]`. In `SEP16`, state `14` lacks the extra edge `(9, 14)` and drops from `q5` to `q4`, shifting `210 -> 213` and costing `-0.0082688734` in $\rho$.
- **Exact quotient classes of `M_d_sep16_m2_O11`:** `[5],[11],[1,6],[2,9,10,12,13],[4,14,15],[0]` (row sum `632` on `{5}`, `{11}`, and `625` on `{1,6}`).
- **Negative controls caught:** (1) The 1-gate `O = [13]` candidate (`M_inf = 363.803868`) fails `_check_m2` and is rejected; (2) a direct $C_7^{\boxtimes 15}$ collision from divergent non-edge `(0, 1)` with identical suffix `(12, 12)` is caught by `verify_c7_bitmask`.
- **Gap to benchmarks:** Every verified `d6_M1120` renewal matrix stays strictly below the single-state clique `K_0 = 364` (`3.2525222541`), `M116`'s `6st_m2` (`366.891225`, `3.2576728244`), and Interpolated Ocean (`367.559604`, `3.258858884021`).

---

## 3. Exact Multi-Gate Collatz–Wielandt Ceilings & `M3` Tightness (`M117.T3.3`)

Let $G$ be any separation graph on weighted blocks $w_i > 0$ with maximum clique weight $\alpha_G$.

> **Theorem T3.3a (1-Gate `m = 2` Forced-Clique Ceiling):** Let $(B, N, A, O)$ be disjoint nonempty state sets with `out[B|O] = B|N`, `out[N] = A|O`, `out[A] = O`, obeying `m = 2` soundness (C1')–(C3') with at least one non-edge in $B \times N$. Then $B \cup O$ and $N \cup A$ are both cliques of $G$, hence $w(B)+w(O) \le \alpha_G$ and $w(N)+w(A) \le \alpha_G$. Consequently, the infinite-lookahead matrix $M_{\mathrm{inf}} = \begin{pmatrix} B & N & 0 \\ O & 0 & A \\ O & 0 & A \end{pmatrix}$ obeys $\rho(M_{\mathrm{inf}}) \le \alpha_G$, and every finite-$m$ truncation obeys $\rho(M^{(m)}) \le \alpha_G$ (strictly `< \alpha_G` whenever $B + O < \alpha_G$, $N + A < \alpha_G$, or $M^{(m)} \lneq M_{\mathrm{inf}}$).

*Proof:* Because $B \times N$ has a non-edge inside `out[B]`, any non-edge $(b, o) \in B \times O$ enters $D_2$ and requires `out[b] = B|N` $\perp$ `out[o] = B|N`, impossible since $B, N \neq \emptyset$. Likewise, any non-edge $(n, a) \in N \times A$ enters $D_2$ and requires `out[n] = A|O` $\perp$ `out[a] = O`, impossible since $O \neq \emptyset$. Thus $B \perp O$ and $N \perp A$; since $B, O, N, A$ are cliques (else internal $D_1$ arises in `out[B]` or `out[N]`), both $B \cup O$ and $N \cup A$ are cliques. Applying Collatz–Wielandt with $v = (1, w(O)/w(N), w(O)/w(N))^\top > 0$ yields $(M_{\mathrm{inf}} v)_0 = B + O \le \alpha_G v_0$ and $(M_{\mathrm{inf}} v)_{1,2} = \frac{O}{N}(N + A) \le \alpha_G v_{1,2}$. $\square$

> **Theorem T3.3b (2-Gate `m = 2` Ceiling Breaking `N + A <= alpha_G`):** Let $(B, N, A, O_1, O_2)$ be disjoint nonempty sets with $O_1 \perp O_2$, `out[B|O1|O2] = B|N`, `out[N] = A|O1`, `out[A] = O2`, where $B, N, A$ are cliques and $B \times N, N \times A, B \times A$ contain non-edges. Although $N + A$ is **no longer** bounded by $\alpha_G$ (it can approach $2\alpha_G - O_1 - 2O_2 \gg \alpha_G$, genuinely breaking `M116.T3.4`), the forced clique bounds $B \le \alpha_G - O_1 - O_2$, $N \le \alpha_G - O_1 - O_2$ (or $N \le \alpha_G - O_1$ if $B \perp A$), and $A \le \alpha_G - O_2$ guarantee $\rho(Q) < \alpha_G$ strictly for **all** $O_1, O_2, \alpha_G > 0$.

*Proof:* Quotienting onto $(B \cup O_1 \cup O_2, N, A)$ gives $Q = \begin{pmatrix} B & N & 0 \\ O_1 & 0 & A \\ O_2 & 0 & 0 \end{pmatrix}$ with $\chi_Q(x) = x^3 - Bx^2 - NO_1 x - NAO_2$. Using $B \le \alpha_G - O_1 - O_2$:
$$\chi_Q(\alpha_G) = \alpha_G O_1(\alpha_G - N) + O_2(\alpha_G^2 - NA) > 0,$$
since $N \le \alpha_G - O_1 < \alpha_G$ and $A \le \alpha_G - O_2 < \alpha_G$. Moreover, for all $x \ge \alpha_G$, $\chi_Q'(x) = 3x^2 - 2Bx - NO_1 \ge \alpha_G(3\alpha_G - 2\alpha_G - \alpha_G) = 0$ strictly (as $O_1, O_2 > 0$). Thus $\chi_Q$ has no real root $\ge \alpha_G$, so $\rho(Q) < \alpha_G$. $\square$

- **Exhaustive `common(O)` scans (hypothesis breaks confirmed):** On `d6_M1120` `SEP16` (`1,299` distinct `common(O)` regions), **`359`** triples satisfy `N + A > 364` (max `N + A + O = 503` at `O=[14]`, `wO=1, wB=251, wN=262, wA=240`), yet `max M_inf = 363.80386799 < 364`. `ACT16` (`1,634` regions): `314` triples, max `N+A+O = 503`, `max M_inf = 363.80386799 < 364`. `d6_M1119` `SEP15` (`882` regions): `177` triples, max `N+A+O = 505`, `max M_inf = 363.93121854 < 364`.
- **Exact `M3` tightness on `(10, 13, 15)` in `SEP16`:** Assigning `10 -> {10, 15}`, `13 -> {10, 13, 15}`, `15 -> {13}` passes `m = 1`; with clique-feasible weights `(220, 147, 220)` ($\alpha_G = 367$), $\chi_{M_3}(x) = x^3 - 367x^2$ achieves **$\rho(M_3) = 367$ exact** with right eigenvector $v = (220, 367, 147)^\top$. *(Note: realized by splitting a single $I_{367}$ into $220 + 147$, so it matches rather than beats `367`.)*
- **Open scope note:** The 7-class `O12_O13_2g` topology also stayed $\le 367.0$ across all tested clique-feasible abstract weights (`SA` max `1.00000000 * 367` at `o1=o2=0`; adversarial hill-climb `366.96070678`), but a symbolic polytope proof for all 7-class weights was not attempted here.

---

## 4. Zero-Matmul `d6_M1120` Rigidity & Cavity LNS (`M117.T3.4`)

Pure bitmask + `bytearray(117649)` `uint8 Z/256Z` (`max_hit = 19 < 255`) audit of `d6_M1120` (`M = 1,120`, `0` free):
- **Exact local rigidity:** `238` `1`-blockers (`230` vertices with `1`, `4` with `2`) and `1,513` `2`-blockers across `1,364` distinct `S`-pairs. Exhaustive checks prove **`0` `(1, >=2)`-swaps**, **`0` 1-step `(1,1)->free` moves**, and **`0` `(2, >=3)`-swaps** across all `1,364` pairs.
- **Cavity LNS:** Verifier runs `3` restarts $\times$ `200` iters (`k = 3..6`, `349` plateau accepts): `M_best = 1,120` (`0` improvements). Exploratory runs (`1,000` randomized kicks `k = 3..10`, `5 x 250` exact-MIS cavities with BnB cap `4,000`, and `shifted_I367` `max_adj = 367` control peaking at `1,101`) likewise found no witness `> 1,120`.

---

## 5. What Changes Next & Reproduction

1. Both `SEP16` and `ACT16` on `d6_M1120` expose non-interval `364`-cliques (`+11` over `max_adj = 353`) and genuine multi-gate strict `m = 2` systems (`ACT16` peaking at **`363.412263`**, `+0.008269` over `SEP16`), yet stay strictly below `364 < 366.8912 < 367.5596 = Ocean^5`.
2. Breaking `364` (and `367.5596`) via uniform-step `SEP` renewal requires either a **larger base block family** (e.g., $\Delta d = 6$ with `M >= 1198` or a new $\Delta d = 5$ `I_{368+}`), or **multi-gate structures beyond the 2-port `(B, N, A, O1, O2)` family** where `B` and `N` themselves are not both constrained by `O_1` and `O_2`.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16/checks/check_track3_sep16_renewal.py
```
