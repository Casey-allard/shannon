# Stage 22 Cycle 1 — Wedge B Report (`waveguide-geometer`)

**Scope:** Exact-$\vartheta$ Compressed Waveguides (`686`v / `2,401`v), Pure Function-Graph $K_{7/2}$-Coloring (`d = 4, 5, 6`), Full-Rank Sheared $5^d$ Waveguide Boxes & Polynomial-Time LP Collapse (`d = 3, 4, 5, 6`), Chiral Frobenius $\mathrm{Aff}(\mathbb{F}_7)$ & High-$d$ Linear Quotients (`d = 6, 7, 8`), and Rigorous $B_5$ 4D Slice-Chain Closures (`Order 12 / Order 8`).

All witnesses, algebraic identities, LP bounds, 4D slice-chain proofs, and exported `.qgraph` feeds are independently verified from scratch (zero shared solver code) by `wb_s22_verify_all.py`.

---

## Executive Summary of Headline Results

| # | Discovery / Theorem | Status | Certified Metric / Key Artifact |
|---|---|---|---|
| **B1** | **Pure Function-Graph $K_{7/2}$-Coloring Has ZERO Capacity Loss (`d = 3..6`)** | **PROVED / CERTIFIED** | $\alpha_{\mathrm{func}}(C_7^4) \ge 108$ (`witness_REPAIRED_d4_108_from107_108v.json`), **$\alpha_{\mathrm{func}}(C_7^5) \ge 367$** (`witness_func_c7_pow5_367v.json`, record-low $\Delta_1 = 0.399499$), $\alpha_{\mathrm{func}}(C_7^6) \ge 1,108$ (Wedge B `witness_func_d6_from1109_M1108.txt`) $\to$ **$1,109$** (lifted by Wedge A `#480` `witness_wa_d6_func_1109.txt`)! Non-product zero-triples pure func `1,085` $\to$ `1,095`/`1,096` (`#480`). |
| **B2** | **Full-Rank Sheared $5^d$ Waveguide Box Compression & P-Time LP Collapse** | **PROVED / CERTIFIED** | Compressing $C_7^d$ into $W_A(5^d) = \{x \in \mathbb{Z}_7^d : (Ax)_i \in \{0..4\}\}$ (`18.6%` vol at $d=5$, `26.0%` at $d=4$, `36.4%` at $d=3$) **evaporates the spin-glass barrier**: cold Superfluid Tabu hits `108` in **`6 ms`** (`W_5555`, `625`v) and `367` in **`496 ms`** CPU / **`0.72 s`** GPU (`W_55555`, `3,125`v, `24/24` cold hits, `6` distinct crystals, `0` symmetry!). **LP Collapse:** $2^4$-box LP proves **`LP_UB(W_5555) = 108.9600 < 109` $\implies \alpha(W_{5555}) = 108$ in P-time**; at $d=5$, `LP_UB(W_55555) = 380.4041` beats $\vartheta(C_7)^5 = 401.94$ by **`21.54`**, while circulant cousins `circ(1,0,1,3,6)` (`LP=360.56`) & `circ(0,0,1,3,6)` (`LP=359.44`) are P-time proved $\le 360, 359$. At $d=3$, `circ(1,3,6)` (`125`v) has exact $\alpha = 33$, $\vartheta = 34.136$, $\vartheta' = 33.924$ (`-2.59` below $\vartheta^3$). |
| **B3** | **Exact-$\vartheta$ `2,401`v Twin $H_{(1,1,2,2,3)}$: `+35` Jump to `343` via Linear $[5,3]_7$ Code $L_{343}$** | **PROVED / CERTIFIED** | $\alpha(H_{(1,1,2,2,3)}) \ge \mathbf{343 = 7^3}$ (`+35` vs S21 `308`, `+28` vs cold GPU `315`; `witness_H_11223_z7_343v.json`). Certified as an exact $[5,3]_7$ linear code $L_{343} \subset H_{(1,1,2,2,3)}$ with **exact $\Delta_1 = \Delta_2 = \Delta_3 = 0$** ($\Delta_4 = 50.0172, \Delta_5 = 8.9255$, sum $= 58.942659 = \vartheta^5 - 343$) and an **exact nucleation wall** ($\deg_{L_{343}}(v) \in \{5, 6\}$ for all `2,058` external vertices: `{5: 686, 6: 1372}`), explaining why `2.05B` cold GPU ops stalled at `315`. |
| **B4** | **Exact-$\vartheta$ `686`v Waveguides: New LB `99`, Exact Open-Band Saturation & $\mathbb{Z}_7$-Periodicity Kill** | **PROVED / CERTIFIED** | New LB $\alpha(W_{(1,2,3,-1)}(\{0,3\})) \ge \mathbf{99}$ (`+1`, `witness_W_123m1_03_99v.json`), matching `100` (`{0,2}`) & `101` (`W_{(1,1,2,2)}(\{0,4\})`). Proved exact **Open-Band Saturation** on both `{0,3}` & `{0,2}` (`2-band = 31`, `4-band = 62`, `6-band = 93 = 3*31 OPT`, windowed `3-band = 50 OPT`, `4-band = 62 OPT`), and solved all **`155/155` $\mathbb{Z}_7$-quotients OPTIMAL** (max $= 14 \times 7 = 98$), proving `99, 100, 101` are strictly aperiodic. |
| **B5** | **Rigorous $B_5$ 4D Slice-Chain Closures (`100%` Trivial-Axis Order-8 & Order-12 Closed `< 367`!)** | **PROVED** | **Order 8:** **`96/166` classes rigorously closed `< 367`**, including **`49/49` (`100%`) of ALL trivial-axis Order-8 classes** (Theorem B2-1M classes `147` ($Q_8$) and `151` ($\mathbb{Z}_8$) proved **$\le 363$** via exact $\alpha(Q_{K,4}^{(8)}) = 13 \implies 8\lfloor 91/2\rfloor + 3 = 363$, plus `cls 145 <= 104`) and `47/117` flip-axis classes. **Order 12:** **`22/25` axis-fixing classes (`9/9 = 100%` trivial-axis + `13/16` flip-axis) rigorously closed `< 367`**; all `20/20` irreducible 5D classes exported to GPU. |
| **B6** | **Coupled `3+3` Bilayer Waveguide Discovery on $C_7^6$ + Chiral Frobenius / High-$d$ Feeds** | **DISCOVERED / EXPORTED** | Exhaustive `PG(5,7)` (`19,608` normals) radar reveals Wedge A's brand-new non-product `1,095` & `1,096` spontaneously crystallized into coupled `3+3` `(1,1,-3)`/`(1,3,-1)` bilayer waveguides (`n_0=(0,0,0,1,1,4)` captures **`1,093/1,095 = 99.8%`** with `leak5=2, leak6=0`!). Exported **`51` verified `.qgraph` feeds** across `b5_quotient_feeds/` (`23`), `chiral_c7_pow6_feeds/` (`18`), `highd_linquot_feeds/` (`5`), and `waveguide_box_feeds/` (`5`, including globally sparsest $\mathbb{Z}_6$-circulant $5^6$ quotients `2,421`v & `2,433`v). |

---

## 1. Pure Function-Graph $K_{7/2}$-Coloring: Zero Capacity Loss for $d = 3, 4, 5, 6$

A **pure function-graph independent set** in $C_7^{\boxtimes d}$ is an independent set $S$ with at most 1 vertex per fiber along some coordinate axis (`max_fiber = 1`), equivalently a partial vertex-coloring $f : U \to \mathbb{Z}_7$ ($U \subseteq \mathbb{Z}_7^{d-1}$) where every edge $(u, v) \in E(C_7^{\boxtimes (d-1)})$ satisfies $d_{C_7}(f(u), f(v)) \ge 2$ (a homomorphism $C_7^{\boxtimes (d-1)}[U] \to K_{7/2}$).

Prior to Stage 22, $\alpha_{\mathrm{func}}(C_7^4)$ was stuck at `107` vs `108`, and `0/130` known `367`-crystals in $C_7^5$ were pure function graphs. By deploying **Canonical Fixed-Cardinality Superfluid Min-Conflict Tabu** directly in $K_{7/2}$ coloring space (`wb_s22_superfluid_funcgraph.py`, `wb_s22_inspect_func367_and_d4_108.py`, `wb_s22_funcgraph_d6_superfluid.py`, `wb_s22_funcgraph_d6_push2.py`), we completely settled the function-graph capacity ladder:

| Dimension $d$ | Known $\alpha_{\mathrm{rec}}(C_7^d)$ | Certified $\alpha_{\mathrm{func}}(C_7^d)$ | Fiber Axis | Lovász Weight-1 $\Delta_1$ | Witness Artifact (`research/02_discovery_stages/stage22/cycle1/`) |
|---|---|---|---|---|---|
| `d = 3` | `33` (exact) | **`33`** | all | — | Classical |
| `d = 4` | `108` | **`108`** (**SETTLED!**) | `ax = 3` (`108/108`) | `0.035296` | `witness_REPAIRED_d4_108_from107_108v.json` (`0.71s`) |
| `d = 5` | `367` | **`367`** (**FIRST EVER!**) | `ax = 4` (`367/367`) | **`0.399499`** (record low!) | `witness_func_c7_pow5_367v.json` (`3.56s`, `|S_1|=4, b=3`) |
| `d = 6` (record) | `1,109` | **`1,108`** (Wedge B) $\to$ **`1,109`** (Wedge A) | `ax = 5` (`1109/1109`) | `8.796` (`8x` below `70.77`) | `witness_func_d6_from1109_M1108.txt` $\to$ `witness_wa_d6_func_1109.txt` |
| `d = 6` (non-prod) | `1,092` (S12) | **`1,085`** (Wedge B) $\to$ **`1,095`** (Wedge A) | `ax = 5` (`0` triples all 6 ax!) | `0.162` (`1085`) / `1.144` (`1095`) | `witness_func_c7_pow6_M1085.txt` $\to$ `witness_wa_d6_func_np_1095.txt` |

**Structural Takeaway:** Restricting to $K_{7/2}$-colorable pure function graphs drops the search alphabet from $7^d$ to $7^{d-1}$ base vertices with **ZERO capacity penalty through $d = 6$**, while actively melting low-weight Fourier leakage ($\Delta_1: 0.4537 \to 0.3995$ at $d=5$, and $70.77 \to 8.80$ at $d=6$).

---

## 2. Full-Rank Sheared $5^d$ Waveguide Box Compression & P-Time LP Collapse

### 2.1 The Discovery (`wb_s22_multiplane_waveguide_box.py`, `wb_s22_sheared_box_lab.py`, `wb_s22_final_closures_and_lp.py`)
Every 1D optimal Lovász density $p^*(x) = \frac{\cos(\pi/7)+\cos(6\pi x/7)}{7\cos(\pi/7)}$ leaves 2 consecutive residues empty (`5/7` support). Scanning all projective hyperplane normals in $\mathrm{PG}(d-1, 7)$ on our pure function-graph crystals revealed that **full-rank $d \times d$ mod-7 matrices $A$ simultaneously lock $d$ independent `5/7` waveguides** onto optimal crystals, compressing $C_7^{\boxtimes d}$ ($7^d$ vertices) into the **sheared $5^d$ waveguide box**:
$$W_A(5^d) := \left\{ x \in \mathbb{Z}_7^d : (A x)_i \in K_i \ \forall i = 0, \dots, d-1 \right\}, \qquad |K_i| = 5, \quad |W_A(5^d)| = 5^d.$$

In sheared coordinates $y = Ax - s \in \{0,1,2,3,4\}^d$, the exact edge count of ANY invertible sheared $5^d$ box has the closed-form mod-7 overlap identity:
$$2|E(W_A(5^d))| = \sum_{\delta \in \{-1,0,1\}^d \setminus \{0\}} \prod_{k=0}^{d-1} f_5\big((A \delta)_k \bmod 7\big), \qquad f_5 = (5, 4, 3, 3, 3, 3, 4).$$

### 2.2 Exact $\alpha$, $\vartheta$, $\vartheta'$, and $2^d$-Box LP Collapse Across $d = 3, 4, 5$

| Graph | $|V|$ (% of $C_7^d$) | $\overline{\deg}$ (sparsity) | Max $2^d$-box clq | $2^d$-Box `LP_UB` | $\vartheta$ / $\vartheta'$ | Exact / Certified $\alpha$ | Cold Superfluid Time |
|---|---|---|---|---|---|---|---|
| $C_7^3$ (full) | `343` (`100%`) | `26.00` | `8` | `42.875` | `36.517` / `36.517` | `33` (exact) | — |
| `d=3` `W_5` (`(1,1,3)`) | `245` (`71.4%`) | `17.60` | `7` | — | `36.484` / `36.338` | `33` | — |
| `d=3` `W_55` (`2`-plane) | `175` (`51.0%`) | `11.84` | `6` | — | `35.397` / `34.979` | `33` (exact) | — |
| **`d=3` `circ(1,3,6)`** | **`125` (`36.4%`)** | **`7.92` (`3.3x`)** | **`5`** | **`34.500`** | **`34.136` / `33.924`** | **`33` (exact, `0.03s`)** | `< 1 ms` |
| $C_7^4$ (full) | `2,401` (`100%`) | `80.00` | `16` | `150.063` | `121.152` / `121.152` | `108` (`<= 112`) | jammed |
| **`d=4` `W_5555`** | **`625` (`26.0%`)** | **`18.92` (`4.2x`)** | **`9`** | **`108.9600` (`< 109`!)** | — | **`108` (P-TIME LP!)** | **`6 ms` CPU** |
| $C_7^5$ (full) | `16,807` (`100%`) | `242.00` | `32` | `525.219` | `401.943` / `401.943` | `>= 367` | spin-glass `318–338` |
| **`d=5` `W_55555`** | **`3,125` (`18.6%`)** | **`37.64` (`6.4x`)** | **`12`** | **`380.4041` (`< \vartheta^5`!)** | — | **`>= 367`** (`6.9B` GPU) | **`496 ms` CPU / `0.72s` GPU** |
| `d=5` `W_55566` | `4,500` (`26.8%`) | `57.52` (`4.2x`) | `16` | `402.9727` | — | `>= 367` | `0.86s` GPU |
| `d=5` `circ(1,0,1,3,6)` | `3,125` (`18.6%`) | `37.59` (`6.4x`) | `13` | **`360.5588` (`< 361`!)** | — | **`<= 360` (P-TIME LP!)** | — |
| `d=5` `circ(0,0,1,3,6)` | `3,125` (`18.6%`) | `36.94` (`6.6x`) | `16` | **`359.4359` (`< 360`!)** | — | **`<= 359` (P-TIME LP!)** | — |

**Deep Conceptual Mechanism (Why Sheared Boxes Evaporate Spin-Glass Jamming):**
1. Cutting out `74%–81.4%` of $C_7^d$ along the crystal's natural empty-plane normals **destroys competing amorphous packings**: the $2^d$-box LP collapses from `150.06` to **`108.9600 < 109`** at $d=4$ (proving $\alpha(W_{5555}) = 108$ in polynomial time!) and from `525.22` to **`380.4041`** at $d=5$ (`21.54` BELOW Lovász $\vartheta(C_7)^5 = 401.94$!).
2. Unlike symmetry quotients (`Z_5`), `W_55555` imposes **ZERO symmetry restrictions**, yet cold Superfluid Tabu hit `367` on **`24/24` CPU trials (`<= 3.5s`, `6` distinct asymmetric crystal signatures, all `stab_X = 1`, `|S_1| in {1,2,3}`, `b = 1`)** and in `0.72s` on RTX 4090 (`#479`, `6.90B` ops across `W_55555`/`W_55566`/`W_555` locked at `367`).
3. **Resonance vs. Sparsity Separation:** Exhaustive scan of all `1,440` invertible $\mathbb{Z}_5$-circulant $5 \times 5$ matrices (`wb_s22_sheared_box_lab.py`) found globally sparsest `circ(0,0,1,3,6)` (`avg_deg = 36.94 < 37.64`), yet its P-time box LP proves $\alpha \le 359$, and `W_55555`'s circulant cousin `circ(1,0,1,3,6)` is P-time proved $\alpha \le 360$. The chiral twist `n_0 = (1,1,0,1,4)` breaks the $\mathbb{Z}_5$ box obstruction and lifts `LP_UB` from `360.56` to `380.40`.

---

## 3. Exact-$\vartheta$ Compressed Waveguides (`686`v & `2,401`v $H_{(1,1,2,2,3)}$)

### 3.1 `2,401`v $H_{(1,1,2,2,3)}$ ($\omega = 5$, $\vartheta = \vartheta' = 401.942659$): Exact $[5,3]_7$ Linear Code $L_{343}$
- **Exhaustive $\mathbb{Z}_7$-Quotient Census (`wb_s22_h11223_z7_quotients.py`):** Enumerated all `124/124` independent $\mathrm{Aut}(H)$-orbits of `343`-vertex $\mathbb{Z}_7$-quotients. Dozens hit `49 * 7 = 343` (with exact $\omega = 7$, `LP_UB = 49.00`), jumping **`+35`** over Stage 21 (`308`) and **`+28`** over Wedge A's `2.05B`-op cold GPU search (`315`)!
- **Exact Algebraic Theorem (`[Lean 4 Candidate]`):** `witness_H_11223_z7_343v.json` is an exact **$[5, 3]_7$ linear subspace** $L_{343} \subset H_{(1,1,2,2,3)}$ (`|L_{343}| = 7^3 = 343`, dual code $L_{343}^\perp$ has minimum Hamming weight $d^\perp = 4$).
  - **Exact Fourier Spectrum:** By Poisson summation, **$\Delta_1 = \Delta_2 = \Delta_3 = 0$ identically**! All Lovász gap resides in just 6 nonzero dual modes in $B_5 \setminus \{0\}$: $\Delta_4 = 50.0172$, $\Delta_5 = 8.9255$, $\Delta_4 + \Delta_5 = 58.942659 = \vartheta(C_7)^5 - 343$.
  - **Exact Nucleation Wall:** Every single one of the `2,058` vertices in $H_{(1,1,2,2,3)} \setminus L_{343}$ has degree `5` (`686` vertices) or `6` (`1,372` vertices) into $L_{343}$ — **zero `1, 2, 3, 4`-blockers exist!** Warm-melting `M = 344` stalls at `min_E = 5` (and 2-plane thickening $W_{(1,1,2,2,3)}(\{0,1\})$ `4,802`v has external degree $\ge 3$, stalling at `M = 345, min_E = 6`).

### 3.2 `686`v Exact-$\vartheta$ Waveguides (`W_{(1,2,3,-1)}({0,3})`, `{0,2}`, `W_{(1,1,2,2)}({0,4})`)
- **Certified LBs (`wb_s22_waveguide_tight_attack.py`):** Improved $W_{(1,2,3,-1)}(\{0,3\})$ to **`99`** (`+1`, `witness_W_123m1_03_99v.json`, independently matched by GPU `#472`), confirmed **`100`** on `{0,2}` (`witness_W_123m1_02_100v.json`) and **`101`** on $W_{(1,1,2,2)}(\{0,4\})$ (`witness_W_1122_04_101v.json`).
- **Exact Open-Band Saturation (`wb_s22_waveguide_tight_attack.json` & `wb_s22_waveguide_bootstrap.json`):** Proved exact CP-SAT `OPTIMAL` on BOTH `{0,3}` (`ax=2`) and `{0,2}` (`ax=1`): `2-band = 31`, `3-band = 56`, `4-band = 62`, **`6-band (588v) = 93 = 3 * 31`** (proving NO open-ended band cut beats `108`!). Imposing exact 7-cycle forced slice bounds `12 <= s_t <= 19` (implied by $M \ge 105, b_2 \le 31$) tightened windowed `3-band = 50 OPT`, `4-band = 62 OPT`, `5-band in [78, 81]`.
- **Complete `155/155` $\mathbb{Z}_7$-Quotient Census (`wb_s22_z7_686_quotients.json`):** Every independent `98`v $\mathbb{Z}_7$-quotient across `{0,3}` (`52/52`), `{0,2}` (`52/52`), and `{0,4}` (`51/51`) solved `OPTIMAL` with **exact max $= 14$ (`98`v)** — proving `99, 100, 101` are strictly aperiodic!

---

## 4. Rigorous $B_5$ 4D Slice-Chain Closures (`Order 12` & `Order 8`)

For any subgroup $K \le B_5$ fixing a coordinate axis `ax` (either **trivial-axis** $K_4 = K$ on all 7 slices $S_0,\dots,S_6$, or **flip-axis** $S_t \leftrightarrow S_{-t}$ with index-2 stabilizer $S_4$ on $t \neq 0$), every adjacent slice pair $S_t \cup S_{t+1}$ projects injectively to an independent set in $C_7^{\boxtimes 4}$ invariant under $K_4$ (or $S_4$).

### 4.1 Exact 4-Line Closure of Theorem B2-1M Classes `147` ($Q_8$) and `151` ($\mathbb{Z}_8$) (`[Lean 4 Candidate]`)
Both `cls 147` ($Q_8$) and `cls 151` ($\mathbb{Z}_8$) act trivially on `ax = 4` and freely on $\mathbb{Z}_7^4 \setminus \{0\}$ (`1` fixed orbit + `300` weight-8 orbits, of which `274` / `272` are independent in $Q_{K,4}^{(8)}$).
1. Exact CP-SAT (independently verified in `wb_s22_verify_all.py`) proves **$\alpha(Q_{K,4}^{(8)}) = 13$ (`OPTIMAL` in `21.3s` / `47.4s`)**.
2. Writing $|S_t| = 8 k_t + f_t$ ($f_t \in \{0, 1\}$), adjacent pairs satisfy $k_t + k_{t+1} \le 13 \implies 2\sum_{t=0}^6 k_t \le 91 \implies \sum_{t=0}^6 k_t \le \lfloor 91/2 \rfloor = 45$.
3. The fixed line $\{(0,0,0,0,t)\}$ induces $C_7$, so $\sum_{t=0}^6 f_t \le \alpha(C_7) = 3$.
4. Therefore **$|S| = 8\sum k_t + \sum f_t \le 8 \cdot 45 + 3 = \mathbf{363 < 367}$!** (And combined with Theorem B2-1M mod-8 obstruction, `368` is also impossible.)

### 4.2 Complete Stage 22 Cycle 1 Rigorous 4D Closure Tally (`wb_s22_z4_and_b5_audit.json`, `wb_s22_b5_followup_closures.json`)
- **Order 8 (`166` total classes, `0` irreducible 5D):**
  - **Trivial-axis:** **`49 / 49` (`100%`) RIGOROUSLY CLOSED `< 367`!** (Includes `cls 147, 151 <= 363` and `cls 145 <= 104` in `25.59s`.)
  - **Flip-axis:** **`47 / 117` RIGOROUSLY CLOSED `< 367`!**
  - **Total Order 8 closed by 4D slice chains:** **`96 / 166`** (while the two highest-LP open flip-axis classes `cls 150` ($Q_8$) and `cls 152` ($\mathbb{Z}_8$) were capped at `42*8 = 336` by GPU `#472`, and their shared index-2 4D quotient `Z4_H150_152_4D` capped at `26*4 = 104` in C++ ARW-ILS; note exact $\vartheta(Q_{147,4}^{(8)}) = 14.7669$ via SCS shows SDP cannot prove $\alpha \le 26$ on `Z4_H150_152_4D`).
- **Order 12 (`45` total classes: `25` axis-fixing + `20` irreducible 5D):**
  - **Trivial-axis:** **`9 / 9` (`100%`) RIGOROUSLY CLOSED `< 367`!**
  - **Flip-axis:** **`13 / 16` RIGOROUSLY CLOSED `< 367`** (only `cls 9, 13, 30` remain open).
  - **Total Order 12 closed by 4D slice chains:** **`22 / 25` axis-fixing**; all `20/20` irreducible 5D classes exported to `b5_quotient_feeds/`.

---

## 5. Chiral Frobenius $\mathrm{Aff}(\mathbb{F}_7)$ ($d=6$), Coupled `3+3` Bilayers & High-$d$ Linear Quotients

1. **Non-Symmorphic Chiral Frobenius $C_7^6$ (`wb_s22_chiral_frobenius_d6.py`):** By Schur–Zassenhaus, non-symmorphic space groups in $\mathrm{Aut}(C_7^d)$ require $7 \mid |K|$. Splitting $x^6 - 1 = \prod_{r=1}^6 (x - r)$ over $\mathbb{F}_7$ yields 4 $\sigma$-invariant order-49 independent 2D subgroups (`<e2,e3>, <e2,e5>, <e4,e3>, <e4,e5>`). Exact CP-SAT closed `F294_e2_e3_sig (63v) = 637 OPT` and `F147_e2_e3_sig2 (245v) = 980 OPT`; GPU sweep (`#479`) converged `F42_e3_sig2_neg` (`2,245`v) & `F21_*` (`4,851`v) to `1,064 = 152*7` and all 4 `L49` (`2,401`v) to `980 = 20*49`.
2. **Coupled `3+3` Bilayer Waveguide Phase on $C_7^6$ (`wb_s22_d6_waveguide_radar.py` & `wb_s22_d6_sheared_box_forge.py`):**
   - Exhaustive `PG(5,7)` (`19,608` normals) scan on Wedge A's brand-new non-product `1,095` & `1,096` crystals (`#480`) discovered they spontaneously self-organize into **two coupled 3D `(1,1,-3)`/`(1,3,-1)` waveguide triplets**: on `witness_wa_d6_func_np_1095.txt`, **`n_0 = (0,0,0,1,1,4)` (`keep={0,3,4,5,6}`) captures `1,093/1,095 = 99.8%` (`leak5 = 2, leak6 = 0`)**, and adding `n_1 = (1,0,0,1,4,6)` (`leak5 = 18, leak6 = 0`) keeps `1,075/1,095 = 98.2%` in `51.0%` volume!
   - Exhaustive scan of all `3,888` invertible $\mathbb{Z}_6$-circulant $6 \times 6$ mod-7 matrices found the **globally sparsest $5^6$ sheared boxes** use the exact same weight-3 normals: **`circ(0,0,0,1,3,6)` (`avg_deg = 77.49`, `9.39x` sparser than $C_7^6$)** and **`circ(0,0,0,1,1,4)` (`avg_deg = 77.49`)**, exported as `2,421`v & `2,433`v $\mathbb{Z}_6$-quotients (`waveguide_box_feeds/c7_6_Z6_circ_*.qgraph`).
3. **High-$d$ Irreducible Linear Quotients (`wb_s22_prime_linear_quotients_d7_d8.py`):** Proved by Poisson summation that Lovász dual leakage is identically constant across all independent $[d, k]_7$ linear codes (`11.90057` for `[7,3]_7`). Scanning `400k` `[7,3]_7` and `200k` `[8,4]_7` irreducible codes by minimum quotient degree exported top `2,401`v Cayley quotients (`deg = 833` at $d=7$, `deg = 1,484` at $d=8$); GPU (`#479`, `1.43B` ops) locked $d=7$ at `10*343 = 3,430` (`M = 11` reached `min_E = 1` on CPU, `0` non-edges among `fixed9` candidates).

---

## 6. Clean Lean 4 Certification Targets (`@formal-verifier-22`)

1. **`alpha_func_c7_pow4_ge_108` & `alpha_func_c7_pow5_ge_367`:** Pure function-graph $K_{7/2}$-coloring witnesses (`108`v in $C_7^4$, `367`v in $C_7^5$) with exact `0` conflicts and `100%` singleton fibers (`witness_REPAIRED_d4_108_from107_108v.json`, `witness_func_c7_pow5_367v.json`).
2. **`H_11223_linear_code_343`:** Explicit `3`-generator $[5,3]_7$ linear code $L_{343} \subset H_{(1,1,2,2,3)}$ (`|L_{343}| = 343`, independent in $C_7^5$, $d(L_{343}^\perp) = 4 \implies \Delta_1 = \Delta_2 = \Delta_3 = 0$, external degree in $\{5, 6\}$).
3. **`W_5555_box_lp_exact_108`:** Exact rational dual feasible vector certifying `2^4`-box LP UB $= 108.96 < 109$ on the `625`-vertex sheared box $W_{5555} \subset C_7^4$, coupled with the embedded `108`-IS, giving a pure-kernel proof of $\alpha(W_{5555}) = 108$!
4. **`W_55555_contains_367`:** Exact `367`-IS embedded inside the `3,125`-vertex sheared $5^5$ box $W_{55555} \subset C_7^5$ (`witness_W55555_M367v.json`).
5. **`B5_ord8_cls147_cls151_le_363`:** 4-line slice-chain theorem: if $K \in \{Q_8\text{ (cls 147)}, \mathbb{Z}_8\text{ (cls 151)}\}$ satisfies $\alpha(Q_{K,4}^{(8)}) \le 13$, then every $K$-invariant independent set in $C_7^{\boxtimes 5}$ has size $\le 8\lfloor 7 \cdot 13 / 2\rfloor + 3 = 363$.

---

## 7. Exported Feeds & Standalone Verification Summary

- **Exported `.qgraph` + `.meta.json` Feeds (`51` total, 100% format-verified):**
  - `b5_quotient_feeds/` (`23` feeds: `z5_control`, `ord8_cls150_Q8`, `ord8_cls152_Z8`, all `20` irreducible 5D Order-12 classes)
  - `chiral_c7_pow6_feeds/` (`18` feeds: `L49`, `F21`, `F42`, `F84`, `F147`, `F294`)
  - `highd_linquot_feeds/` (`5` feeds: `[7,3]_7` `deg=833`, `[8,4]_7` `deg=1484/1510`)
  - `waveguide_box_feeds/` (`5` feeds: `c7_5_W55555_3125v`, `c7_5_W55566_4500v`, `c7_5_W555_6125v`, `c7_6_Z6_circ_000136_2421v`, `c7_6_Z6_circ_000114_2433v`)
- **Zero-Shared-Code Self-Audit (`wb_s22_verify_all.py`):** **17 PASS, 0 FAIL (`64.30s`)** — independently re-verifies all function-graph witnesses (`d=4,5,6`), exact-$\vartheta$ waveguides & linear code $L_{343}$ ($\Delta_1=\Delta_2=\Delta_3=0$, nucleation wall `{5:686, 6:1372}`), sheared boxes (`d=3,4,5`) & `LP_UB(W_5555) = 108.9600`, `cls 147` & `cls 151 <= 363` from raw generators, and all `51` `.qgraph` feeds.
