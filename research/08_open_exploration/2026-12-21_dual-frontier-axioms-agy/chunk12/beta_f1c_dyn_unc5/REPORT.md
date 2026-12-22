# Team `Beta-F1c-Dynamic-Shrinking-And-Unc5` — Chunk 12 Report

**Reference parameters (`CLARABEL`, shrunk `F1c` polar):**
- `VARTHETA_C7 = 3.3176672074`, `THETA_LB_C23 = 3.2588407547`, `r_0 = 0.3068575838`, `1/r_0 = 3.2588407547`
- `r_0^-3 = 34.609029` ($C_7^3 \boxtimes C_5$), `r_0^-4 = 112.785315` ($C_7^4 \boxtimes \overline{C_7}$), `1/r_0 - 1 = 2.2588407547`
- $D(C_5) = \operatorname{TH}(\overline{C_5})$, $D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{y \ge 0 : \mathbf{1}_7^\top y \le 1/r_0\}$

**Deliverables (strictly inside `chunk12/beta_f1c_dyn_unc5/`, zero compiled binaries, zero `__pycache__`, zero temp dumps):**
- [script.py](script.py) (`50.12 s`, Python 3.15 `-B -W error`, `rc = 0`, zero warnings; `py_compile` clean)
- [results.json](results.json) (`174,543` bytes, strict RFC 8259 JSON, `allow_nan=False`, full witness vertex lists, full IEEE-754 `y*` dual vectors, and all `CLARABEL` certification residuals)
- C++ sources (all binaries removed): [c5_exact_unconstrained.cpp](c5_exact_unconstrained.cpp), [c5_unconstrained_full.cpp](c5_unconstrained_full.cpp), [c5_hunt_a4567.cpp](c5_hunt_a4567.cpp), [k5_cb7_skew_hunt.cpp](k5_cb7_skew_hunt.cpp), [k5_cb7_distinct_f56.cpp](k5_cb7_distinct_f56.cpp), [k5_cb7_climb_230.cpp](k5_cb7_climb_230.cpp), [k5_cb7_push_236.cpp](k5_cb7_push_236.cpp), [goal_c_c72_k1_hunt.cpp](goal_c_c72_k1_hunt.cpp), [exact_c72_h1.cpp](exact_c72_h1.cpp)
- Raw JSON receipts (strict RFC 8259): `c5_hunt_a{4,5,6,7}_out.json`, `k5_cb7_skew_results.json`, `k5_cb7_distinct_f56_results.json`, `k5_cb7_climb_230_results.json`, `k5_cb7_push_236_results.json`, `goal_c_c72_k1_results.json`

---

## Executive Summary

| Goal | Target | Verdict | Headline Result |
|---|---|---|---|
| **A** | Unconstrained (zero `Z_2`) $C_7^3 \boxtimes C_5$ `[9,9,24,9,24]` | **`OPEN_NO_WITNESS_FOUND`** (2 Chunk 11 bugs caught & fixed) | Found & fixed **two** bugs in Chunk 11 (`F_0 ⊆ R(F_1 ∪ F_3)` reversed `N(F_3)`; `greedy_col_ub` used `andnot` = `χ` instead of `&` = `χ̄`). Verified exact theorem on **`4/4`** Chunk 6 PCs (`F_0 ⊆ R(F_3)` is `False` on all 4). Exact zero-truncation connected tight swaps across all `1,016` `Aut(C_7^3)` orbits: **`s1=4,689, s2=5,544, s3=8,370, s4=13,603, s5=24,180, s6=43,007, s7=75,131`**. Self-test `3/3 PASS` at `f0_tested=1`; scanned all **`82,919`** exact `W0`-passing `(F_1,F_2,F_3)` triples for `a=4..7` → **`0` hits** (`[9,9,24,9,24]` stays honestly open). |
| **B** | Skewed $C_7^4 \boxtimes \overline{C_7}$ (`16,807` verts, `235/236` threshold) | **New `\|I\| = 232` & `h_D = 108.988701` records** (no `F1c` kill yet) | Proved **exact overlap theorem** ($F_5=F_6 \implies |I| \le 2\alpha(C_7^4) \le 230 < 236$; `[20x5,68x2]` requires $|F_5\cap F_6|\le 55$, or $\le 48$ if $\alpha=108$) and **exact analytical slope** $h_D([a\times 5, b\times 2]) = b + (1/r_0 - 1)a$ ($b \ge a$), showing **`[19x5,70x2]` (`\|I\|=235`, `h_D=112.917975`)** also beats `F1c`. Verified **`57/57`** witnesses `0` edges; **broke `231 = 33×7` (`\|I\| = 232`, 4 distinct profiles)** and jumped **`h_D`: `108.000005 → 108.988701`** (`max_r0: 0.310202 → 0.310166`, `m=[48,27,27,27,27,27,48]`; max `b=50` at `[50,50,26,26,26,26,26]`). |
| **C** | Dynamic product-level shrinking `D_dyn(K_1)` soundness test | **`CONSISTENT_AT_K1_AND_K2_NO_KILL`** | Proved exact polarity $\phi_D(G) = \min\{t : \exists y \in D, t y \ge \mathbf{1}\}$, verified on `C_5, C_7, Cbar_7` (`phi_D_cap(Cbar_7) = 7 r_0 = 2.148003`). Proved **`h_{D_dyn(K_1)}(1_81) = φ_{D_dyn(K_1)}(K_1) = 9.0` EXACT** (`CLARABEL` `[3 cuts]`: `9.00000003`, `min_eig = -8.3e-10`). `D_dyn(K_1)` cleanly cuts off Chunk 11's `y_t` (`r_0 m(I_8)^T y_t = 1.005441 > 1`) while retaining zero-padded `z_cb7 ∈ D(Cbar_7)`. At `k=2`, verified **`21`-IS of $C_7^2 \boxtimes H_1$** (`0` edges, `h_TH(C_9) = 10.270798`, `r_0^2 h = 0.967115 < 1`, `4`-clique UB $\alpha \le 22$); kicking `u = (1/9)1_81` out of `D_dyn^(2)(K_1)` requires $\alpha(C_7^2 \boxtimes K_1) \ge 96$ (`9/r_0^2 = 95.5804`). |

---

## 1. Goal A — Unconstrained $C_7^3 \boxtimes C_5$ (Zero `Z_2` Assumption)

### Two Chunk 11 Bugs Caught & Fixed
1. **Reversed `N(F_3)` condition:** Chunk 11's `check_complete_c5` imposed $F_0 \subseteq R(F_1 \cup F_3) = V \setminus N[F_1 \cup F_3]$. In fact, since $F_3 \cup F_4$ is a `33`-IS and $\alpha(C_7^3) = 33$, every $v \in F_0$ **must** satisfy $v \in N(F_3)$ (else $F_3 \cup F_4 \cup \{v\}$ is a `34`-IS). The exact disjoint domains are:
   $$W_0 := N(F_3) \setminus (N[F_1] \cup F_2), \qquad W_4 := V \setminus (N[F_3] \cup F_1), \qquad W_0 \cap W_4 = \emptyset.$$
   All **`4 / 4`** Chunk 6 `a+b=33` positive controls satisfy $F_0 \subseteq W_0$, $F_4 \subseteq W_4$, and **`F_0 ⊆ R(F_3) = False`**:
   - `m=[3,3,30,3,30]`: `|W0|=18, |W4|=274, |F2∩F4|=0`, `|F0∩N(F3)|=3/3`, `EXACT HiGHS α(cand4)=30` (`46.50 s`)
   - `m=[2,2,31,2,31]` (`(1,-1,-1)`): `|W0|=15, |W4|=298, |F2∩F4|=1`, `|F0∩N(F3)|=2/2`
   - `m=[1,1,32,1,32]`: `|W0|=9, |W4|=316, |F2∩F4|=4`, `|F0∩N(F3)|=1/1`
   - `m=[2,2,31,2,31]` (`(1,1,1)`): `|W0|=18, |W4|=289, |F2∩F4|=6`, `|F0∩N(F3)|=2/2`
2. **Broken `greedy_col_ub`:** Chunk 11 used `av.andnot(N_closed3[v])` (chromatic number $\chi$, **not** an upper bound on $\alpha$) instead of `clq = clq & N_closed3[v]` with `clq.reset(v)` (clique cover $\bar\chi \ge \alpha$).

### Exact Connected Tight-Swap Counts & `a=4..7` Scan Across All `1,016` Orbits
Using `c5_unconstrained_full.cpp` (exact `headroom=0` `Δt=0` completion, **zero truncation**, **do NOT stop at `ssz==tsz`** so one-way-connected tight swaps are included):
- **Connected tight swaps:** `s1 = 4,689` *(exact match to Chunk 11)*, `s2 = 5,544` *(exact match to Chunk 11)*, **`s3 = 8,370`**, **`s4 = 13,603`**, **`s5 = 24,180`**, **`s6 = 43,007`**, **`s7 = 75,131`**.
- **Self-test of `c5_hunt_a4567.cpp`:** `m=[3,3,30,3,30] → PASS (|I|=69, f0_tested=1, 0.015 s)`, `m=[2,2,31,2,31] → PASS (|I|=68, f0_tested=1, 0.004 s)`, `m=[1,1,32,1,32] → PASS (|I|=67, f0_tested=1, 0.010 s)`.

| `a` | Profile `[a,a,33-a,a,33-a]` | Exact Total Tight Swaps | Exact `W0+PM+α(W0)≥a` | `%` Pass | Enum Time | Nodes | `c5_hunt_a4567` Hits |
|---:|---|---:|---:|---:|---:|---:|---:|
| `4` | `[4,4,29,4,29]` | `33,293` | `19,153` | `57.5%` | `0.661 s` | `3.25M` | `0` (`125.8 s`) |
| `5` | `[5,5,28,5,28]` | `51,432` | `21,153` | `41.1%` | `4.244 s` | `19.71M` | `0` (`128.8 s`) |
| `6` | `[6,6,27,6,27]` | `79,585` | `21,840` | `27.4%` | `26.060 s` | `129.41M` | `0` (`144.2 s`) |
| `7` | `[7,7,26,7,26]` | `123,989` | `20,773` | `16.8%` | `220.313 s` | `893.25M` | `0` (`124.9 s`) |

*(Honesty note: the `(F_1, F_2, F_3)` enumeration and `W0 + PM + α(W0) ≥ a` filter are 100% exact across all `1,016` orbits; the `F_4` completion check uses heuristic SA (`max_f0=4, ls_restarts=4, ls_steps=2500`) after passing `3/3` Chunk 6 PCs at `f0_tested=1`. Thus `a=4..7` and `[9,9,24,9,24]` (`h_D = 34.704509 > 34.609029`) remain **`OPEN_NO_WITNESS_FOUND`**.)*

---

## 2. Goal B — Skewed $C_7^4 \boxtimes \overline{C_7}$ (`16,807` Vertices)

### Two Exact Theorems
1. **Exact Overlap Theorem (`PROVED`):** For any IS $I \subset C_7^4 \boxtimes \overline{C_7}$ with $c := |F_5 \cap F_6|$, both $\{0,2,4\}$ (adjacent to at least one of $5,6$, so $F_0\sqcup F_2\sqcup F_4\sqcup (F_5\cap F_6)$ is a $C_7^4$-IS!) and $\{1,3,5\}, \{1,3,6\}$ yield:
   $$m_0 + m_2 + m_4 + c \le \alpha(C_7^4) \le 115, \quad m_1 + m_3 + m_5 \le 115, \quad m_1 + m_3 + m_6 \le 115.$$
   - **Corollary 1:** If $F_5 = F_6$, then $|I| \le 2\alpha(C_7^4) \le 230 < 236$ (and $\le 216$ for $K_{108}$ — directly explaining why all `F_5=F_6=A ⊂ d4_M108` runs stopped at exact `|I| = 216`).
   - **Corollary 2:** `[20x5, 68x2]` (`|I|=236`) requires $c \le 55$ ($c \le 48$ if $\alpha(C_7^4) = 108$).
2. **Exact Analytical Slope Along `[a×5, b×2]` (`CLARABEL` verified to `< 1e-5`):**
   $$h_D([a,a,a,a,a,b,b]) = b + \left(\frac{1}{r_0} - 1\right) a = b + 2.2588407547\, a \qquad (b \ge a).$$
   In particular, **`[19x5, 70x2]` (`|I| = 235`, `K_3 = 108`)** already beats `F1c` (`h_D = 112.917975`, `lhs = 1.001176`), one vertex below `[20x5, 68x2]` (`h_D = 113.176815`, `lhs = 1.003471`).

### Top New Verified Witnesses (`57/57` Verified `0` Edges, `32` Unique `D_7`-Canonical Profiles `CLARABEL` Certified)

| Source / Tag | `\|I\|` | Fiber Profile `m` | `h_D(m)` | `lhs_at_r0` | `max_r0` | Max `adj_ov` |
|---|---:|---|---:|---:|---:|---:|
| **`climb_230/climb_w1_hlb_h`** | `231` | **`[48,27,27,27,27,27,48]`** | **`108.988701`** | **`0.966338`** | **`0.310166`** | `6` |
| `push_236/ils_3041_h_h` | `231` | `[48,47,27,27,27,27,28]` | `108.983814` | `0.966294` | `0.310166` | `13` |
| `climb_230/climb_w1_size_h` | `231` | `[30,27,28,28,42,44,32]` | `108.852958` | `0.965134` | `0.310224` | `12` |
| **`climb_230/climb_w1_hlb_I`** | **`232`** | **`[41,30,30,30,30,30,41]`** | `108.765223` | `0.964356` | `0.310469` | `3` |
| `climb_230/fresh_pure_hlb_h` | `230` | `[50,50,26,26,26,26,26]` | `108.729860` | `0.964043` | `0.310365` | `14` |
| `climb_230/push_w1_b48_h` | **`232`** | `[32,31,31,31,30,38,39]` | `108.690392` | `0.963693` | `0.310502` | `3` |
| `climb_230/climb_w1_size_I` | **`232`** | `[31,30,30,31,39,39,32]` | `108.678646` | `0.963589` | `0.310515` | `2` |
| `climb_230/push_w1_b44_h` | **`232`** | `[33,32,32,31,30,36,38]` | `108.592489` | `0.962825` | `0.310582` | `1` |
| `distinct_f56/t30_48_free_best_h` | `230` | `[38,38,30,33,31,30,30]` | `108.108672` | `0.958535` | — | `3` |
| *(Chunk 11 prev best)* | `231` | `[33,33,33,33,33,33,33]` / `ystar_5fib` | `107.54` / `108.00` | `0.9535` / `0.9576` | `0.310202` | — |

**Structural discovery:** `[48,27,27,27,27,27,48]` has `coord 3` slice counts `[32,33,33,34,33,33,33]` and `near-Z_7` shift `(0,0,0,1,1)` matching `109/231` vertices — it breaks `Z_7` invariance by shifting vertices out of `F_1..F_5` into the non-edge pair `{0,6}` (`K_3 = 102`, still `6` below `108`). `[41,30,30,30,30,30,41]` breaks the trivial `33 × 7 = 231` ceiling (`|I| = 232`).

---

## 3. Goal C — Dynamic Product-Level Shrinking Soundness Test (`C_7 ⊠ K_1`, `C_7^2 ⊠ K_1`)

### Exact Anti-Blocking Polarity (Zero Sign Slips)
For a dual corner $D(G) \subseteq \operatorname{TH}(\overline{G}) \subseteq \operatorname{STAB}^\circ(G)$ with $e_v \in D(G)$, we have $\operatorname{STAB}(G) \subseteq D(G)^\circ$, and the upper bound on $\alpha(G)$ is:
$$\phi_D(G) := \max_{x \in D(G)^\circ} \mathbf{1}^\top x = \min\{t \ge 0 : \exists y \in D(G),\ t y \ge \mathbf{1}\}.$$
Verified with `CLARABEL` (`script.py`):
- `C_5`: `alpha=2, vt=2.236068, h_TH(1)=2.236068, phi_TH=2.236068, phi_cap=2.236068`
- `C_7`: `alpha=3, vt=3.317667, h_TH(1)=2.109916, phi_TH=3.317667, phi_cap=3.317667`
- `Cbar_7`: `alpha=2, vt=2.109916, h_TH(1)=3.317667, phi_TH=2.109916, phi_cap=2.148003 (= 7 r_0 > vt > 2)`

### `D_dyn(K_1)` at `k = 1` and `k = 2` (`K_1 = Cbar_9 ⊠ C_9`, `81` verts, `α = Θ = ϑ = 9`)
Define $D_{\mathrm{dyn}}(K_1) := \operatorname{TH}(\overline{K_1}) \cap \{y \ge 0 : r_0\, m(I)^\top y \le 1\ \forall I \in \operatorname{IS}(C_7 \boxtimes K_1)\}$.
1. **`e_v` and `u = (1/9)1_81` survive (`k = 1`):** `th_gauge(u) = 1.0000000042` (`optimal`). Since $\alpha(C_7 \boxtimes K_1) = 27$ exact (Chunk 11 Thm B1), $r_0 m(I)^\top u \le 3 r_0 = 0.920573 < 1$ for every $I \in \operatorname{IS}(C_7 \boxtimes K_1)$, and likewise $r_0 m(I)^\top e_v \le 3 r_0 < 1$.
2. **`h_{D_dyn(K_1)}(1_81) = φ_{D_dyn(K_1)}(K_1) = 9.0` EXACT:** $u \in D_{\mathrm{dyn}}(K_1) \subseteq \operatorname{TH}(\overline{K_1})$ forces $9 \le h_{D_{\mathrm{dyn}}(K_1)}(\mathbf{1}_{81}) \le \vartheta(\overline{K_1}) = 9$ and $9 = \alpha(K_1) \le \phi_{D_{\mathrm{dyn}}(K_1)}(K_1) \le 9$. Confirmed numerically by `CLARABEL` (`[I7_emb, I8, I27]` cuts): `h(1_81) = 9.00000003`, `min_eig = -8.3e-10`, `optimal`.
3. **Induced `Cbar_7` restriction & `y_t` cutoff:** On `emb = [0,9,18,27,36,46,80]`, every $y \in D_{\mathrm{dyn}}(K_1)$ restricts into $D(\overline{C_7}) = \operatorname{TH}(C_7) \cap \{\mathbf{1}_7^\top z \le 1/r_0\}$; zero-padded `z_cb7 = y_emb / (r_0 vt_7)` survives (`sum = 3.258841 = 1/r_0`, `gauge = 0.982269`, `r_0 m(I_8)^T z_cb7 = 1.000000`); Chunk 11's `y_t` is **cleanly cut off** (`r_0 m(I_8)^T y_t = 1.005441 > 1` at `r_0 = 0.306858`).
4. **Critical `k = 2` test (`C_7^2 ⊠ H_1` & `C_7^2 ⊠ K_1`):**
   - $u = \frac{1}{9}\mathbf{1}_{81}$ gets kicked out of $D_{\mathrm{dyn}}^{(2)}(K_1)$ **iff** $\alpha(C_7^2 \boxtimes K_1) > 9 / r_0^2 = 95.5804$ (i.e., **$\ge 96$**; $\vartheta = 99.062$, trivial LB $= 90$, margin at $90$ is $10 r_0^2 = 0.941616 < 1$).
   - By the Hamiltonian `C_9` cycle bound in $K_1$, $\alpha(C_7^2 \boxtimes K_1) \le 4.5 \cdot \alpha(C_7^2 \boxtimes H_1)$.
   - Exact `4`-clique bound on $H_1 = \overline{C_9}$ gives `4 * sum(m) ≤ 90 ⇒ α(C_7^2 ⊠ H_1) ≤ 22` (`≤ 94` if $\alpha = 21$, `≤ 99` if $\alpha = 22$).
   - Verified C++ `21`-IS of $C_7^2 \boxtimes H_1$ (`0` edges, `m = [3,2,1,1,3,3,2,3,3]`, `h_TH(C_9) = 10.270798`, `r_0^2 h = 0.967115 < 1`). C++ LS on $C_7^2 \boxtimes K_1$ reached `88` (`0` edges verified; trivial product LB $= 90$).
   - `K_1 ⊠ Cbar_7` has **exact** $\alpha = 18$ ($18 = 9\cdot 2 \le \alpha \le \vartheta = 18.989 < 19$).
- **Verdict:** Dynamic product-level shrinking of `F1c` remains **completely consistent** at `k = 1` (proved exact!) and unrefuted at `k = 2`. Closing $\alpha(C_7^2 \boxtimes H_1) \in \{21, 22\}$ (and $\alpha(C_7^2 \boxtimes K_1)$ vs `96`) is the single sharpest next test on $K_1$.
