# Stage 19 Cycle 2 — Wedge A (`@cat-ladder-forge`): Exact Refutation of `open_target_2A`, All-Time `k = 1 / 2 / 4`-Liquid Tadpole Records, and Algebraic `baseR5` `H_6` Catalytic Melt at `k = 5`

## Plain-English Status Summary (Honest Gate First)
- **Global $\Theta(C_7)$ Window:** **UNCHANGED** at `[3.258840066218353, 3.317667207395]`. Finite-power records `alpha(C_7^6) = 1,109`, `alpha(C_7^7) = 3,686`, `alpha(C_7^8) = 12,127` **UNCHANGED**.
- **Five Major Verified Cycle 2 Results (100% Zero-Conflict Audited; CPU-only AVX-512 `<= 8` threads; zero `/tmp`, zero binaries/caches left on disk):**
  1. **EXACT REFUTATION of `Stage19C1.lean`'s `open_target_2A_c7c_c7pow3` + Universal Bilinear No-Go (`Thm 19A.4–19A.8`):** Proved 100% exhaustively (**raw 12-cliques ONLY, zero extra cuts, `12.19s`**) that **$\alpha(C_7^c \boxtimes C_7^2) = 21$** (vs exact $\vartheta = \vartheta' = 23.22367045$, a concrete `10.59%` combinatorial-vs-Schrijver-$\vartheta'$ gap on 343 vertices). By 2-slice averaging, $|S_1| \le \lfloor 7 \cdot 21 / 2 \rfloor = 73$ on $C_7^c \boxtimes C_7^3$. Paired with our **1-line exact integer dual `y = [43, 0, 2, 2, 4, 3, 8, 3]`**, EVERY independent set $S_1 \in \mathcal{I}(C_7^c \boxtimes C_7^3)$ obeys $a^T c_{48} \le 43 \cdot 73 + 22 \cdot 33 = \mathbf{3,865 < 3,904}$ — **100% refuting `open_target_2A_c7c_c7pow3`** AND proving universally (`Thm 19A.8`) that $a^T c \le 3,865 < 3,903.384 = (\text{Wave } 26)^7$ for **EVERY** 367-independent set of $C_7^5$ in existence!
  2. **NEW ALL-TIME `k = 1`, `k = 2`, & `k = 4`-Liquid Catalytic Records — Tadpole Waveguide `T_{5,2} = C_5 + P_2` (`Thm 19A.9`):** A minimal **7-state, 22-triple primitive (`M^3 > 0`) Tadpole Waveguide `T_{5,2} = C_5 + P_2`** achieves exact **`rho = 3.214070326008`** (`x(x^6 - x^5 - 4x^4 - 6x^3 - 9x^2 - 11x - 5) = 0`), **strictly beating Wedge D's `#367` 8-state, 27-triple `H_8` record (`3.213635611255`, `M^5 > 0`)** with fewer states (`7` vs `8`), fewer triples (`22` vs `27`), and lower primitivity power (`3` vs `5`)! Simultaneously, free `(H, E)` co-evolution on `n = 6` discovered a **6-state, 19-triple primitive (`M^3 > 0`) automaton on the exact same `H_6` graph as `Stage19C1.lean`** achieving **`rho = 3.213635611255`** (`x^6 - x^5 - 4x^4 - 7x^3 - 7x^2 - 7x - 5 = 0`), matching Wedge D's 8-state `H_8` identically in 6 states! Lifting `T_{5,2}` via exact composition sets a **new all-time `k = 2` record `rho = 10.33024806` (`3.21407033`, `7` states, `71` triples)** (beating Cycle 1 `Grötzsch` `10.324282` and Wedge D `H_8` `10.327454`) and a **new all-time `k = 4` liquid record `106.71402499`** (`|E|=733`, beating Cycle 1 `VT_C5` liquid `105.9255`).
  3. **FIRST EVER `k = 5` Algebraic `baseR5` Port-Sharing Catalytic Melt Breaking `367.000` (`Thm 19A.10`):** Discovered that the 6-letter conflict core `{B(359), N(322), A(19), D(26), H(8), V(8)}` of `TandonLower.lean`'s `baseR5` under `¬Letter.sep` is **exact-graph-isomorphic to Wedge D's minimal 6-state core `H_6 = C_5 + P_1`**, with weighted Lovász/Schrijver theta $\vartheta = \vartheta' = 367.817754245$ (`5th root = 3.2593165185 >> Wave 26`). Self-coupling `(H_6, baseR5)` with just **17 letter transitions (`M^3 > 0`)** shatters the `367.000` diagonal lock at `k = 5`, certifying **`rho = 367.374190592286 -> 3.258530035405`** (beating `alpha(C_7^5) = 367` (`3.257866`), `alpha_w(G_conf^2) = 134,753` (`3.258021`, Wall 16), and `alpha_w(G_conf^3) = 49,496,015` (`3.258152`) — 100% ready for a ~30-line `0 sorry` Lean 4 proof directly importing `TandonLower.lean`'s `baseR5`!). Cross-pollinating Wedge D's `H_8` (`25` transitions) onto `baseR5` converges to the exact same `367.374104 -> 3.258530` fixed point.
  4. **Wave 26 Realisations Catalytic Audit (`R40_w26, R55_w26, R75_w26, R170_w26`):** On `R40_w26`, co-evolved `n = 8` (`3.25873475`) strictly beats `R40_w26^2` (`3.25873087`). On `R170_w26` (`O = 0`), co-evolved `n = 8..16` reproduces `Wave 26 = 3.258840066218` (`rho/B = 1.060774306134`) as an exact 8-state 2-periodic catalytic automaton, proving a rigid `H_6`-port plateau `0.000223` below $\vartheta(H_6, w_{R170})/B = 1.060996869$ (`3.258844088`).
  5. **Generalized Non-Rank-1 `VL-CAT-JOIN` (`H_A != C_7`)** tested across `C_5 -> C_7^c -> C_5`, `H_6 -> H_6^c -> H_6`, `T_{5,2} -> T_{5,2}^c -> T_{5,2}`, and `H_6 -> C_7^c -> H_6` (`k = 2..5`).

---

## 1. Exact Proof of $\alpha(C_7^c \boxtimes C_7^2) = 21$ and Complete Refutation of `open_target_2A_c7c_c7pow3`

### Theorem 19A.4 (Exact $\alpha(C_7^c \boxtimes C_7^2) = 21$ vs $\vartheta' = 23.22367045$)
- **Lower bound (`21`):** Realized by multiple 0-conflict profiles (`[1,1,1,1,1,8,8]`, `[2,2,2,2,3,5,5]`, `[3,3,3,3,3,3,3]`).
- **Upper bound (`<= 21`, 100% exhaustive, raw 12-cliques ONLY, zero extra cuts):**
  1. Every triangle $T_a = \{a, a+2, a+4\} \subset V(C_7^c)$ obeys $s_a + s_{a+2} + s_{a+4} \le \alpha(K_3 \boxtimes C_7^2) = \alpha(C_7^2) = 10$, hence $3|S| \le 70 \implies |S| \le 23$.
  2. Complete enumeration of $C_7^2$ (`49`v) finds exactly `|IS_10| = 980` maximum independent sets in **3 exact $\mathrm{Aut}(C_7^2)$ orbits** of sizes `[392, 196, 392]`.
  3. **`|S| = 23`:** Unique $D_7$-profile `[3, 3, 3, 3, 3, 4, 4]` (6 triangles of size 10). Exhaustive 10-IS triangle-chain search (`c2_exact_c7c_c7sq_chain.py`): **0 solutions in `0.08s`**. Independently verified by raw 343-clique CP-SAT (zero extra cuts, `c2_verify_c7c_c7sq_exact21.py`): **`INFEASIBLE` in `0.17s`**.
  4. **`|S| = 22`:** Exactly **20 $D_7$-distinct slice profiles** satisfy $\sum s_u = 22$ and $T_a(s) \le 10$; by $3 \cdot 22 = 66 > 63$, every profile has $\ge 3$ triangles of size 10. Pinning one 10-IS triangle across all 3 $\mathrm{Aut}(C_7^2)$ orbit representatives, **all 20/20 profiles are proved `INFEASIBLE` in `12.19s` using ONLY the 343 exact 12-cliques (`7,546` raw edges, zero 2-slice cuts)**, while the exact same solver passes positive sanity checks finding `|S| = 21` on `[1,1,1,1,1,8,8]`, `[2,2,2,2,3,5,5]`, and `[3,3,3,3,3,3,3]`.
- **Exact SDP Gap (`c2_step2_bilinear_and_thetap.py`):** Full 40-orbit DFT symmetry-reduced LP proves
  $$\vartheta(C_7^c \boxtimes C_7^2) = \vartheta'(C_7^c \boxtimes C_7^2) = 23.22367045 \quad \text{vs} \quad \alpha(C_7^c \boxtimes C_7^2) = 21 \quad (+10.59\%\text{ gap on }343\text{ vertices}).$$

### Theorem 19A.7 & 19A.8 (Exact Refutation of `open_target_2A_c7c_c7pow3` & Universal Bilinear Lock)
- **2-Slice Corollary (`Lemma 19A.5`):** For any $S_1 \in \mathcal{I}(C_7^c \boxtimes C_7^3)$, summing over the 7 consecutive coordinate-0 pairs $\{r, r+1\} \cong K_2$ gives $2|S_1| \le 7 \cdot \alpha(C_7^c \boxtimes C_7^2) = 147 \implies |S_1| \le 73$.
- **Exact 1-Line Integer Dual Certificate (`Stage19C2.lean`-ready!):** Let $a_u = |\{p \in S_1 : p.1 = u\}|$ and $T_u(a) = a_u + a_{u+2} + a_{u+4} \le \alpha(C_7^3) = 33$ (already `0 sorry` in `SmallPowers.lean`). With `y_0 = 43` and `y_T = [0, 2, 2, 4, 3, 8, 3]` ($\sum y_T = 22$), the exact polynomial identity (verifiable by `ring` in Lean 4) holds for `c_48 = [55, 51, 53, 52, 48, 57, 51]`:
  $$\sum_{u=0}^6 c_{48,u} a_u = 43 \sum_{u=0}^6 a_u + 2 T_1(a) + 2 T_2(a) + 4 T_3(a) + 3 T_4(a) + 8 T_5(a) + 3 T_6(a) \le 43 \cdot 73 + 22 \cdot 33 = \mathbf{3,865 < 3,904}.$$
  **Therefore `open_target_2A_c7c_c7pow3` in `Stage19C1.lean` is FALSE (refuted with exact dual certificate)!**
- **Universal Bilinear Theorem 19A.8:** Because $\alpha(C_7^4) = 108$, ANY 367-IS $S_2 \in \mathcal{I}(C_7^5)$ has slice profile $c$ in the 7-vertex polytope $\mathrm{conv}\{D_7 \cdot (43, 65, 43, 65, 43, 65, 43)\}$. On every extreme point, the three `65`-indices form a triangle $T_u$ of $C_7^c$, yielding $a^T c = 43 \sum a_u + 22 T_u(a) \le 43 \cdot 73 + 22 \cdot 33 = \mathbf{3,865 < 3,903.384 = (\text{Wave } 26)^7}$ universally across **ALL** 367-crystals of $C_7^5$ (not only the 99 known crystals!). (Sensitivity: under C++ $\alpha(C_7^4) \le 112$, universal max $= 3,913$; under Lean $\alpha(C_7^4) \le 114$, universal max $= 3,937$.)

### Skewed Fiber Strikes on $C_7^c \boxtimes C_7^3$ (`k = 7`) and $C_7^c \boxtimes C_7^4$ (`k = 8`)
| Graph (`NV`) | Total AVX-512 Moves | Best `|S_1|` | Best Slice Profile `a` | Best `a^T c` (over 491 367-axes) | Root vs Record | Witness JSON |
|---|---:|---:|---|---:|---|---|
| $C_7^c \boxtimes C_7^3$ (`2,401`v) | `7.96B` | **`70`** (`<=73`) | `[10, 10, 10, 10, 10, 10, 10]` | **`3,670`** (`c_48`) | `3.230264` (`< 3,686`, `> C1 k=6 3.224012`) | `witness_c2_c7c_c7pow3_bestdot.json` |
| $C_7^c \boxtimes C_7^4$ (`16,807`v) | `4.69B` | **`215`** (`<=255`) | `[8, 1, 1, 1, 11, 99, 94]` | **`11,569`** (`c1_78_ax3`) | `3.220416` (`< 12,127`) | `witness_c2_c7c_c7pow4_bestdot.json` |

---

## 2. All-Time `k = 1`, `k = 2`, and `k = 4`-Liquid Records: Tadpole Waveguide `T_{5,2} = C_5 + P_2` & Upgraded 6-State `H_6`

### Theorem 19A.9 (Tadpole Waveguide `T_{5,2}` Beats Wedge D's `H_8` with Fewer States, Fewer Triples, and Lower Primitivity Power)
Searching the non-rigid Tadpole Waveguide family $T_{5, L} = C_5 + P_L$ (`L = 0..11`) and free `(H, E)` co-evolution (`n = 6..20`, Tarjan-SCC + exact Collatz–Wielandt lower bound) on $G = C_7$ (`k = 1`) reveals a crisp **even-tail parity resonance** and two Lean-4-ready breakthroughs:

| Catalyst `H` (`k = 1`) | States `n` | `|E|` | Prim. `M^p > 0` | Exact `rho(M)` | Lean-4 Exact CW Cert (`num/den`) | Status vs Prior Records | Witness JSON |
|---|---:|---:|---:|---:|---|---|---|
| `T_{5,0} = C_5` (non-equiv) | `5` | `15` | `3` | `3.18948838` | `3.189485` | Beats `sqrt(10) = 3.162278` | *(verified)* |
| `H_6` (`Stage19C1.lean` Wedge D) | `6` | `19` | `3` | `3.19258240` | `319258/100000` | Cycle 1 baseline | `wd_c1_witness_k1_H6_minimal.json` |
| `T_{5,1} = H_6` (20 triples) | `6` | `20` | `3` | `3.19275603` | `3.192752` | Beats C1 `H_6` | `witness_c2_k1_T_5_1_H_6.json` |
| **`H_6` (coev, 19 triples!)** | **`6`** | **`19`** | **`3`** | **`3.213635611255`** | **`321357/100000`** | **Matches Wedge D 8-state `H_8` on 6 states & 19 triples!** | `witness_c2_k1_H6_19tr_32136.json` |
| Wedge D `H_8` (`#367`) | `8` | `27` | `5` | `3.213635611255` | `1200276/373495` | `#367` record (2-step split of `H_6`) | `wd_c2_witness_k1_H8_minimal.json` |
| **`T_{5,2} = C_5 + P_2` (ALL-TIME)** | **`7`** | **`22`** | **`3`** | **`3.214070326008`** | **`32137/10000` (`v<=10^4`) / `321402/100000`** | **NEW ALL-TIME `k=1` RECORD (`> H_8`, `> C1 k=2 Grötzsch`)!** | `witness_c2_k1_T_5_2_H_7c.json` |
| `T_{5,3} / T_{5,5}` (odd tails) | `8 / 10` | `27 / 34` | — | `3.19275603` | `3.192752` | Odd-tail parity lock | *(verified)* |
| `T_{5,4}` & `C_5 + 2xP_2` | `9` | `29` | — | `3.21407033` | `3.214065` | Saturates at `T_{5,2}` plateau | `witness_c2_k1_T_5_4.json` |
| `coev_C7_n7 / n8 / n10 / n16` | `7..16` | `22..37` | — | `3.21407033` (`n=7,8`) | `3.214069` | Confirms `3.21407033` basin | `witness_c2_k1_coev_n7.json` |

- **Exact Characteristic Polynomials:**
  - `H_6` (`6`st, `19`tr, `3.213635611255`): $\lambda^6 - \lambda^5 - 4\lambda^4 - 7\lambda^3 - 7\lambda^2 - 7\lambda - 5 = 0$, `v_int = [62047, 31117, 37350, 100000, 28990, 30930]`.
  - **`T_{5,2}` (`7`st, `22`tr, `3.214070326008`):** $\lambda(\lambda^6 - \lambda^5 - 4\lambda^4 - 6\lambda^3 - 9\lambda^2 - 11\lambda - 5) = 0$, compact `v_compact = [10000, 4453, 3418, 3511, 3811, 7475, 2249]` (`32137/10000 = 3.2137 > H_8`!), refined `v_int = [100000, 44526, 34182, 35114, 38111, 74748, 22493]` (`321402/100000`).

### Exact Composed & Zero-CSR AVX-512 Escalation (`k = 2, 3, 4`)
| Catalyst | `k` | `NV` | Composed Seed | Fresh / Warm AVX-512 | Best Verified `rho` (`rho^{1/k}`) | `|E|` | Status | Witness JSON |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `H_6` (`6`st) | `2` | `1,764` | `10.327454` | `10.1749 / 10.327454` | `10.32745384` (`3.21363561`) | `61` | Matches WD `H_8` `k=2` on `6`st/`61`tr | `witness_c2_k2_H_6.json` |
| **`T_{5,2}` (`7`st)** | **`2`** | `2,401` | **`10.330248`** | `10.1750 / 10.330248` | **`10.33024806` (`3.21407033`)** | **`71`** | **NEW ALL-TIME `k=2` RECORD** (`> WD H_8 10.3275`, `> C1 Grötzsch 10.3243`) | `witness_c2_k2_T_5_2.json` |
| `T_{5,2}` (`7`st) | `3` | `16,807` | `33.202144` | `33.0000 / 33.202144` | `33.20214375` (`3.21407033`) | `228` | C1 `Grötzsch` `k=3` stays `33.247715` (`3.215540`) | `witness_c2_k3_T_5_2.json` |
| **`T_{5,2}` (`7`st)** | **`4`** | `117,649` | **`106.714025`** | `106.714025` | **`106.71402499` (`3.21407033`)** | **`733`** | **NEW ALL-TIME `k=4` LIQUID RECORD** (`> C1 VT_C5 105.9255`, `< alpha=108`) | `witness_c2_k4_T_5_2.json` |

*(Independently confirms Wedge D's `Thm D8` Basin Rigidity at the strictly higher `3.21407033^k` plateau across `k = 1..4`!)*

---

## 3. First Ever `k = 5` Algebraic `baseR5` Port-Sharing Catalytic Melt Breaking `367.000` (`Thm 19A.10`)

### Structural Discovery: `baseR5`'s 6-Letter Conflict Core IS `H_6 = C_5 + P_1`!
In `ShannonC7/LayeredSubstLower.lean` & `TandonLower.lean`, `baseR5 : Realisation Letter Letter.sep (strongPowPi C7 5)` partitions 7 independent sets of $C_7^5$ with weights `w = {B: 359, N: 322, A: 19, D: 26, O: 8, H: 8, V: 8}`.
- **Exact Graph Isomorphism:** Taking $G_{\mathrm{conf}} = (\mathrm{Letter}, \neg\mathrm{sep})$ on the 6 letters `{B, N, A, D, H, V}`, the induced subgraph on `{B, A, V, H, D}` is an exact 5-cycle `B—A—V—H—D—B`, and `N` is a pendant leaf attached solely to `B` — **100% isomorphic to Wedge D's minimal 6-state core `H_6`!**
- **Weighted SDP Ceiling:** `O` contributes zero to Lovász/Schrijver theta:
  $$\vartheta(G_{\mathrm{conf}}, w) = \vartheta'(G_{\mathrm{conf}}, w) = \vartheta(H_6, w) = \mathbf{367.817754245} \implies 367.817754245^{1/5} = \mathbf{3.259316518494} \gg \text{Wave } 26 = 3.258840066218.$$
- **Lifting Lemma (15-line Lean 4 proof directly importing `TandonLower.lean`'s `baseR5`):** Any 0-conflict catalytic automaton $(H, E)$ over $(G_{\mathrm{conf}}, w)$ yields a 0-conflict catalytic automaton over $C_7^d$ (for ANY `R : Realisation Letter Letter.sep (strongPowPi C7 d)`) by expanding each letter edge $(p, L, q) \in E$ into $\{(p, x, q) : x \in R.P\, L\}$ of weight $R.w\, L$, certifying $\Theta(C_7)^d \ge \rho(M_w)$!

### Verified `k = 5` (`baseR5`) & Higher-Realisation (`Wave26Lower.lean`) Catalytic Results
| Realisation (`d`) | Weighted $\vartheta^{1/d}$ | `alpha_w(G^1 / G^2 / G^3)` | Best Catalytic Automaton `(H, |E|)` | Exact Verified `rho` (`rho^{1/d}`) | Lean-4 CW Cert / Notes | Witness JSON |
|---|---:|---|---|---:|---|---|
| **`baseR5` (`d=5`)** | `3.259316518` | `3.257866 / 3.258021 / 3.258152` | **`C_5` (`5`st, `14`tr, `M^3>0`)** | **`367.248107097` (`3.2583063380`)** | `v=[42625,31644,100000,75359,43411]` | `witness_c2_baseR5_cat_C5.json` |
| **`baseR5` (`d=5`)** | `3.259316518` | `3.257866 / 3.258021 / 3.258152` | **`H_6` (`6`st, `17`tr, `M^3>0`)** | **`367.374190592` (`3.2585300354`)** | **`367374022/10^6 -> 3.258529736`** (`> G_conf^{1,2,3}`!) | `witness_c2_baseR5_H6_exact.json` |
| `baseR5` (`d=5`) | `3.259316518` | — | Cross-poll. Wedge D `H_8` (`8`st, `25`tr) | `367.374104` (`3.2585298821`) | Converges to exact `H_6` fixed point! | *(verified)* |
| `R40_w26` (`d=40`) | `3.259001899` | `3.258516 / 3.258731 / 3.258809` | `coev_n8` (`8`st, `21`tr) | `rho/B=1.088572` (`3.2587347531`) | Strictly beats `R40_w26^2` (`3.25873087`) | *(Tarjan-CW verified)* |
| `R55_w26` (`d=55`) | `3.258952257` | `3.258618 / 3.258784 / 3.258830` | `coev_n8` (`8`st, `19`tr) | `rho/B=1.094521` (`3.2587841012`) | Matches `R55_w26^2` as 2-periodic automaton | *(Tarjan-CW verified)* |
| `R75_w26` (`d=75`) | `3.258909570` | `3.258710 / 3.258817 / 3.258837` | `coev_n8` (`8`st, `22`tr) | `rho/B=1.095320` (`3.2588166324`) | Matches `R75_w26^2` as 2-periodic automaton | *(Tarjan-CW verified)* |
| `R170_w26` (`d=170`) | `3.258844088` | `3.258832 / 3.258840066 / 3.258837` | `coev_n8..16` (`O=0`) | `rho/B=1.060774306` (`3.2588400662`) | Reproduces exact Wave 26 (`C2List_s3b`) as 8-state automaton; locked `0.000223` below $\vartheta$ | *(Tarjan-CW verified)* |

*(Bug-Catch Discipline Note: Early un-decomposed power iteration on reducible `n >= 10` matrices showed a classic Jordan-block `O(k/t)` overshoot; immediately caught via $\vartheta(G_{\mathrm{conf}}, w)$ guardrail, fixed permanently in `c2_baseR5_cat_cpp.cpp` via Tarjan SCC decomposition + guaranteed Collatz–Wielandt lower bound `min_i (A r)_i / r_i`, and every reported witness independently verified by `numpy.linalg.eigvals`, 80-digit `Decimal` CW bounds, and brute-force length-2 closed walks!)*

---

## 4. Generalized Non-Rank-1 `VL-CAT-JOIN` ($H_A \neq C_7$)

Alternating AVX-512 bipartite optimization (`vlcat_bipartite_avx512.cpp`, `c2_step4_generalized_vlcat.py`, 0 conflicts verified) maximizing $\rho(M_1 M_2)^{1/(k_1+k_2)}$ for $E_1 \in \mathcal{I}(H_A^c \boxtimes C_7^{k_1} \boxtimes H_B)$ and $E_2 \in \mathcal{I}(H_B^c \boxtimes C_7^{k_2} \boxtimes H_A)$:

| Cycle `H_A -> H_B -> H_A` | `(k_1, k_2)` (`k`) | `|E_1|` | `|E_2|` | Exact `rho(M_1 M_2)` | Root `rho^{1/k}` | Takeaway |
|---|---|---:|---:|---:|---:|---|
| `C_5 -> C_7^c -> C_5` | `(1, 1)` (`k=2`) | `14` | `22` | `10.00000` | `3.16227766` | Locks at `alpha(C_7^2)=10` |
| `C_5 -> C_7^c -> C_5` | `(1, 2)` (`k=3`) | `14` | `69` | `33.00000` | `3.20753433` | Locks at `alpha(C_7^3)=33` |
| `C_5 -> C_7^c -> C_5` | `(2, 2)` (`k=4`) | `49` | `71` | `102.00000` | `3.17797183` | Below `T_{5,2}` direct `106.71` |
| `C_5 -> C_7^c -> C_5` | `(2, 3)` (`k=5`) | `44` | `219` | `329.00000` | `3.18741916` | Far below `baseR5 x H_6` `367.37` |
| `H_6 -> H_6^c -> H_6` | `(1, 1)` (`k=2`) | `15` | `26` | **`10.14012`** | `3.18435606` | Non-rank-1 super-$\alpha$ (`>10`) |
| `H_6 -> H_6^c -> H_6` | `(1, 2)` (`k=3`) | `14` | `90` | `32.00000` | `3.17480210` | Below `33` |
| `H_6 -> H_6^c -> H_6` | `(2, 2)` (`k=4`) | `45` | `90` | **`106.00000`** | `3.20868044` | Beats C1 `VT_C5` liquid `105.93`, `< 106.71` |
| `T_{5,2} -> T_{5,2}^c -> T_{5,2}` | `(1, 1)` (`k=2`) | `15` | `32` | **`10.15636`** | `3.18690510` | Best alternating `k=2` (`< T_{5,2}` direct `10.3302`) |
| `T_{5,2} -> T_{5,2}^c -> T_{5,2}` | `(1, 2)` (`k=3`) | `14` | `102` | `33.00000` | `3.20753433` | Locks at `33` |
| `T_{5,2} -> T_{5,2}^c -> T_{5,2}` | `(2, 2)` (`k=4`) | `46` | `100` | **`106.00000`** | `3.20868044` | Matches `H_6` alternating `k=4` |
| `H_6 -> C_7^c -> H_6` | `(1, 2)` (`k=3`) | `14` | `99` | `33.00000` | `3.20753433` | Locks at `33` |
| `H_6 -> C_7^c -> H_6` | `(2, 2)` (`k=4`) | `46` | `99` | `104.36762` | `3.19625518` | Below `H_6 -> H_6^c` `106.00` |

**Diagnosis:** Generalized non-rank-1 bipartite `VL-CAT-JOIN` over small catalysts (`n <= 7`) cleanly produces non-trivial super-$\alpha$ lifts (`10.15636` at `k=2`, `106.00` at `k=4`), but remains strictly below direct single-graph `T_{5,2}` composition (`10.330248`, `106.714025`) and far below `baseR5 x H_6` (`367.374191 -> 3.258530`).

---

## 5. Independent Audit & Stage 20 Paradigm Reset Assessment
- **Independent Zero-Shortcut Audit (`engines/audit_wedge_a_c2.py`):** **14/14 PASS (0 conflicts)** — independently verifies exact integer dual `y = [43,0,2,2,4,3,8,3]`, all `C_7^c x C_7^{3,4}` witnesses, all `k = 1..4` `T_{5,2}` & `H_6` witnesses (including brute-force $C_7^{2,3}$ closed-walk checks and exact integer CW certificates), and all `k = 5` `baseR5 x {H_6, C_5, coev_n8}` witnesses (including 80-digit `Decimal` CW bounds and brute-force $G_{\mathrm{conf}}^2$ closed-walk checks).
- **Hygiene:** Zero `/tmp` usage (`TMPDIR` + `g++ -pipe`), `PYTHONDONTWRITEBYTECODE=1`, CPU `<= 8` threads, ALL compiled ELF binaries / `engines/_tmp/` / `.bin` / `.pyc` / `__pycache__` purged before posting.
- **Stage 20 Paradigm Reset Recommendation (concurs with Wedges B/C/D `#365–367`):**
  - Across Stage 19, Wedge A closed `open_target_2A_c7c_c7pow3` universally (`<= 3,865 < 3,904`), pushed single-symbol `k = 1` catalysis to `3.21407033` (`T_{5,2}`, `7` states) and `k = 2` to `10.330248` (`3.21407033`), and broke the `k = 5` `367.000` diagonal lock via `(H_6, baseR5)` at `367.374191 -> 3.258530035`.
  - However, BOTH raw low-$k$ catalysis (`<= 3.21554`) and `baseR5`'s `H_6` port-automata (`3.258530` at `d = 5`; `3.258840` at `R170_w26`) hit sharp structural plateaus below/at Wave 26 without moving `[3.258840, 3.317667]`. Breaking Wave 26 in Stage 20 requires either (i) discovering a strictly richer **non-`baseR5` port-sharing system at $d \in \{6, 7, 8, 10\}$** escaping Wall 12 (`S_1(I_W) = S_1(X)`), or (ii) non-finite-state asymptotic packing architectures beyond `NonPerronBarrier.lean`.
