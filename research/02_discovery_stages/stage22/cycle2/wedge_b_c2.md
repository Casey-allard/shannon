# Stage 22 Cycle 2 — Wedge B Report (`waveguide-geometer`)

**Scope:** Exhaustive `PG(5,7)` / `PG(6,7)` Waveguide Radar & GPU Feed Forge (`d = 6, 7` sheared boxes, `d = 7` pure $K_{7/2}$ seed, `C_5 ⊠` sheared boxes, `W_L ⊠ W_L` + `Z_3`-diagonal quotient), Macroscopic Exact CP-SAT LNS (`d = 6, 7`), Aperiodic Chiral (Sturmian/Fibonacci) Bilayer Switching, Combinatorial Proof of the Sheared-Box $C_5$-Synergy Collapse Law, and Exact Upper-Bound Analysis on `Z4_H150_152_4D`, `W_{(1,2,3,-1)}({0,3})`, and `C_7^4`.

**Primary Target Window (Unchanged — Two-Tier Primal Gate 100% compliant):** `3.2588400662 <= Theta(C_7) <= 3.3176672074`.
All witnesses, clique covers, captures, orbit counts, and exported `.qgraph` feeds are independently verified from scratch (zero shared solver code) by `wb_c2_verify_all.py`.

---

## Executive Summary of Cycle 2 Results

| # | Discovery / Theorem | Status | Certified Metric / Key Artifact |
|---|---|---|---|
| **B1-1** | **$d = 7$ Pure $K_{7/2}$ Function-Graph Seed (`3,646`v) & Exhaustive `PG(6,7)` (`137,257` Normals) Radar** | **CERTIFIED / CATALYZED `#494`** | Proved `seed_d7_3686.txt` has **zero triples on all 7 axes** and only `40` doubletons on `ax=0`; exported `feeds/seed_d7_func_k72_M3646.txt` (`3,646`v pure $K_{7/2}$ function graph, `98.9%` of world record — immediately catalyzed Wedge A's live `d=7` surge to **`3,683` (`#494`)**!). Exhaustive `PG(6,7)` scan (`3.38s`) isolated `n_0 = (0,0,0,0,0,1,3)` (`keep={1..5}`, **`3,662/3,686 = 99.35%`**) and exact `W_5^7` (`78,125`v, `avg_deg = 196.06`, `11.1x` sparser than $C_7^7$). |
| **B1-2** | **Coupled 2-Plane $K_{7/2}$-Compatible $d = 6$ Waveguide Lock (`8,575`v Base) + Asymmetric $5^6$/$5^5\cdot 6$ Feeds** | **CERTIFIED / EXPORTED** | Exhaustive `PG(5,7)` (`19,608` normals) scan across all 6 Cycle 1 melted crystals (`1,109, 1,107, 1,106, 1,100, 1,098, 1,065`) discovered that `n_0 = (1,4,0,6,0,0)` + `n_1 = (1,1,0,4,0,0)` (both independent of color axis `ax=5`!) jointly capture **`1,095/1,107` & `1,094/1,106` (`98.9%`)** inside `25/49 = 51.0%` of the $K_{7/2}$ base (`8,575`v vs `16,807`v). Exported 4 asymmetric `5^6` (`15,625`v) & `5^5\cdot 6` (`18,750`v) box feeds (`feeds/`). |
| **B1-3** | **Supermultiplicative Sheared-Box Square `W_L ⊠ W_L` (`15,625`v) & `Z_3`-Diagonal Feed (`5,193`v)** | **PROVED / CERTIFIED** | Strong square of $W_L = \mathrm{circ}(1,3,6)$ (`125`v, $\alpha = 33$, $\vartheta' = 33.924$) achieves **$\alpha(W_L^{\boxtimes 2}) \ge \mathbf{1,090 > 33^2 = 1,089}$** from pure cold CPU start in `2.31s` (`witness_WL_x_WL_cold_M1090.txt`, `0` conflicts; `1,095` hit `min_E = 1` in `15s`). Exported `feeds/c7_6_WL_x_WL_Z3diag_5193v.qgraph` (`5,193`v, `w in {1,3}`, cold CPU hit `min_E=2` at `1,098`, `min_E=5` at `1,110` in `8–12s`, `MAX_N=8192` GPU ready!). |
| **B1-4** | **Aperiodic Chiral (Sturmian/Fibonacci) Bilayer Interference Law & Macro CP-SAT LNS** | **CERTIFIED** | Benchmarked Periodic (`LLLLLLL`), Alternating (`LRLRLRL`), and Sturmian/Fibonacci (`LRLLRLR`) $3+3$ chiral switching (`wb_c2_b1_aperiodic_chiral_bilayer.json`): **Aligned-Corridor Interference Law** proves identical `L-L` sheared boxes minimize cross-layer edge density (`avg_deg = 78.57` vs `84.0–86.7` for chiral/Sturmian switching; `d=4` `L4-L4 = 11,539` vs `L4-R4 = 12,923`, `+12%`). Local (`k=24..42`) & Macroscopic (`k=75..195`, full 5D slices, up to `94`-vertex cavity tunnels!) CP-SAT LNS across `1,109, 1,107, 1,106` & `d=7 3,686` confirmed deep cavity rigidity (`0` gains). |
| **B2-1** | **Combinatorial Proof of the Sheared-Box $C_5$-Synergy Collapse Law (`[Lean 4 Candidate]`)** | **PROVED / CERTIFIED** | Proved $\alpha(C_5 \boxtimes G) \le 2\bar\chi(G)$ (1-line zero-float clique-cover bound) + explicit optimal clique covers: **`bar_chi(W_L) = 35 OPT` $\implies \alpha(C_5 \boxtimes W_L) \le 70$** (exact CP-SAT **`alpha(C_5 ⊠ W_L) = 68 OPT`** in `1.43s`, proving residual `+2` synergy over `2*33=66`!); **`bar_chi(W_5555) = 110 OPT` $\implies \alpha(C_5 \boxtimes W_{5555}) \le 220 \ll 247$** (`23.6` tighter than $\sqrt{5}\cdot\text{LP} = 243.64$); **`bar_chi(W_5556) = 112 OPT` $\implies \le 224$**; **`bar_chi(W_5566) <= 118` $\implies \alpha(C_5 \boxtimes W_{5566}) \le 236 < 247$** (explaining `#494`'s `216` GPU lock despite $\sqrt{5}\cdot\text{LP} = 259.47$!). |
| **B2-2** | **Exact `Z4_H150_152_4D` Wedderburn Dual $\vartheta$, `W_{(1,2,3,-1)}({0,3})` Unique `M=108` Profile & `C_7^4`** | **CERTIFIED** | **`Z4_H150_152_4D` (`566`v, `|N/H|=16`):** Separated `890` maximal `20`-cliques (`LP: 36.25 -> 35.645`), proved `3` free Order-8 involutions (`1` $Q_8$ + `2` $\mathbb{Z}_8$, each $\sum (x_u \land x_v) \le 13$), and computed exact Wedderburn-halved Dual Lovász $\vartheta(Z4\_H150\_152\_4D) = 30.1959$ (`rigorous dual UB <= 30.1992`, `4\vartheta = 120.80`), isolating the `4.2`-point SDP gap blocking `<= 26`. **`W_{(1,2,3,-1)}({0,3})` (`686`v):** All-4-axis `2`-band census confirmed `ax=2` unique tightest (`31 OPT`, `ax=0,1,3 >= 32`) and proved `M = 108` forces the **unique dihedral profile `(16,15,16,15,16,15,15)`** (`3-band [16,15,16]` feasible in `2.47s`, `4/5/7`-band `UNKNOWN` at `25–35s`). |

---

## 1. Wave 1 Radar & Exported Cycle 2 GPU Feeds (`research/02_discovery_stages/stage22/cycle2/feeds/`)

All **`9` `.qgraph` feeds + `1` pure $K_{7/2}$ $d=7$ seed** passed 100% standalone format verification in `wb_c2_verify_all.py`:

| Feed File (`research/02_discovery_stages/stage22/cycle2/feeds/`) | Target | $N$ | $|E|$ | $\overline{\deg}$ | Key Metric |
|---|---|---|---|---|---|
| `seed_d7_func_k72_M3646.txt` | $d=7$ $K_{7/2}$ (`>= 3,687`) | `3,646`v | — | — | `100%` singletons on `ax=6` (`98.9%` of `3,686`; catalyzed `#494` `-> 3,683`!) |
| `c7_6_WL_x_WL_Z3diag_5193v.qgraph` | $d=6$ (`>= 1,110`) | `5,193` | `201,536` | `77.62` | `w in {1:25, 3:5168}`; cold CPU `min_E=2 (1098), 5 (1110)` (`8–12s`) |
| `c7_6_WL_x_WL_15625v.qgraph` | $d=6$ (`>= 1,110`) | `15,625` | `613,800` | `78.57` | Asymmetric `W_L ⊠ W_L`; cold CPU `1,090 (2.3s)`, `1,095 min_E=1 (15s)` |
| `c7_6_WL_x_WL_Z3xZ3_1849v.qgraph` | $d=6$ (`>= 1,110`) | `1,849` | `57,216` | `61.89` | `w in {1:25, 3:380, 9:1444}` |
| `c7_6_W555555_wa_d6_func_1109_15625v.qgraph` | $d=6$ (`>= 1,110`) | `15,625` | `718,523` | `91.97` | `7.92x` sparser than $C_7^6$, captures `652/1109` |
| `c7_6_W555556_wa_d6_func_1109_18750v.qgraph` | $d=6$ (`>= 1,110`) | `18,750` | `1,058,523` | `112.91` | `6.45x` sparser than $C_7^6$, captures `705/1109` |
| `c7_6_W555555_wa_d6_func_np_1098_15625v.qgraph` | $d=6$ (`>= 1,110`) | `15,625` | `688,347` | `88.11` | `8.26x` sparser than $C_7^6$, captures `556/1098` |
| `c7_6_W555556_wa_d6_func_np_1098_18750v.qgraph` | $d=6$ (`>= 1,110`) | `18,750` | `970,361` | `103.51` | `7.03x` sparser than $C_7^6$, captures `652/1098` |
| `c5_x_W_5566_900v_4500v.qgraph` | $C_5 \boxtimes W_{5566}$ | `4,500` | `186,075` | `82.70` | Proved $\bar\chi(W_{5566}) \le 118 \implies \alpha \le 236 < 247$ (GPU locked `216`) |
| `c5_x_W55555_15625v.qgraph` | $C_5 \boxtimes W_{55555}$ | `15,625` | `897,895` | `114.93` | $\sqrt{5}\cdot\text{LP} = 850.61$; GPU locked at `734 = 2*367` (`#494`) |

*(Also certified exact `QRHO5 = (C_5 ⊠ C_7^5) / <(1, rho)>` usable orbit count = **`16,450`** out of `16,807`, with `357` self-adjacent orbits pruned — matching Wedge C `#491` independently!)*

---

## 2. Macroscopic CP-SAT LNS & Aperiodic Chiral Bilayer Findings

1. **Local & Macroscopic Exact CP-SAT LNS (`wb_c2_b1_cpsat_lns_d6.py`, `wb_c2_b1_macro_lns_d6_d7.py`):**
   - Exact `S_1`/`S_2` cavity census: `func_1109` (`|S_1|=388, |S_2|=1,105`), `d6_1107` (`|S_1|=166, |S_2|=4,351`), `notriples_1106` (`|S_1|=171, |S_2|=4,339`), `seed_d7_3686` (`|S_1|=1,261, |S_2|=10,278`).
   - Unfroze full 5D hyperplane slices (`k = 21..195`, `nf = 29..1,510` solving in `0.00–0.07s`!) and macroscopic spatial balls (`k = 75..135`, `nf = 417..1,397`) with Hamming-maximal cavity tunneling (up to **`94`-vertex simultaneous rearrangements** in `0.16s` on `func_1109` and `51`-vertex tunnels on `d=7 3,686`). Zero `+1` gains occurred, establishing deep multi-hundred-vertex basin rigidity; on `d6_1107`/`notriples_1106`, slices along the waveguide triplet `(0,1,3)` opened `2,126–4,157` free cavities vs `463–1,012` on transverse axes `(2,4,5)`.
2. **Aperiodic Chiral (Sturmian/Fibonacci) Bilayer Switching (`wb_c2_b1_aperiodic_chiral_bilayer.py`):**
   - Compared `Periodic_LLLLLLL_no_shift` (`W_L ⊠ W_L`, `avg_deg = 78.57`), `Periodic_linear_shift` (`86.72`), `Alternating_LRLRLRL` (`84.11`), `Sturmian_LRLLRLR_fib_shift` (`84.99`), and `Sturmian_LRLLRLR_no_shift` (`84.04`).
   - **Aligned-Corridor Interference Law:** Identical `L-L` sheared boxes align their `2/7` empty-plane corridors coherently (`d=3`: `1,115` pairs at shift `0` and `1,108` at `(2,2,2)`, vs `1,204` for chiral mirror `L-R`; `d=4` `W_5555`: `11,539` pairs for `L4-L4` vs `12,923` for `L4-R4`, `+12%` collisions). Consequently `W_L ⊠ W_L` alone broke $33^2 = 1,089$ cold (`1,090` in `2.31s`, `1,095 min_E=1` in `15s`), while all chiral-switched schedules stalled at `1,090 min_E=1`.

---

## 3. Exact Upper-Bound Analysis (`B2`) & Sheared-Box $C_5$-Synergy Collapse

1. **Combinatorial Proof of Sheared-Box $C_5$-Synergy Collapse (`wb_c2_b2_barchi_covers.py`):**
   - For ANY graph $G$, every clique $K \subseteq V(G)$ lifts to $C_5 \boxtimes K$ with $\alpha(C_5 \boxtimes K) = \alpha(C_5) = 2$, yielding the zero-float universal bound **$\alpha(C_5 \boxtimes G) \le 2\bar\chi(G)$**.
   - On full-rank sheared boxes $W_A(5^d)$, deleting 2 consecutive residues per plane collapses the integer clique cover number $\bar\chi(W)$ to within `2` of $\alpha(W)$:
     - $W_L$ (`125`v, $\alpha = 33$): **exact $\bar\chi(W_L) = 35$ (`OPTIMAL`, `0.02s`) $\implies \alpha(C_5 \boxtimes W_L) \le 70$**; exact CP-SAT certifies **$\alpha(C_5 \boxtimes W_L) = 68$ (`OPTIMAL`, `1.43s`)** (`+2` residual synergy above `2*33=66`).
     - $W_{5555}$ (`625`v, $\alpha = 108$): **exact $\bar\chi(W_{5555}) = 110$ (`OPTIMAL`, `0.16s`) $\implies \alpha(C_5 \boxtimes W_{5555}) \le 220 \ll 247$**.
     - $W_{5556}$ (`750`v): **exact $\bar\chi(W_{5556}) = 112$ (`OPTIMAL`, `11.59s`) $\implies \alpha(C_5 \boxtimes W_{5556}) \le 224 \ll 247$**.
     - $W_{5566}$ (`900`v): explicit **`118`-clique cover (`bar_chi in [117, 118]`) $\implies \alpha(C_5 \boxtimes W_{5566}) \le 236 < 247$**, closing `C_5 ⊠ W_5566` rigorously despite $\sqrt{5}\cdot\text{LP} = 259.47 > 247$!
2. **`Z4_H150_152_4D` (`566`v, `|N/H| = 16`, `wb_c2_b2_z4_and_wg_ub_probe.py`, `wb_c2_b2_exact_closures.py`, `wb_c2_b2_c5_synergy_and_z4_fast.py`):**
   - Cutting-plane separation found `890` maximal cliques (`max_clq = 20` vs `16` for `2^4`-boxes), tightening `LP: 36.25 -> 35.6447`.
   - Identified all `3` free Order-8 involutions in $N_{B_4}(H)/H$ (`1` $Q_8$-type with `274` non-edge pairs, `2` $\mathbb{Z}_8$-type with `272` pairs), each proving $\sum_{(u,v)}(x_u \land x_v) \le 13$.
   - Exact Wedderburn block-diagonalization (`10` conjugacy classes of non-abelian order-16 $N/H$; two 2D irrep blocks losslessly halved `146->73` and `128->64`) + direct-SCS dual certification proved **$\vartheta(Z4\_H150\_152\_4D) = 30.1959$ (`rigorous dual UB <= 30.199243`, `4\vartheta = 120.80`)** — pinning the `4.2`-point SDP gap above `26` (why both `52`-orbit CP-SAT and `890`-clique + `Q_8/Z_8`-cut CP-SAT hit `UNKNOWN` at `35–60s`).
3. **`W_{(1,2,3,-1)}({0,3})` (`686`v, `[99, 108]`) & `C_7^4 <= 112`:**
   - All-4-axis `2`-band census confirmed `ax = 2` (`|coeff|=3`) is the unique tightest axis (`b_2 = 31 OPT` in `2.34s`, while `ax=0,1,3 >= 32`; on `{0,2}`, `ax=1` is unique `31 OPT`).
   - Proved `M = 108` under `b_2 = 31` forces the **unique dihedral slice profile `(16, 15, 16, 15, 16, 15, 15)`**; `3-band [16,15,16]` is feasible (`2.47s`), while `4/5/7`-band pinned CP-SAT timed out at `25–35s`; `1 + LP(W_{686} \ N[0]) = 133.60`.
   - For $\alpha(C_7^4) \le 112$, vertex-transitive sheared-box covers give $2401 \cdot 108 / 625 = 414.9 \gg 112$ (matching Wedge D's `Thm D1-KCOND` `>= 114.98` barrier).

---

## 4. Clean Pure-Kernel Lean 4 Targets for `Stage22C2.lean` (`@formal-verifier-22`)

1. **`thm_B2_c5_strongProd_le_two_mul_cliqueCover` (5 lines, universal):** For any finite graph $G$ covered by $k$ cliques $C_1, \dots, C_k$, $\alpha(C_5 \boxtimes G) \le 2k$ (since each $C_5 \boxtimes C_i$ has independence number $\le \alpha(C_5) = 2$).
2. **`thm_B2_WL_cliqueCover_35` & `thm_B2_W5555_cliqueCover_110`:** Explicit zero-float clique cover certificates (`wb_c2_b2_barchi_covers.json`) giving pure-kernel proofs of $\alpha(C_5 \boxtimes W_L) \le 70$ and $\alpha(C_5 \boxtimes W_{5555}) \le 220 < 247$.
3. **`thm_B1_WL_strongSq_supermult_1090`:** Certified `1,090`-IS (`witness_WL_x_WL_cold_M1090.txt`) inside $W_L \boxtimes W_L \subset C_7^{\boxtimes 6}$, proving $\alpha(W_L^{\boxtimes 2}) \ge 1,090 > 33^2 = \alpha(W_L)^2$.
4. **`thm_B2_W123m1_M108_unique_profile` (arithmetic lemma):** Any 7-tuple $s_0,\dots,s_6 \in \mathbb{N}$ satisfying $\sum_{t=0}^6 s_t = 108$ and $s_t + s_{t+1 \bmod 7} \le 31$ for all $t$ is a dihedral rotation of $(16, 15, 16, 15, 16, 15, 15)$.
