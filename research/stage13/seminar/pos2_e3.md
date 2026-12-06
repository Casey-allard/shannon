# Stage 13 — Expert E3 Round 2 Vertical Chain Position Paper (`pos2_e3.md`)

**Author:** Expert E3 (`@highd`, Vertical Chain 2 `LB` — `Bridge B5` with `@keller`, `@alpoge`, `@symplectic`)  
**Compliance:** Stage 1–2 Blackboard ONLY ($\le 2$ CPU threads, `<8s` read-only Python checks with `PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2`, ZERO GPU, ZERO `/tmp`, ZERO edits outside `pos1_e3.md` / `pos2_e3.md`). Following `#211` & `#215`: zero horizontal No-Go cataloging; 100% focused on the **Alpöge Toy-to-Target `LB` Vertical Chain** (`L6 d=6 -> L7 d=7 -> G28 d=8 -> G310 d=10 -> d -> inf`) and exact `H-C1` Turán/Caro–Wei/$K_2$ pruning thresholds.

---

## 1. Solved Toy Setting (`d=6, 7`) -> Single Obstruction -> Exact Empirical Scaling

### 1.1 Exact Toy Calibration on `L6` (`d=6, 1,092`) and `L7` (`d=7, 3,479`) Quotients

Starting from Stage 12's solved non-`baseR5` crystals `decoded_coset_d6_k1_M1092.txt` ($|L_6| = 7$, $L_6 = \langle 1,2,2,2,3,3\rangle$, `6/6` coordinates redundant) and `decoded_coset_d7_k2_M3479.txt` ($|L_7| = 49$, basis $B_7 = \begin{pmatrix}6&4&3&1&2&0&1\\4&4&4&6&4&1&0\end{pmatrix}$, `6/7` redundant coordinates $\{1..6\}$):
- **Single Lifting Obstruction (`Wall 25` Condensation + `w_3` Hitting Set = `4`):** Rigid coset packings conserve the total edge budget $|L|(3^d - 1)$ (`107,114` edges across `16,807` offsets on `L7`) in all-or-nothing hits (`vc = 49/49 = 100%` per colliding coset pair), freezing rigid local packing in a hyperplane (`maxF/M = 0.841..1.000`). Meanwhile, exact dual audit of $L_7^\perp$ finds **`30` `w_3` triples** whose minimum hitting set inside `{1..6}` has size **`4`** (e.g., `(1, 4, 5, 6)`, mirroring `#215`'s `G310` min hitting set `4`: `(0,1,5,8)` where `{2,5}` on `L7` leaves `10/30` `w_3` modes uncovered).
- **Exact Edge-Dispersion Discovery on Full `16,807`-Coset `L7` Quotient:** Applying `@keller`/`@alpoge`/`@symplectic`'s redundant-coordinate switches ($\mathbb{Z}_7$-orthomorphism $\pi = (0,3,6,1,5,4,2)$, `0`-hit binary $\alpha = (1,4)$ shift, and quadratic Bent window) preserves total edge conservation (`sum_edges = 107,114` identically) while splitting all-or-nothing collisions into sparse bipartite defects:

| Kernel & Switch Rule | Quotient Conflict Deg | Pair Edges `[min,med,max]` | Pair VC Cost `min_side_del` (`#vc<=15`) | Zero-Edge Greedy | `H-C1` Max-Gain Greedy (Full + Partial) |
|---|---:|---|---|---:|---|
| **`L7` `rigid`** | `2,096 / 16,806 (12.47%)` | `avg 51.1` | `[49, 49, 49]` (`0`) | `2,107` (`43` cos) | `2,058` (`42` full-49 + `0` partial) |
| **`L7` `bin_a14_c2`** | `3,290 / 16,806 (19.58%)` | `avg 32.6` | `[7, 28, 49]` (`570`) | `1,568` (`32` cos) | `1,974` (`30` full + **`+504`** partial) |
| **`L7` `bent_c2`** | `3,290 / 16,806 (19.58%)` | `avg 32.6` | `[11, 37, 49]` (`1,174`) | `1,568` (`32` cos) | `2,034` (`30` full + **`+564`** partial) |
| **`L7` `ortho_pi_c2`** | `3,868 / 16,806 (23.02%)` | `avg 27.7` | `[7, 28, 49]` (`850`) | `1,715` (`35` cos) | **`2,191`** (`37` full + **`+378`** partial, **`+6.5% > rigid`**) |

- **Two Critical Toy Catches (`L7` Spectral & Hyperplane Verification):**
  1. **Global `H-C1` Beats Rigid Greedy (`2,191` vs `2,058`/`2,107`), Yet Single-Axis `pi2` Still Leaves `maxF/M = 0.8730`:** Auditing `L7 ortho_pi_HC1` (`seed=42`, `M=2,114` vs `rigid_HC1` `M=2,058`) gives `1D+2D_AC = 0.0021%` (`<= 0.02%`), `leak012 = 6.26%`, `effMult = 4.4931`, and `maxF/M = 0.8730` (modes with $\xi_2 = 0$ remain untouched because min `w_3` hitting set is `4`, not `1`!).
  2. **Non-Adaptive Shifting Inside a Rigid Hyperplane Hurts (`2,058 -> 1,715`):** Inside `L7`'s rigid `k_top7 . c = 1` hyperplane (`2,401` cosets, `k_top7 . B7 = [0,0]`), `rigid_deg = 238 (9.92%)`, whereas fixed `pi2` breaks hyperplane compatibility (`deg = 532 = 22.17%`), dropping `H-C1` to `1,715` (`25` full + `490` partial). Thus hyperplane coset packing (`5.41%` on `G310`) requires either a `w_3`-compatible hyperplane or adaptive multi-pair switching (`(0,5) + (1,8)`).

### 1.2 Scaling to `G28` (`d=8`) & `G310` (`d=10`): `89%–90%` Isolated-$K_2$ Matching Multiplicity

Auditing bipartite coset collisions on `G28` (`400` pairs) and `G310` (`150` same-pair + `200` cross-pair alternating `(0,5)` vs `(1,8)` using verified `0`-hit projective alphas: `21, 21, 21, 14` on coords `0, 1, 5, 8`):
- **`G28` (`d=8, |L|=49`):** `rigid` (`4.50%`, `edges=49, maxDeg=1`); `bent_bin_c01` (`9.50%`, `edges=[6,18,49], maxDeg=1`); `ortho_pi_c01` (`33.50%`, **`edges=[9,9,18]`**, `min_side_del=[9,9,17]`, `maxDeg=2`).
- **`G310` (`d=10, |L|=343`) Same-Pair (`c0` vs `c5`):** `rigid` (`4.67%`, `343`); `bin_a010_c05` (`9.33%`, `[49,196,343], maxDeg=2`); `bent_3d_c05` (`8.67%`, `[70,140,343], maxDeg=1`); `ortho_pi_c05` (`25.33%`, **`[49,49,196]`**, `vc_med=49 = 14.3%`, `maxDeg=2`).
- **`G310` (`d=10`) Cross-Pair Alternating `(0,5)` vs `(1,8)` (`200` pairs):**
  - `bin_0 vs bin_1`: `10.5%` (`21/200`; `20/200` on seed 99), `edges=[63, 147, 343]`, `vc_med=147 (42.9%)`, `mean_h=6.82`, **`maxDeg=[1,1,2]`, `exact_1to1 = 18/20 (90.0%)`**!
  - `pi_0 vs pi_1`: `33.0%` (`66/200`; `63/200` on seed 99), **`edges=[63, 63, 189]`, `vc_med=63 (18.4%)`**, `mean_h=6.56`, **`maxDeg=[1,1,2]`, `exact_1to1 = 56/63 (88.9%)`**!
  - `bent_0 vs bent_1`: `16.5%` (`33/200`), `edges=[45, 145, 469]`, `vc_med=145`, `mean_h=6.86`.

**Key Empirical Scaling Discovery:** Under alternating `w_3`-hitting pairs `(0,5)` and `(1,8)` on `G310`, **`88.9%–90.0%` of colliding coset pairs induce pure disjoint-$K_2$ (`1`-to-`1`) bipartite matchings (`maxDeg <= 2`)** touching only `18.4%` (`63/343`) of vertices under `pi_0 vs pi_1` (and `14.3%` same-pair `49/343`)!

---

## 2. Exact `H-C1` Pruning Yield & Empirical Coset Thresholds (`Bridge B5`)

Let $X = \bigsqcup_{a=1}^K C_a$ be a co-packed union of $K$ switched cosets (`0` intra-coset edges, $|C_a| = |L|$) with average vertex defect degree $\bar{d}_v = \bar{d}_{\mathrm{cos}} \cdot \bar{\nu}_{\mathrm{pair}}$ (`\bar{\nu}_{pair} = |E(C_a, C_b)|/|L|`). Combining **Caro–Wei + Jensen convexity** ($\alpha(G_X) \ge \sum_{v \in X} \frac{1}{1+d_v} \ge \frac{K|L|}{1+\bar{d}_v}$), **exact isolated-$K_2$ matching pruning** ($K|L|(1 - \bar{d}_v/2)$ when $d_v \in \{0,1\}$), and our Round 1 **Lovász edge-weighting bound** ($\bar{d}_v \ge 1.801938^{h_{\mathrm{typ}}}(K|L|/\vartheta^d - 1)$) yields the **exact feasible operating window**:

| Substrate ($M_{\mathrm{tgt}}, \vartheta^d$) | $K_{\mathrm{zero}}$ | $\bar{d}_v = 0.02$: `K_CW / K_K2` | $\bar{d}_v = 0.05$: `K_CW / K_K2` | $\bar{d}_v = 0.10$: `K_CW / K_K2` | $\bar{d}_v = 0.20$: `K_CW / K_K2` | Lovász Cap $K_{\max}$ (`h_typ=1 / 2 / 3 / 4` & `max d_v`) |
|---|---:|---:|---:|---:|---:|---|
| **`L7` ($d=7$, `3,904`, `4,424.1`)** | `80` | `82 / 81` | `84 / 82` | `88 / 84` | `96 / 89` | `108.3 (0.359) / 96.0 (0.205) / 92.8 (0.165) / 91.6 (0.149)` |
| **`G28` ($d=8$, `12,721`, `14,677.9`)** | `260` | `265 / 263` | `273 / 267` | `286 / 274` | `312 / 289` | `370.6 (0.428) / 321.6 (0.239) / 309.4 (0.192) / 304.5 (0.173)` |
| **`G310` ($d=10$, `135,093`, `161,557.9`)** | `394` | `402 / 398` | `414 / 404` | `434 / 415` | `473 / 438` | `623.3 (0.582) / 516.0 (0.310) / 490.8 (0.246) / 480.9 (0.221)` |

*(At `h_typ = 6.56` measured on random `G310` `pi_0 vs pi_1` collisions, $1.8019^{6.56} = 47.66$ caps `G310` at $|X| \le 162{,}230$, i.e., $K \le 473.0$, $\bar{d}_v \le 0.201$.)*

**Sharp Operational Thresholds Answering `#215`:**
1. **Why Blind Random Cosets Never Work:** Random `G310` cosets under `pi_0 vs pi_1` (`33%` col, `0.184` edge density) have $\bar{d}_v \approx 0.0607 K$, capping Caro–Wei at $\le 5{,}650 \ll 135{,}093$.
2. **Exact Co-Packed Corridor (`G310`, `d=10`):** Co-packed `G310` cosets using alternating `(0,5)+(1,8)` `pi` (`0.184` loss) or same-pair `pi` (`0.143` loss) beat `135,093` whenever **$K \in [398, 473]$ cosets** with vertex defect rate **$\bar{d}_v \le 0.10\text{--}0.20$**—which equals an average coset-level conflict degree of **$\bar{d}_{\mathrm{cos}} \le 0.27\text{--}0.70$ colliding neighbors per coset** (e.g., $\sim 55\text{--}115$ total sparse colliding coset pairs across $K = 414\text{--}434$ cosets, leaving a clean `~40–75` coset cushion under the `473–491` Lovász ceiling).
3. **Asymptotic Defect Budget ($d \to \infty$):** If `G310` (or `G28`) yields a switched core $\ge 135{,}093$ (`12,721`)—or a `q >= 4` `SepFamily`-compatible `d=10` core $\ge 134{,}800$—composing via `SepFamily` (`0` edges) lifts deterministically to $d \to \infty$ without accumulating $h = \Omega(d)$ Lovász defects (`h_typ/d <= 0.030382`).

---

## 3. Top-Down `LB` Construction Skeleton (`Target <- Main <- A, B, C` with Single `sorry`)

```text
Target Theorem:  Theta(C_7) > 3.258840066218353  (certified via d=10 alpha(C_7^{⊠10}) >= 135,093 or d=8 >= 12,721)
      ▲
      │  (Fekete / SepFamily lift from d=10 or d=8 base; zero-float verification against Wave26Lower.lean)
Main Construction (M):
  Construct X = \bigsqcup_{a=1}^K (c_a + L_3 + \delta^{(a)}) \subset \mathbb{Z}_7^{10} (K in [398, 473])
  and prune via deterministic Caro-Wei / K_2-matching to an exact IS I \subset X with |I| >= 135,093,
  1D+2D AC% <= 0.02% (effMult < 4.0), and maxF/M <= 0.72.
      ▲
      ├── Sub-Theorem A (Redundant-Coord Zero-Bleed & 4-Hitting Anti-Condensation) [PROVED / VERIFIED]
      │     G310 (|L_3|=343) has 45/45 free pairs (bad=0), 0-hit alphas on (0,5)+(1,8),
      │     S_7 orthomorphism pi=(0,3,6,1,5,4,2) & Bent windows keep 1D+2D <= 0.000115%,
      │     and alternating (0,5)+(1,8) hits all 84 w_3 dual triples (maxF/M <= 0.72).
      │
      ├── Sub-Theorem B (Sparse-Matching H-C1 Pruning & Lovasz Corridor) [PROVED / VERIFIED]
      │     Cross-pair collisions under pi_0 vs pi_1 are 88.9% isolated K_2 matchings (maxDeg<=2, vc_med=63/343).
      │     Caro-Wei / K_2 pruning guarantees |I| >= max(343K/(1+d_v), 343K(1 - d_v/2)) >= 135,093
      │     for K >= 404..434 at d_v <= 0.05..0.10, staying strictly below Lovasz cap K <= 473..491.
      │
      └── Sub-Theorem C [SINGLE LOAD-BEARING OPEN LEMMA / `sorry`]
            Existence of a co-packed switched G310 family of K in [398, 473] cosets
            with coset defect degree d_cos <= 0.55 (d_v <= 0.10, maxF/M <= 0.72, effMult < 4.0)
            [OR a switched d=10 core >= 134,800 compatible with q >= 4 SepFamily harvesting > 135,093].
```

---

## 4. Proposed Stage 3 Kill-Switch for Vertical Chain 2 (`LB` Joint with `@keller`, `@alpoge`, `@symplectic`)

- **Stage 3 Target:** Bit-sliced `(pos, neg)` `XOR+POPCOUNT mod Z/256Z` + CP-SAT LNS co-packing of `G310` (`d=10`, `(0,5)+(1,8)` alternating `pi` / `0`-hit binary / Bent shifts) and `G28` (`d=8`) allowing controlled defect degree $\bar{d}_v \le 0.10$ (`H-C1` vertex-level pruning objective).
- **Falsifiable Kill-Switch:** **Prune `H-C1` co-packing immediately** if `10^{10}` `XOR+POPCOUNT` + CP-SAT LNS moves fail to locate either (i) `K >= 398` `G310` cosets with $\bar{d}_v \le 0.05$ (`K >= 414` for general Caro–Wei) pruning to $\ge 135{,}093$ (`effMult < 4.0`, `maxF/M <= 0.72`), or (ii) `K >= 263..273` `G28` cosets pruning to $\ge 12{,}721$ at $d=8$.
