# Round 5 — Seat C (Constructor): multi-zone marked-skeleton codes on H₆

Directory: `research/socratic_step19_blackboard/r5_constructor/`. CPU only, `python -B -W error`, at most 14 workers.
Tags: [PROVED] (proof written here), [VERIFIED] (my independent verifier, exact integers, 0 confusable pairs; T re-verified the starred files with his own code), [NUMERICAL] (solver output, not certified), [CONJECTURE].

## 0. Bottom line

1. **New H₆ record: rate 367.453427** at length 16 (2 zones of 8). [VERIFIED]
   - File `r5_constructor/best_H6_2z_m8x8.txt`: 213 zone tuples, 309,369 explicit words.
   - Exact weight W(H₆¹⁶) ≥ **110,468,088,023,431,495,235,431,607,523,559,528,646,145**.
   - Checked by my verifier `v_c_zones.py` (no shared code with any builder), both at zone level and on the full 16-letter word list (see §4).
   - It beats Track P's 367.4156 by +0.038, and the P* record 367.324 by +0.129. Since H₆ rate r gives Θ(C₇) ≥ r^{1/5}, this means **Θ(C₇) ≥ 3.258670**, which is **still below C23** (3.2588408).
   - **Gap to the target 367.549380: −0.0960.**
2. **2-zone ladder on H₆** [VERIFIED for every row of the table in §3]:
   - zones 4+4: 367.3677;
   - 5+5: 367.4075;
   - 6+6: 367.4339;
   - 7+7: 367.4465;
   - 8+8: 367.4534;
   - 10+10: 367.4438;
   - 12+12: 367.4132.
   - 2 zones gain +0.03 to +0.09 over the 1-zone optimum at the same zone length. They gain +0.02 to +0.04 over Track P's 1-zone family at the same total length.
   - The ladder peaks at zones of 8.
3. **3- and 4-zone codes: no gain found.** [NUMERICAL negative]
   - Nothing beat the product of the 2-zone and 1-zone codes. Methods tried:
     - CP-SAT on restricted products, warm-started;
     - a custom large-neighbourhood search (LNS) with exact CP-SAT subproblems;
     - small top-K products with greedy completion.
   - The cause is the search, not the family. U showed the H₆ zone ceiling is lossless: ϑ(S_m) = ϑ(H₆)^m. So no ceiling forbids k-zone gains on H₆.
4. **Where the room is** [NUMERICAL]:
   - ϑ of the top-K vertices of S_6 is:
     - 367.03 for top 10–20;
     - 367.31 for top 40;
     - 367.65 for top 60;
     - 367.74 for top 120;
     - 367.76 for top 160;
     - 367.82 for all.
   - So the ϑ-room sits in many low-weight skeletons. CP-SAT only improves on models of about 40–50 vertices per zone.
   - T's type diagnostic shows my codes have about 82% B and 14% N. The ϑ-optimal type is 65% B and 29% N.
5. **Super-skeletons** (Track P skeletons whose letters are zone vertices) **fail.** [NUMERICAL negative]
   - Over S_6: rate 366.35 at k = 2.
   - Over S_2: rate 367.12 at k = 4.
   - Reason: at the zone level the lights carry 15–30% of the weight, so few-light skeletons over the fillers B′/N′ are too thin.
6. **P\* priorities 2 and 3 were not run as long jobs.** Reasons:
   - U and T show the P* zone ceiling c(m) < target for every m ≥ 7, with c(6) on the target.
   - T shows the type of the P* record is disqualifying by itself.
   - Every P* code is an H₆ code, and my H₆ codes already exceed every P* code.

## 1. Prior-art queries (`scripts/archive_search.py`)

Queries run:
- "marked skeleton two zone"
- "multi-zone pattern code strong power pattern graph"
- "skeleton graph square weighted independent set pendant N"
- "three zone codes P star"
- "zone uniform ceiling theta pattern graph"
- "zones of zones hierarchical skeleton super letter"
- "large neighbourhood search weighted independent set strong product"
- "domain wall N prefix B suffix light"

What the hits said:
- They return only this step's boards: r5_brief, r4_corner §4 (the multi-zone reduction), r3_constructor §4 (order-isomorphic ceiling, Conjecture B), the Track P report, and r5_theory.
- **Diagnostic use**:
  - r3 Conjecture B says 1-zone skeleton families tend to 367 as m → ∞. The finite-size excess peaks near m ≈ 12.
  - So the gain must come from zone structure, not from longer single zones. This is consistent with the ladder peaking at zones of 8.
  - Nothing earlier built 2-zone skeleton codes on H₆.

## 2. Constructions

### 2.1 Zone graph S_m^{(L)} (builders `sk_conf.c`, `sk_lib.py`, `s1_build_graph.py`, `s2_zone_graph.py`)

- **Vertices.** Marked skeletons with t ≤ L lights:
  - lights l_i ∈ {A,V,H,D};
  - gap markers g_i ∈ {B,N};
  - realised as all words g₀* l₁ g₁* … l_t g_t* of length m;
  - kept only if self-feasible at length m.
- **Weights.** Exact integers: w = ∏ w(l_i) · h_{m−t}(w(g₀),…,w(g_t)), with B 359, A 19, V 8, H 8, D 26, N 322.
- **Edges.** P ~ Q iff some realisations of P and Q at length m are equal or confusable.
  - Computed by a two-tape BFS that returns the *minimal conflict length*.
  - Filler/filler steps are skipped (see the padding lemma below).
- **Padding lemma [PROVED].** Any two fillers are confusable (B=B, N=N, B~N). So inserting a filler/filler coordinate keeps a conflicting pair conflicting, and keeps distinct words distinct.
  - Hence a pair conflicting at length ℓ conflicts at every length ≥ ℓ.
  - The minimal conflict length is ≤ t + t′ (Track P's reduction).
  - Consequence: for L ≤ m/2 the graph S_m^{(L)} is Track P's "all-m" graph. Only the weights depend on m.
- **Tails.** V-only all-B skeletons of level > L are isolated in S_m^{(L)} [PROVED, as in r4 §2]. Their words have more V's than any level-≤L word has lights, and V separates from B and N.
- **Weighted domination** (r4 §4) prunes S_m before squaring. N[v] ⊆ N[u] and w_v ≥ w_u imply that (u,x) is dominated by (v,x) in S_m ⊠ S_m.
- **Sizes:**
  - L = 3: 766 self-feasible vertices at m ≥ 6, 646 after domination.
  - L = 4: 5,210–5,270 vertices, 4,714–4,774 after domination.

### 2.2 k-zone codes = weighted independent sets of S_{m₁} ⊠ … ⊠ S_{m_k} [PROVED, r4 §4]

Two product words are confusable iff they are confusable (or equal) in every zone. Therefore:
- a set of zone tuples is a code iff every used skeleton is self-feasible, and
- no two distinct tuples are adjacent-or-equal in every zone.

Builders:
- **2-zone** (`s3_twozone.py`):
  - CP-SAT on the top-K skeletons per zone (by exact weight) plus the 1-zone optimum.
  - Product-clique constraints, with auxiliary sums per zone-1 clique.
  - Warm start S1×S1 or a previous code.
  - Then greedy extension over the full pruned graphs, then the tails.
- **k-zone** (`s5_hier.py`, `s6_run_hier.py`, `s9_small_multizone.py`): restricted products G₂ = S⊠S [IS₂ + top pairs], then G₂⊠S and G₂⊠G₂.
- **LNS** (`s5_hier.lns_product`, `s8_lns.py`):
  - free the tuples inside a random heavy-biased box S_a × S_b (30–45 vertices per side);
  - re-solve that box exactly against all fixed tuples;
  - every checkpoint is re-checked for independence before it is written.
- **Super-skeletons** (`ss_conf.c`, `s7_superskel.py`): marked skeletons over the alphabet S_m.
  - Super-fillers are B′ = all-B zone word and N′ = all-N zone word. They are adjacent, so padding holds at the super level.
  - One family is therefore a k-zone code for every k.
- **Diagnostics** (`a1_theta_topk.py`, `a2_theta_marg.py`): ϑ of top-K subgraphs and ϑ-mass per vertex (CLARABEL) [NUMERICAL].

### 2.3 Structure of S_m [NUMERICAL]

The heaviest vertices of S_6 are H₆ again, blown up into cliques. Relative weights:
- B′ = 1;
- N′ = 0.52, adjacent only to B′;
- D-group 0.34: B|D|N, N|D|B, N|D|N;
- A-group 0.25;
- V- and H-groups 0.13 (B|V|B, …).

The pentagon-plus-pendant adjacency is unchanged. Compared with the letter level (A 0.053, V 0.022, D 0.072, N 0.897), the lights are 5–6× heavier and N is lighter. So the zone step renormalises H₆ into a less skewed H₆, and 2-zone codes harvest the pentagon (Shannon C₅²-type) gain at that scale.

Example (the 6+6 code): it contains B‖B, N‖N|V|N, N|V|N‖N|A|N and N|H|N‖N, which pair the heavy zone vertices around the pentagon. A product code cannot do this.

## 3. Results table (H₆, all codes exported as explicit zone tuples; weights exact)

| zones | levels | method | tuples | words | exact W | rate | solver | verifier |
|---|---|---|---|---|---|---|---|---|
| 4+4 | ≤3 | CP-SAT K=40 | 139 | 2,388 | 331,747,761,104,061,167,233 | 367.367726 | FEASIBLE | [VERIFIED] full words |
| 5+5 | ≤3 | CP-SAT K=30 + LNS | 160 | 10,018 | 44,820,890,398,394,197,444,894,497 | 367.407526 | FEASIBLE | [VERIFIED] zone level |
| 6+6 | ≤3 | CP-SAT K=60 | 194 | 35,319 | 6,055,051,530,767,033,843,274,977,233,729 | 367.431586 | FEASIBLE | [VERIFIED] full words; T* |
| 6+6 | ≤3 | CP-SAT K=40 | 195 | 35,469 | 6,055,311,680,675,974,430,818,093,550,401 | 367.432901 | FEASIBLE | [VERIFIED] full words; T* (K120 file identical) |
| 6+6 | ≤3 | K=40 + LNS | 184 | 35,090 | 6,055,508,683,698,891,375,187,928,730,433 | 367.433897 | FEASIBLE | [VERIFIED] full words |
| 7+7 | ≤3 | CP-SAT K=40 | 224 | 109,120 | 817,931,896,460,183,820,218,031,606,208,073,441 | 367.446472 | FEASIBLE | [VERIFIED] zone level |
| 6+8 | ≤3 | CP-SAT K=40 | 223 | 106,164 | 817,845,216,046,857,987,637,079,714,362,922,657 | 367.443690 | FEASIBLE | [VERIFIED] zone level |
| 8+8 | ≤3 | CP-SAT K=40 | 255 | 317,392 | 110,459,502,849,602,212,209,849,665,913,789,793,355,265 | 367.451642 | FEASIBLE | [VERIFIED] full words; T* |
| **8+8** | ≤3 | K=40 + LNS | **213** | **309,369** | **110,468,088,023,431,495,235,431,607,523,559,528,646,145** | **367.453427** | FEASIBLE | [VERIFIED] zone level + full words (§4) |
| 8+8 | ≤4 | CP-SAT K=40, L3 hint | 575 | 1,358,852 | 110,414,324,055,368,160,839,867,898,668,791,236,070,785 | 367.442247 | FEASIBLE | [VERIFIED] zone level |
| 10+10 | ≤3 | CP-SAT K=40 | 323 | 2,684,821 | 2,012,882,006,333,400,082,764,087,958,466,755,084,981,834,784,698,049 | 367.443793 | FEASIBLE | [VERIFIED] zone level |
| 10+10 | ≤4 | CP-SAT K=40, L3 hint | 580 | 8,509,801 | 2,011,519,670,599,014,…,810,404,929 | 367.431355 | FEASIBLE | [VERIFIED] zone level |
| 12+12 | ≤3 | CP-SAT K=40 | 395 | 26,756,980 | 36,619,641,937,464,472,…,468,397,441 | 367.413199 | FEASIBLE | [VERIFIED] zone level |
| 4+4+4 | ≤3 | product 2z×1z (CP-SAT/LNS: no gain) | 1,668 | 119,400 | 6,032,911,763,733,783,214,199,884,564,929 | 367.319441 | = warm start | [VERIFIED] zone level |
| 4×4 | ≤3 | product 2z×2z (no gain) | 19,321 | 5,702,544 | (4+4 W)² | 367.367726 | = warm start | T* (file `hz4_L3_m4_K40.txt` deleted after T's check: it is the 4+4 code squared) |
| 6+6+6 | ≤3 | small K=40 core + completion + LNS | 2,189 | 6,473,873 | 14,754,495,…,179,513 | 367.231767 | FEASIBLE | [VERIFIED] zone level (worse than product 367.3937) |

Notes on the table:
- **Files.** Each row's file is in `r5_constructor/`: `code2z_H6_L{L}_m{a}x{b}_K{K}.txt`, `lns2_L3_m{m}_s*.txt`, `best_H6_2z_m8x8.txt` (= `lns2_L3_m8_s11.txt`), `hz3_L3_m4_K40.txt`, `sm3_L3_m6_K40.txt`.
- **File format.** One line per zone tuple, `S₁ || S₂ [|| S₃]`, each skeleton written `g0|l1|g1|…`.
- **T\*.** These files were also verified by T with `r5_theory/t_verify_zones.py` / `t_verify_words.py`.
- **"Solver" column.** Every CP-SAT status is FEASIBLE, never OPTIMAL. The bound/objective ratios are 1.3–1.6, i.e. useless. LNS is a heuristic.
- **Other runs with no gain over the K=40 solutions:**
  - larger K at 6+6 (80, 120, 200);
  - ϑ-mass-guided vertex selection at 6+6;
  - "regime" seeding with all N-gap A/D skeletons and all B-gap V skeletons at 6+6 and 8+8.
  - In each case CP-SAT returned the warm start.
  - A cold start (warm start S1×S1 only) on 55 vertices = top-15 ∪ ϑ-mass ≥ 1e-3 ∪ regime at 8+8 (6 workers, 1,200 s) found the same core as the K=40 run (rate 367.451642, bound/obj 1.137). The same basin was reached from two different starts.
- **Comparison baselines:**
  - 1-zone optimum at the same zone length (levels ≤ 3, OPTIMAL): 367.2229 (m=4), 367.2733 (5), 367.3133 (6), 367.3659 (8), 367.3877 (10), 367.3849 (12, with tail).
  - Track P 1-zone family by total length: 367.3683 (8), 367.4148 (12), 367.4012 (16), 367.3508 (20), 367.2773 (24).

## 4. Verification (`r5_constructor/v_c_zones.py`, zero shared code)

What the verifier does, using only its own code:
- parses `g0|l1|…` and expands every skeleton into explicit words of its zone length (own recursion);
- builds per zone the relations K_z(p,q) = "some word of p equals or is confusable with some word of q" and D_z(p) = "two distinct words of p are confusable", by explicit bitset AND over coordinates (H₆ adjacency written out by hand);
- checks every pair of tuples with the product rule;
- recomputes the exact weight as a Python int;
- with `--full`, also expands the complete list of length Σm_z and checks every word pair directly (bitsets).

Calibration of the verifier:
- **Positive control.** Track P's family `skel_T4_m12.json` at m = 8 gives 1,101 words, 0 conflicts, and W = 331,751,909,651,734,883,137 (= Track P).
- **Negative control.** Adding `B|A|B` and `B|V|B|V|N` to it is caught: 1 self-defective skeleton, 17 conflicting tuples, 572 confusable word pairs.
- **Full explicit checks run:**
  - 4+4: 2,388 words;
  - 5+5 (K=30): 10,079 words;
  - 6+6 (×3): 35,090–35,469 words;
  - 8+8 K=40: 317,392 words, 0 confusable pairs;
  - best 8+8: 309,369 words, 0 confusable pairs, weight equal to the header (`ver_best_m8x8_full.log`).

All other rows are zone-level checks (product rule) with exact weights. The builder's own `check_is` is separate and was not counted as verification.

**Builder bug caught by the builder's own guard.**
- In the first LNS version, a uint8 matrix product overflowed (counts ≥ 256 wrapped to 0), so the compatibility test missed some conflicts.
- The end-of-run `check_is` assertion fired, and no file from that version was kept or reported.
- Fixed with a float32 product. Every reported LNS file was then re-verified by `v_c_zones.py`.

## 5. What worked, what failed, and why

- **Worked: 2-zone codes.** S_m's heavy part is a blown-up H₆ with heavier lights. Pairing zone vertices across two zones gets the pentagon gain at the zone scale. The gain over the 1-zone optimum grows from +0.14 (m = 4) to +0.09 (m = 8) in rate, measured at equal total length against 1-zone products.
  - Against the best 1-zone family at the same total length, the gain is +0.02 to +0.04.
- **Failed: reaching the target with 2 zones.**
  - At 8+8 the target needs α(S₈²)/α(S₈)² ≥ 1.0080. The best found is 1.0041.
  - Measured in logs, 2-zone codes capture 13–24% of the ϑ-to-α room. The capture falls as m grows: 24% at m = 6, 19% at m = 8, 13% at m = 10.
- **Failed: ≥ 3 zones with the available search.**
  - Restricted products have 2·10⁴–4·10⁴ variables. CP-SAT and the LNS both return the product warm start.
  - Small-K cores displace the product structure and lose more than they gain (6+6+6: 367.232 against 367.394).
  - This is a search failure, not a ceiling: U's ϑ(S_m) = ϑ(H₆)^m leaves 367.818 of room at every zone length.
- **Failed: super-skeletons.** At the zone level, one filler pair (B′, N′) carries only ≈ 87% (m = 6) or ≈ 96% (m = 2) of α. Families with ≤ 3 super-lights drop below the 1-zone codes. Track P's mechanism needs a single dominant heavy letter with lights below ~5%.
- **Diagnostic for the next family** (with T): every code found sits in the B-regime (82% B, 14% N).
  - The ϑ-type wants 29% N: N-backgrounds carrying A/D lights.
  - In S₆ the ϑ-mass sits on B′ (0.66), N′ (0.18), N|D|N, N|A|N, N|V|B, N|H|B, N|D|B (0.03–0.05 each), and "N-prefix / B-suffix" walls with one more light.
  - Weight-ranked candidate sets throw most of these away.

## 6. Next steps (highest value first)

1. **A better solver for 2-zone at large K** (100–300 vertices per zone, where ϑ(top-K)^{1/m} reaches 367.7). Options:
   - exact MWIS via branch-and-bound on S_a ⊠ S_b with the ϑ-product bound;
   - Lagrangian/column generation over "partner sets" T(a) ⊆ S_b (the per-row structure of a 2-zone code);
   - an independent run of a dedicated MWIS heuristic (KaMIS-type) on the explicit product graph (≈ 10⁵ vertices).
2. **Type-targeted families.** Make the N-regime a first-class part of the zone graph, e.g. zones whose fillers are N with A/D lights, mixed with B-zones in a 2-zone code. Measure the code type with `r5_theory/t_types.py` and the Marton type ceiling.
3. **Blocked bases on H₆** (T's PC(s, M)): skeletons over H₆^s. T's blocked P* zone of length 4 reached α_w(P*⁴) exactly, which plain zones cannot.
4. **≥ 3 zones only after (1).** The products of the best 2-zone codes are the warm starts. Nothing found suggests 3 zones gain more than about 0.01.

## 7. Files (`r5_constructor/`)

- **Builders:** `sk_conf.c`, `ss_conf.c` (compiled to TMPDIR at run time and deleted after use; no binaries kept), `sk_lib.py`, `s1_build_graph.py`, `s2_zone_graph.py`, `s3_twozone.py`, `s4_threezone.py` (superseded by s5/s6), `s5_hier.py`, `s6_run_hier.py`, `s7_superskel.py`, `s8_lns.py`, `s9_small_multizone.py`, `run_iter2.sh`.
- **Diagnostics:** `a1_theta_topk.py`, `a2_theta_marg.py`, `thshare_L3_m{6,8}_K60.json`, `regime_m{6,8}.json`, `sel_m8.json`.
- **Verifier:** `v_c_zones.py`; logs `ver_*.log`.
- **Graphs:** `skg_L{2,3,4}.npz` (minimal conflict lengths); `zg_L{2,3}_m*.pkl` (pruned zone graphs). The L4 pickles (22 MB each) were deleted; regenerate with `s2_zone_graph.py 4 m`.
- **Codes:** listed in §3.
- **Run logs:** `tz_*.log`, `it_*.log`, `hz_*.log`, `lns*.log`, `sm*.log`.

## 8. Hygiene

- No upper bound is claimed, no Θ(C₇) bound beyond the verified H₆ rates, and no commits.
- `research/stage26_theta_c7/scratch/` is left empty. The compiled helpers lived there only during runs.
- Track M processes were not touched.
