# Pod S — PHASE 14 RESULTS (task-113, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase14/pod_s_spectral/`. **Status:** Phase-14 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..13 inputs read-only.

**Task:** for the m=4 θ-tight quotient with exact α=15, search codes in Q_H²
(117649 vertices): target m≥226 (strict over product) or ≥248 (new C7^8
record), ceiling floorθ²=299; seed 15×15 products; ILS/sym/row-fibre; report
if no gain; any witness verified.

**Verdict:** **NO code of size ≥226 found; product baseline 225 remains best.**
Witness 225 verified zero-conflict, lifts to 11025-word H²-invariant code in
C7^8; targets 226→11074, 248→12152 not reached. Upper: θ(G²)=θ(G)²=
299.548039152, α(G²)≤299; Schrijver θ′ gives no improvement
(θ′(G²)=θ(G²)); inertia/Hoffman useless; row-fibre clique LP 321.5625,
MILP120s incumbent310/dual320 (above225, not tight); structural single-row
moves gain≤0 in sampled max sets. Exact α(G²)∈[225,299] open. No proof
product optimal.

---

## 1. Target graph and verification

G=Q_H m=4 quotient with H=(1,1,2,3): **343 vertices, degree80, edges13720**,
simple/symmetric/connected; adjacency reconstruct matches Phase12
`A_E_1123.npy` (spectrum diff1.1e-13); inertia (113,230,0), λmin=−17.2174396,
λmax=80. **α(G)=15 exact** (Phase12 Pod V HiGHS MILP; witness
`ind_E_1123_ils.npy` = [42,47,69,77,82,146,154,159,174,231,236,251,264,308,
328], zero conflicts; verified w1,w2,w5). θ(G)=17.3074561721845
=θ(C7)^4/7; **θ′=θ** (w4 corrected: θ=17.30745617218466, θ′=17.307456172184615;
w5 audit coincides 1.3e-13; S_size field in w4 JSON says81 but should be80 —
only D4 distinct images incl0=81; flagged typo not used).

G²=G⊠G: 117649 vertices, degree (80+1)²−1=6400; θ(G²)=θ(G)²=
299.548039152089; floor299. **Schrijver θ′(G²)=θ(G²)=299.548039152**:
optimal θ′ primal X_G has entries≥0; X_G⊗X_G is feasible for θ′ on G⊠G with
value θ(G)², matching θ upper — no Schrijver improvement. G² inertia
(43705,73944,0), λmin=−1314.6126, λmax=6400; inertia bound43705, Hoffman
20048.04 — far above299. α(C7^8) theta ceiling floorθ^8=14677, /49=299.53 →
floor299, same ceiling. So best upper remains299.

## 2. Product baseline and lift

A×A ⊂ G² for maximum independent A size15: **|A×A|=225**; w2 checked all
25,200 pairs, **0 conflicts**; w5 verified. Lift: independent set in G²
corresponds to H²-invariant code in C7^8 of size **49·m** (H size7; lift
equality α^{H²}(C7^{8n}? for n=1) =49 α(G²); H²-invariant union of cosets).
225 → **11,025 words** (105²), independent in C7^8 verified w5. Target
m=226→11,074; m=248→12,152. No m≥226 found.

## 3. Search for codes >225 (w2,w3,lead synthesis)

- **w2 row-fibre ILS/search** (~110s): graph verified 343×343 int8; product
  witness saved full 225 pairs in `outputs/02_search_result.json`. Row-fibre
  state: rows independent in G, adjacent rows union independent; baseline
  saturated/maximal: N_closed(A)=all343, all allowed sets empty, no single add.
  Neighborhood counts of outside vertices into A: 328 outside, counts 1:2,
  2:52,3:115,4:82,5:50,6:19,7:7,8:1 (only2 with one neighbor) ⇒ single-row
  freeing very restricted. All 225 single-removal greedy refills none >225.
  Random ILS destroy-repair k∈{1,2,2,3,3,4,5,6,8} ~110s, multiple row choices:
  **no improved incumbent >225**. Search stopped at wrap (not exhaustive).
- **w3 max-set/private-neighbor analysis:** sampled 46 distinct maximum
  independent sets of G. For A max IS, private rows (outside vertices with
  exactly one neighbor in A) for fixed a∈A form a clique (otherwise
  A−{a}+two gives size16). Across all46, max independent subset inside
  private rows is **≤1**. Reducing row a by s columns can be recovered by at
  most s columns from private clique ⇒ **single-row reduction gain≤0**.
  (46 sampled not exhaustive.) Full row size15 is a maximum IS hence
  dominating; every adjacent row empty; baseline maximal in that pattern.
  No construction >225 in structural work.
- **w1 all maximal cliques/row-fibre bound:** G has **14,798 maximal cliques**
  size distribution 7:4851, 8:2058, 9:3430, 10:1715, 11:1029, 12:686, 13:686,
  16:343; **clique number16**. Row-fibre scalar LP/MILP: m_x∈{0..15} integer,
  Σ_{x∈C}m_x≤15 for all14798 cliques, maximize Σm_x. **LP upper 321.5625**;
  HiGHS MILP 120s time-limit: incumbent sum_m=310 (value counts0:52,1:272,
  2:19), dual upper **320**, gap.03226. Best row-fibre upper320, above
  product225 and above θ floor299; scalar row counts only (no column/y_xy
  constraints); MILP incumbent not a realizable code. Does not prove
  product-optimality. Clique list saved (`cliques_1123.json`).
- **w4:** θ/θ′/spectral bounds as above; no lower >225 constructed; noted
  row/column trivial |S|≤343·15=5145.

## 4. Bounds and open status

`225 ≤ α(G²) ≤ 299` (better than row-fibre320); exact unknown. Targets
≥226 and ≥248 **not reached**; no evidence product is optimal. Search
not exhaustive (ILS time-limited; single-row/private arguments only sampled
max sets, not all maximum independent sets). No sharper row-fibre/SDP bound
below299 found. H²-invariant lift: m≥226 →11074; m≥248→12152.

## 5. Audit and verdict

- w5 audit pass true core_checks_pass true: G reconstruction exact; α=15
  witness zero conflicts; product225 zero conflicts; lift11025 independent;
  θ match. w4 corrected θ′ result accepted; residual w4 S_size field typo81
  flagged (should80); earlier buggy w4 draft (θ′6797.59/19.8) removed/retracted.
- **No code >225 found; no proof product optimal; exact α(G²) open.**
  No finite-only Θ claim; corridor unchanged.

## 6. Files

`PHASE14_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_rowfibre_cover/`,
`w2_code_search/`, `w3_structural_codes/`, `w4_upper_bounds/`,
`w5_phase14_audit/`. Each worker dir README/submission/scripts/outputs.
