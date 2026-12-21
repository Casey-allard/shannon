# qd-p3-w20 — d=9 domain-wall stitching and d4/d5 lift engineering (Pod 3, Part B seat 9/12)

- **Agent:** `qd-p3-w20` (Pod 3 `pod3_lower_bound`, Part B non-K5 high-d, seat 9/12)
- **Write scope:** this directory only. No git, no installs, no agents spawned.
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- **Status:** computer-assisted exact arithmetic; **below target**, no baseline-beating witness.
- **Certified baseline:** `B = 3.2588407547461085`; d=9 baseline-beating threshold is **M >= 41455**.
- **Result:** best new verified d=9 witness is **M = 39652** (heterogeneous Gao product of a d=4 M=108 gadget with the canonical-PS d=5 M=367 gadget), which is **+16 over the prior explicit product 108·367 = 39636** and still **1803 short of 41455**. No baseline beat and no corridor movement. The pinned verifier v1.1.0 accepted both new witnesses (all 12 checks pass; `beats_certified_baseline=false`).

## 1. Inputs extracted/rebuilt

From the prior read-only witness `.../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/common/witnesses/pod3-d9-M39636-v1.json`:

- `A108.npy`: the 108 distinct d=4 prefixes of the product witness (the d=4 M=108 code `A`).
- `B367.npy`: the 367 distinct d=5 suffixes; exactly the campaign seed `seeds/d5_M367.txt` as a set (asserted).
- `d8_M12143.npy`: parsed seed d=8 M=12143 code (used only for layer-structure reconnaissance).

The product code `A x B` has size 108·367 = 39636; it is maximal (0 addable points) because both factors are maximal. All computations below use exact integer arithmetic and exact cyclic Chebyshev conflicts (`min(|dx|, 7-|dx|) <= 1` in every coordinate).

## 2. Result A — heterogeneous Gao d9 products from the d4 M=108 gadget

### 2.1 Private-pair census of A108 (`gao_d4_extract.py`)

Exhaustive census over Z7^4: `A` has exactly **6 private pairs** `(r,q)` (r in A, q outside A, q's unique closed-neighbourhood blocker is r):

```
r=(0,0,6,0) q=(0,0,0,0)
r=(1,2,0,0) q=(1,2,6,0)
r=(2,0,4,6) q=(3,0,4,6)
r=(5,6,3,6) q=(4,6,3,6)
r=(6,4,2,0) q=(6,4,3,0)
r=(6,4,5,0) q=(6,4,4,0)
```

All `3^6-1 = 728` partial pair-selection/orientation states were scanned: **440** give independent complementary transversals `P_H,P_V`, of which **16** are full-6 selections. For each valid orientation we tested all 2401 translations of `A` as candidate auxiliary `X` (trimmed by deleting points of `Z = N(P_H) cap N(P_V)` where needed), i.e. **1,056,440 candidate gadgets**, in 36.3 s with numpy vectorisation.

Best translation-based gadget:

- selected state `(0,1,0,0,0,1)` (t = 2), shift `(0,0,1,0)`, profile **`(a,t,s,o,h,v) = (108,2,108,102,2,4)`**;
- heterogeneous Gao binary-product formula (Lemma 1, same block structure as prior w07):
  `M12 = (a1-t1)(a2-t2) + t1*s2 + s1*t2`.

With the **campaign d5 seed gadget** profile `(367,4,367,349,9,9)`:
`M = 106*363 + 2*367 + 108*4 = 38478 + 734 + 432 = 39644` (+8 over pure product).

With the **canonical Polak–Schrijver d5 gadget** profile `(367,8,367,322,26,19)` (normalised read-only from prior w08 `base_gadget.json`, all gadget conditions re-verified in `prepare_gadgets.py`):
`M = 106*359 + 2*367 + 108*8 = 38054 + 734 + 864 = 39652` (+16 over pure product).

The theoretical ceiling of this heterogeneous formula with profile bounds `s1<=alpha(C7^4)=108`, `s2<=alpha(C7^5)=367` is `108*367 + t1*t2`; for t1<=6,t2<=8 this is at most `39636+48=39684` under the (unproven globally) alpha values, so this route cannot approach 41455 even with maximal private-pair counts.

Isometry-image search for a stronger d4 gadget (`gao_d4_image_search.py`): the full signed-coordinate-permutation-plus-translation group of order `D14^4 ⋊ S4` has 384 linear parts; all `16*384 = 6144` images were tested on the 16 full-6 orientations (t=6), and **none** gives auxiliary size `s=108` avoiding `Z` (search 80.2 s, report `gao_d4_image_search_report.json`). A sampled 96-linear-part search over t=5 (80 orientations), t=4 (148), t=3 (128) completed in 319.7 s and found none (`found:false`, `gao_d4_image_search_t45_report.json`); no better verified witness than M=39652 was produced.

### 2.2 Materialisation and pinned verification (`gao_d9_build.py`)

Both witnesses were materialised explicitly in Z7^9 (sorted integer coordinates) and checked by block lemma: all 7 blocks are Cartesian products of independent sets and every one of the 21 block pairs is separated in at least one coordinate (all checks asserted in `gao_d9_build.py`). Self-check also asserts distinctness and exact cardinality.

| witness | d | M | blocks | pinned verifier |
|---|---:|---:|---|---|
| `witness_qd-p3-w20-hetero-Gao-d9-M39644-seed.json` | 9 | 39644 | 38478+698+18+18+408+8+16 | **accepted**, all 12 checks, beats=false |
| `witness_qd-p3-w20-hetero-Gao-d9-M39652-canonicalPS.json` | 9 | **39652** | 38054+644+52+38+816+16+32 | **accepted**, all 12 checks, beats=false |

SHA-256 of the exact witness bytes:
- M39644: `843e47a8ee67dff54c176a3e301c660ca6249261f60c70418f1c9a2897be157c`
- M39652: `b2bf4e5cd28a4f02268a7a6fa957e5cff702fe4b7dc551229cb3fef8dfb8f3d3`

Exact baseline comparison for M=39652 at d=9: `39652 * 10^144 > 32588407547461085^9` is **False** (threshold 41455). Root `39652^(1/9) = 3.242785... < B`.

### 2.3 Census/augmentation of the Gao witnesses (`census_d9.py`, `private_gain_scan.py`)

Exact separable cyclic 3^9-box census over all 7^9 = 40,353,607 points:

| code | M | addable c=0 | private outside c=1 | private centres | centres with >=2 private | max 1-for-2 gain |
|---|---:|---:|---:|---:|---:|---:|
| M39644 | 39644 | **0** | 2874 | 2860 | 28 | 0 |
| M39652 | 39652 | **0** | 2877 | 2863 | 28 | 0 |

Both Gao codes are maximal. On each of the 28 centres with multiple private neighbours, all private neighbours of that centre form a clique (exact branch-and-bound gives independent-set size 1), so no single-centre 1-for-2 exchange improves them. Blocker histograms c=0..7 are saved in `private_gain_scan_M*.json` / `census_d9_M*.json`; larger-neighbourhood exchanges remain open.

## 3. Result B — domain-wall structural ceilings (conditional on alpha(C7^4)=108, alpha(C7^5)=367)

The d=9 product `A108 x B367` is the starting point. Split Z7^9 along one coordinate of either factor into 7 layers; adjacent layers interact, layers differing cyclically by >=2 coordinates do not.

### 3.1 Single-layer reoptimisation (`clique_covers.py` -> `clique_cover_report.json`)

Fix both adjacent layers of layer c to their product slices. A candidate point in layer c must lie in the allowed pool `U_c x Z7^(other factor)` (d4-split: `U_c subset Z7^3` allowed remaining d4 coordinates, other factor Z7^5; d5-split: `U'_c subset Z7^4`, other factor Z7^4). On a clique of allowed remaining coordinates the whole code projects injectively to an independent set in the other factor, so every clique carries at most alpha(other) points and the total is at most `min_clique_cover(U_c) * alpha(other)`.

Found exactly by MILP (HiGHS via `scipy.optimize.milp`) for **all 28 d4-coordinate layer pools (4 coords x 7 layers)** and **all 35 d5-coordinate layer pools (5 coords x 7 layers)**: the minimum clique cover equals the product slice size in **every one of the 63 layers** (status 0, gap 0). Hence, **conditional on alpha(C7^5)=367 and alpha(C7^4)=108, no single-layer rebuild with fixed neighbouring product layers can exceed the product size 39636**. (This is a conditional ceiling, not a proof of the alpha values or of d9 global optimality.)

### 3.2 Two-layer slabs (`slab_bounds_d4.py`, `slab_mis_exact.py`, `slab_mis_d5_exact.py`)

Fix the two outer neighbouring layers and vary two adjacent layers jointly.

- **d4-coordinate splits, 28 slabs:** the allowed-union clique-cover ceiling equals the product slab size in 23 slabs and is **product + 1 u-block (367 points)** in 5 slabs: `(coord 2, layers [2,3])`, `(coord 3, [1,2])`, `(3,[2,3])`, `(3,[5,6])`, `(3,[6,0])` (see `slab_bounds_d4_report.json`).
- **Exact maximum independent set alpha(Vunion)** by HiGHS MILP for all 28 d4 slabs (`slab_mis_exact.py`): alpha(Vunion) equals the product slab u-count in **all 28** (`gain_u=0`). Therefore the full-B-fibre reconstruction `U* x B` never beats the product slab, even in the 5 slack slabs.
- **d5-coordinate splits:** `slab_mis_d5_exact.py` computed exact alpha(Vunion) for **16 of the 35** d5 slabs with HiGHS before the Round-1 wrap-up stop; every completed row has `alpha(Vunion)=product slab u-count` (`gain_u=0`). The partial report `slab_mis_d5_report.json` and `slab_mis_d5_exact.stdout.log` record the 16 completed rows; the remaining 19 rows were not completed.

These are exact conditional ceilings for 1-layer and full-fibre 2-layer slab moves; they explain why plain translate/phase domain walls around the K5-free product find no gain. Non-product partial-fibre codes in the 5 slack two-layer slabs are bounded by the clique-cover ceiling (at most +367 each) but were not solved to optimality; this remains open.

### 3.3 d8 seed layer reconnaissance

The d8 seed M=12143 is maximal (prior census). Placing 3 non-adjacent cyclic layers cyclically gives at most `3*12143 = 36429 < 39636`; layers adjacent to a full maximal d8 code must be empty because its closed neighbourhood covers Z7^8. No larger d9 witness was obtained from d8-seed layer stashing.

## 4. Honest limitations / blockers

- No witness reaches 41455; no baseline-beating or M>134705 witness exists in this directory.
- Global optimality of d4=108, d5=367, d8=12143, or d9=39636/39652 is **not** claimed. The single-layer and slab ceilings are conditional on `alpha(C7^4)=108` and `alpha(C7^5)=367`.
- The Gao route's best possible gain from private pairs is tiny (<= t1*t2 <= 48 points even at maximal private counts), far short of the 1803-point gap.
- Non-product partial-fibre 2-layer slab codes, 19 uncompleted d5 2-layer slab alpha rows, and multi-centre exchanges around the Gao witnesses remain open.

## 5. Scripts and captured outputs (all in this directory)

| script | purpose | key outputs |
|---|---|---|
| `clique_covers.py` | min clique cover of all single-layer allowed pools (63) | `clique_cover_report.json` |
| `slab_bounds_d4.py` | 2-layer d4 slab clique-cover ceilings (28) | `slab_bounds_d4_report.json`, `.stdout.log` |
| `slab_mis_exact.py` | exact alpha(Vunion) for all 28 d4 2-layer slabs | `slab_mis_exact_report.json` |
| `slab_mis_d5_exact.py` | exact alpha(Vunion) for d5 2-layer slabs | `slab_mis_d5_report.json`, `.stdout.log` |
| `gao_d4_extract.py` | private-pair census + 1,056,440 gadget evaluations on A108 | `gao_d4_report.json`, `gadget_d4.json`, `.stdout.log` |
| `gao_d4_image_search.py` | full signed-permutation/translation image search for t=6,s=108 | `gao_d4_image_search_report.json` |
| `gao_d4_image_search_t45.py` | sampled isometry image search for t=5,4,3 (found none) | `gao_d4_image_search_t45_report.json`, `.stdout.log` |
| `prepare_gadgets.py` | normalise + verify both d5 gadgets | `gadget_d5_seed.json`, `gadget_d5_canonical.json` |
| `gao_d9_build.py` | heterogeneous Gao d9 witnesses + block checks | `witness_...json`, `gao_d9_report.json` |
| `census_d9.py` | exact 7^9 blocker census (addable/private) | `census_d9_M*.json` |
| `private_gain_scan.py` | private-neighbour grouping + exact 1-for-2 check | `private_gain_scan_M*.json` |
| `verify` run | pinned verifier v1.1.0 | `verifier_report_M39644.json`, `verifier_report_M39652.json`, `.stdout.log` |

`probe_h2.py` is a small reconnaissance script (two-layer induced-graph greedy probe); it did not produce any witness.

## 6. Exact commands (from the agent directory unless noted)

```bash
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP="$ROOT/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
W="$CAMP/runs/round1/pod3_lower_bound/agents/qd-p3-w20"
PY=/opt/homebrew/opt/python@3.15/bin/python3
cd "$W"

CUDA_VISIBLE_DEVICES="" $PY -B -W error clique_covers.py
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u slab_bounds_d4.py > slab_bounds_d4.stdout.log 2> slab_bounds_d4.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u slab_mis_exact.py
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u slab_mis_d5_exact.py > slab_mis_d5_exact.stdout.log 2> slab_mis_d5_exact.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u gao_d4_extract.py > gao_d4_extract.stdout.log 2> gao_d4_extract.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u prepare_gadgets.py > prepare_gadgets.stdout.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u gao_d9_build.py | tee gao_d9_build.stdout.log 2> gao_d9_build.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u gao_d4_image_search.py > gao_d4_image_search.stdout.log 2> gao_d4_image_search.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u gao_d4_image_search_t45.py > gao_d4_image_search_t45.stdout.log 2> gao_d4_image_search_t45.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u census_d9.py witness_qd-p3-w20-hetero-Gao-d9-M39652-canonicalPS.json > census_d9_39652.stdout.log 2> census_d9_39652.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u census_d9.py witness_qd-p3-w20-hetero-Gao-d9-M39644-seed.json > census_d9_39644.stdout.log 2> census_d9_39644.stderr.log
CUDA_VISIBLE_DEVICES="" $PY -B -W error -u private_gain_scan.py witness_qd-p3-w20-hetero-Gao-d9-M39652-canonicalPS.json witness_qd-p3-w20-hetero-Gao-d9-M39644-seed.json > private_gain_scan.stdout.log 2> private_gain_scan.stderr.log

cd "$CAMP"
CUDA_VISIBLE_DEVICES="" $PY -B -W error checks/verify_lower_and_quantum.py \
  --witness "$W/witness_qd-p3-w20-hetero-Gao-d9-M39644-seed.json" \
  --json-out "$W/verifier_report_M39644.json" > "$W/verifier_M39644.stdout.log" 2> "$W/verifier_M39644.stderr.log"
CUDA_VISIBLE_DEVICES="" $PY -B -W error checks/verify_lower_and_quantum.py \
  --witness "$W/witness_qd-p3-w20-hetero-Gao-d9-M39652-canonicalPS.json" \
  --json-out "$W/verifier_report_M39652.json" > "$W/verifier_M39652.stdout.log" 2> "$W/verifier_M39652.stderr.log"
```

### Pinned verifier outcome

Both runs exit 0, `"ok": true`, `"accepted_as_certificate": 1`, all 12 checks per witness pass (schema, uniqueness, bigint shifted-union method, independent direct cyclic-Chebyshev bucketed method, methods agree, exact bound certificate), and `beats_certified_baseline: false`.

## 7. Status summary

- **Best new exact d9 M:** **39652** (witness path above; pinned-verifier accepted; SHA-256 `b2bf4e5c...`).
- **Prior product baseline:** 39636; **best new gain:** +16.
- **Target M>=41455:** **not reached** (1803 short).
- **Baseline-beating witness:** none.
- **Structural ceilings:** exact conditional single-layer ceilings for all 63 layers; exact 2-layer d4 slab alpha(Vunion) ceilings for all 28 slabs; d5 slab MIS rows completed with zero gain; full-fibre and simple domain-wall stitching cannot beat the product without violating the conditional alpha assumptions.
