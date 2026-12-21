# qd-p3-w15 — Round 2: multi-layer / union / overlap / block-exchange constructions in Z7^10

- **Agent:** `qd-p3-w15` (Pod 3 `pod3_d10_push`, Round 2; all Pod-3 seats redirected to d=10)
- **Round-2 assignment:** unions of shifted Gao products and partial overlaps, heterogeneous pairs of d5 gadgets/codes, mixing canonical-PS with w07/other codes, 3-layer decompositions of 5+5 (layer splitting), and stitching two d10 codes by exchanging blocks. Search for any d10 witness `M>134753`; record exact ceilings of the families tried.
- **Environment:** every Python run `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no new agents, no git, no installs, no writes outside this round-2 agent dir. Round-1 dirs read-only.
- **State inputs:** best valid d10 witness `M=134753` (canonical PS, `runs/round1/.../qd-p3-w02/witness_d10_M134753_canonicalPS.json`), seed `M=134705` (`seeds/d10_M134705.json`), and `M=134714` alternate w09 witness (`qd-p3-w09/qd-p3-w09-discrete-d10-M134714-v1.json`). Baseline threshold at d10 is **135093**.

## Headline result (honest)

**No witness with `M>134753` was found in any family tried; no baseline-beating witness and no corridor movement.**

| family | exact result / ceiling | beats 134753? | beats baseline 135093? |
|---|---:|---:|---:|
| point-level unions of d10 codes (tested pairs/shifts, exact bipartite matching) | max **134753** (all defects 0) | no | no |
| whole-block exchange stitching of any pair among canonical/seed/alternate d10 codes | max **134753** | no | no |
| heterogeneous Gao pairs over 21 known d5 codes + canonical X5 profile | max **134753** (canonical self); best mixed different-code **134729**; global `t≤12,s≤367` ceiling **134833** | no | no |
| 3-layer Gao decomposition / drop-one-layer or drop-one-block refill with full blocks of another code | drop-layer max **133237**, drop-block max **134669**; full layer sizes exact | no | no |
| private-neighbour Hall obstruction on union shifts of seed | 4893 private neighbours in 4863 clique groups; no degree-1 Hall obstruction; matching defects 0 | no | no |

All exact arithmetic; no floating point used for any record claim. Since no candidate exceeded 134753, no new pinned-verifier claim is made in Round 2.

## Exact commands

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_inventory.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_union_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_block_stitch.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_hetero_pairs.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_layers_split.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 06_private_hall.py
```

Captured outputs are in `logs/` and `outputs/`.

## 1. Inventory and exact audit (`01_inventory.py`, `outputs/inventory.json`)

| code | M | exact independence | canonical points sha256 (prefix) |
|---|---:|---|---|
| canonical PS d10 (w02) | 134753 | true | `24a219be5ea23cee` |
| seed w07 d10 | 134705 | true | `249991b5c42c406c` |
| alternate w09 d10 | 134714 | true | `ca5b8204f869db7c` |
| w03 canonical d10 | 134753 | true | `557309ad5961f12c` |
| pure RS d10 | 134689 | true | `9195a97adb6fd89a` |

The 21 distinct d5 M367 codes from read-only round-1 `qd-p3-w09/prior_codes_census.json` are loaded as the d5 code catalogue (points, private-pair counts and hashes recorded in `inventory.json`).

## 2. Unions of shifted Gao products / partial overlaps (`02_union_search.py`, `outputs/union_search.json`)

For independent `A,B⊂Z7^10`, every common point is isolated in the conflict graph; conflicts only occur between `A\B` and `B\A`, so
`α(A∪B) = |A∩B| + |A\B| + |B\A| − ν`, where `ν` is the exact maximum bipartite matching (Kőnig) of the conflict graph. This is a complete exact maximum independent set of the *full union*, hence an upper bound on every partial overlap/subset union of those two codes. Conflicts were enumerated exactly by base-7 prefix bucketing plus int64 cyclic coordinate tests, then matched with SciPy/HiGHS `maximum_bipartite_matching`. Every tested union had **matching defect 0** (the smaller side saturates), so its α equals the larger operand.

| job | α(A∪B) | common | conflict edges | max matching | defect | seconds |
|---|---:|---:|---:|---:|---:|---:|
| `CA_vs_CB_shift0` (canonical PS vs seed, unshifted) | **134753** | 100 | 3,712,226 | 134605 | 0 | 88.56 |
| `CA_vs_CB_shift1` (seed shifted +e0) | **134753** | 10 | 3,884,171 | 134695 | 0 | 195.67 |
| `CA_vs_CB_shift_second` (seed shifted +e5) | **134753** | 10 | 3,884,081 | 134695 | 0 | 174.43 |
| `CA_vs_CC_shift0` (canonical PS vs alternate 134714) | **134753** | 100 | 3,759,576 | 134614 | 0 | 171.65 |
| `CB_vs_CC_shift0` (seed vs alternate) | **134714** | 127449 | 38,086 | 7256 | 0 | 2.16 |
| `CA_vs_swapCA` (swap the two d5 blocks of canonical) | **134753** | 134033 | 3,591 | 720 | 0 | 0.72 |
| `CA_vs_swapCB` (canonical vs block-swapped seed) | **134753** | 100 | 3,712,222 | 134605 | 0 | 132.49 |
| `CA_vs_CA_shift1` (canonical PS vs itself shifted +e0) | **134753** | 0 | 551,107 | 134753 | 0 | 81.89 |

(`CA=canonical PS 134753`, `CB=seed 134705`, `CC=alternate w09 134714`; `shift_pts` translates the second operand mod 7 coordinatewise.) The canonical PS code is nearly block-swap symmetric: 134033/134753 points fixed by the swap, and the union with its swap is still 134753.

**Ceiling for tested union family:** max α = **134753**, with 0 defect on all 8 exact union computations. No partial-overlap subset of a tested union can exceed that exact α. Exhaustive search over all `7^10=282,475,249` translations was **not** run; tested shifts are recorded in `logs/02_union_search.log` and `outputs/union_search.json`.

**Why matching defects 0 is expected (private-neighbour structure; `06_private_hall.py`, `outputs/private_hall.json`).** From read-only round1 `qd-p3-w01/private_neighbors.json`, the seed d10 code has 4893 private neighbours grouped by 4863 blocker centres: group sizes `{1: 4834, 2: 28, 3: 1}`; every same-centre group is an exact clique (`nonclique_pairs=0`). Hence any independent set (e.g. a translate `A+t`) can contain at most one member of each private group; degree-1 right vertices in the union conflict graph have distinct singleton neighbourhoods, so degree-1 vertices alone cannot create a Hall-deficient matching. This is a structural explanation, not a proof that all 7^10 shifts have defect 0.

## 3. Block-exchange stitching of two d10 Gao codes (`03_block_stitch.py`, `outputs/block_stitch.json`)

Each d10 Gao product is a union of 7 Cartesian blocks `A_i×C_i` in `Z7^5×Z7^5`. Two blocks from different codes are compatible iff `cross_indep(A_i,A_j)` in the first d5 block OR `cross_indep(C_i,C_j)` in the second block. For every pair among canonical PS, seed w07, and alternate code `26172…` we computed the exact 7×7 compatibility matrix and the exact maximum-weight selection over all subsets of the 14 full blocks (brute force over `2^7` subsets of code-1 blocks, taking all compatible positive-weight code-2 blocks).

| code pair | best full-block stitching weight |
|---|---:|
| canonical PS × canonical PS | **134753** |
| canonical PS × seed w07 | **134753** |
| canonical PS × alternate 26172 | **134753** |
| seed w07 × seed w07 | 134705 |
| seed w07 × alternate 26172 | 134714 |
| alternate 26172 × alternate 26172 | 134714 |

Best overall = **134753** (just keep the canonical PS code; no foreign full block is compatible with the canonical `B×B` block, whose weight is 128881, and dropping any canonical block never recovers its weight from compatible foreign blocks). **Exact whole-block stitching ceiling: 134753.** Partial sub-block exchanges are not covered by this ceiling.

## 4. Heterogeneous d5 gadget/code pairs (`04_hetero_pairs.py`, `outputs/hetero_pairs.json`)

Using the read-only round-1 `qd-p3-w09/code_gadget_analysis.json` exhaustive catalogue of valid partial orientations × own-code translations for the 21 distinct d5 M367 codes, plus the non-translate canonical X5 profile `(367,8,367,322,26,19)`, we recomputed
`M=(367−t1)(367−t2)+t1 s2+s1 t2` over all 149 distinct gadget-type entries, ordered pairs, including ordered pairs of different codes.

- **Global best:** canonical PS self-pair `t1=t2=8, s1=s2=367` → **134753**.
- **Best pair with two different d5 codes:** alternate `26172…` `(t=5,s=367)` × canonical PS X5 strong gadget `(t=8,s=367)` → **134729** (= `367² + 5·8`), below canonical self 134753.
- **Best catalogued pair overall (any codes):** 134753; all other pairs ≤134729.
- **Trivial exact ceiling over all 21 known d5 codes:** every code has at most 12 private pairs (`t≤12`, from the census), and `s≤367`, so `M ≤ 367² + 12² = 134833 < 135093` (260 short of baseline; 80 above the achieved 134753). Thus no heterogeneous pair of the known d5 code/gadget catalogue can reach the baseline threshold; reaching 135093 by a binary Gao product would need `t1·t2 ≥ 404` (e.g. `t≥21` symmetric), far outside the catalogue.

## 5. 3-layer decompositions and layer splitting (`05_layers_split.py`, `outputs/layers_split.json`)

Gao product `I12 = (B1×B2) ∪ A_H ∪ A_V` has three layers; sizes are exact:

| code | profile `(a,t,s,o,h,v)` | L0=B1×B2 | LH routed H | LV routed V | total |
|---|---|---:|---:|---:|---:|
| canonical PS | `(367,8,367,322,26,19)` | 128881 | 2936 | 2936 | **134753** |
| seed w07 | `(367,4,367,349,9,9)` | 131769 | 1468 | 1468 | **134705** |
| alternate 26172 | `(367,5,367,345,14,8)` | 131044 | 1835 | 1835 | **134714** |

Each routed layer splits into 3 Cartesian blocks (7 blocks total). For every ordered pair of codes we computed the best result of dropping one whole layer or one whole block of code 1 and refilling with all compatible full blocks of code 2:
- max drop-one-layer refill total: **133237** (below 134753);
- max drop-one-block refill total: **134669** (below 134753).

The canonical PS d10 code has 710 occupied first-d5 cosets with fibre-size histogram `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}` (total 134753), consistent with round-1 `qd-pod3` analysis. **Exact ceiling for whole-layer / whole-block splitting and exchange: 134753**; partial sub-block/sublayer surgery was not exhaustively solved.

## 6. Structural conclusions / honest limits

- No tested union, block stitching, heterogeneous Gao pair, or whole-layer split exceeded 134753; the best d10 code remains canonical PS 134753 (340 short of 135093).
- All exact ceilings here are for the stated finite families (tested union shifts, whole-block stitching, catalogued d5 gadget types, whole-layer/drop-block refills). They do **not** prove global `α(C7^{⊠10})=134753`; global MILP/cavity and exhaustive 7^10 translation/partial-block searches remain open.
- No new witness >134753 was produced, so no pinned-verifier claim is made in Round 2. (Round-1 d11 M=411232 witness and the round-1 pending-verifier note are in the read-only round-1 directory.)
- All writes are under `runs/round2/pod3_d10_push/agents/qd-p3-w15/`; no `__pycache__`/`.pyc`/binaries left.

## Artifacts

Scripts: `common.py`, `01_inventory.py`, `02_union_search.py`, `03_block_stitch.py`, `04_hetero_pairs.py`, `05_layers_split.py`, `06_private_hall.py`.
Outputs: `outputs/inventory.json`, `outputs/union_search.json`, `outputs/block_stitch.json`, `outputs/hetero_pairs.json`, `outputs/layers_split.json`, `outputs/private_hall.json`.
Logs: `logs/01_inventory.*`, `logs/bench_kprefix.*`, `logs/02_union_search*.log`, `logs/03_block_stitch.*`, `logs/04_hetero_pairs.*`, `logs/05_layers_split.*`, `logs/06_private_hall.*`, `logs/bench_union_CA_CB.*`.
