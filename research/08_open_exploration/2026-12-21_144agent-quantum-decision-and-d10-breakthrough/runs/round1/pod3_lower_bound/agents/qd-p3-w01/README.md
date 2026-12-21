# qd-p3-w01 — Gao-stitching forensics of the d=10 M=134705 seed

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Pod:** Pod 3 (`pod3_lower_bound`), seat **d10** (seat 1/12)
- **Agent:** `qd-p3-w01` (write scope: this directory only; no git, no installs, no spawned agents)
- **Status:** complete — exact computer-assisted forensics; **no new witness, no M>134705, no baseline-beating claim**
- **Headline:** the d=10 **134,705-word** seed is exactly the w07 Gao binary product, is **maximal (0 individually addable points)**, and has **no free cavity cosets** in the first-layer `Z7^5` coset decomposition. Every one of the 16,807 first-layer cosets is completely blocked by neighbour templates. The exact interface map is `interface_map.json`; the only "near cavities" are 4,893 external private neighbours (1 blocker each), and every blocker's private-neighbour group is a clique, so a single-blocker deletion+addition exchange can only be 1-for-1 (net gain 0).

## 1. Environment and exact commands

Pinned interpreter, CUDA hidden, no bytecode (`-B -W error`):

```bash
CAMP="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MY="$CAMP/runs/round1/pod3_lower_bound/agents/qd-p3-w01"
cd "$MY"

# 1) independent two-method re-verification + sha256 + exact baseline comparison
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error reverify_seed.py \
  | tee reverify_seed_stdout.txt

# 2) exact Gao block decomposition of the seed
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_decomposition.py \
  | tee gao_decomposition_stdout.txt

# 3) exact first-layer interface map / cavity analysis
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error interface_analysis.py \
  | tee interface_summary.txt

# 4) shared pinned verifier (run once from campaign root; report copied here)
cd "$CAMP"
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness seeds/d10_M134705.json \
  --json-out "$MY/shared_verifier_report.json" | tee "$MY/shared_verifier_stdout.txt"
```

Wall times on this machine: `reverify_seed.py` ≈ 63 s (Method A 8.1 s, Method B 54.3 s); `gao_decomposition.py` ≈ 2 s; `interface_analysis.py` ≈ 135 s; shared verifier finished in under a few minutes.

Inputs read (read-only prior sources): campaign `seeds/d10_M134705.json`; prior campaign lq-p3-w07 `gadget.json` (copied verbatim here as `gadget_copy.json`, sha256 `d400153de297f61d535ff5fbcd5cabd3ec65cf6d63a647ab375a750c1c98a3c1`), `README.md`, `gao_product.py`; prior `POD_REPORT.md`, round-2 `pod3_d6_support/ROUND2_REPORT.md`. No other new pod outputs were read; no files outside this directory were modified.

## 2. Independent re-verification of the seed (`reverify_seed.py`, `reverify_seed.json`)

- Input file `seeds/d10_M134705.json`: 2,964,267 bytes; **sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`** — matches the expected value and the prior w07 materialized witness copy.
- Witness schema fields: `kind=discrete_z7`, `d=10`, `claimed_M=134705`, `len(points)=134705`, all coordinates integers in `0..6`, all points distinct (`unique=134705`).
- **Method A — big-integer grid bitset**: bit `sum_j x_j 7^j` in a `2^(7^10)`-bit big integer; the occupied set is shifted by every nonzero displacement in `{-1,0,+1}^10` via exact cyclic base-7 digit shifts; a conflict exists iff the shifted union intersects the occupied set. Result: **no conflict** (`False`), 8.1 s. Six calibration fixtures (including wrap-around-only conflicts) pass.
- **Method B — direct cyclic pair check**: points sorted by the first `k=6` coordinates; for each query point all `3^6=729` cyclic neighbouring prefix keys are looked up and every candidate is tested with the literal cyclic Chebyshev condition `min(|dx|,7-|dx|) <= 1` in all 10 coordinates (numpy int64, exact; no bitmask). Result: **no conflict** (`False`), 54.3 s; same six fixtures pass.
- Verdict: `verified` (structurally valid; zero conflicts by both methods; methods agree).
- Shared verifier `checks/verify_lower_and_quantum.py --witness seeds/d10_M134705.json`: `ok=true`, `accepted=true`, `status=verified`, 1/1 checks passed, `beats_certified_baseline=false`, bound certificate `minimal_integer_M_to_beat_baseline=135093` (`shared_verifier_report.json`).
- Extra reproducible digests: `points_sha256_uint8_rowmajor` and `sorted_base7_ids_sha256` are in `reverify_seed.json`.
- Exact baseline comparison (pure integers): `134705 * 10^160 < 32588407547461085^10`; **beats_baseline = False**; minimal integer M at d=10 is **135,093**; shortfall **388**; `134705^(1/10) = 3.2579046656150562719779611161966063199472844 < 3.2588407547461085`.

## 3. Exact Gao decomposition (`gao_decomposition.py`, `gao_decomposition.json`)

The gadget copy was re-checked independently: `I` independent size 367, `R`/`Q` size 4 disjoint, `PH`/`PV` independent complementary transversals (`R==PH`, `Q==PV` as sets), `X` independent size 367, `X0/XH/XV` partition `X` with sizes 349/9/9 and the defining `N(PH)/N(PV)` relations, `X∩I=∅`, gadget-file `checks` all true.

Seven blocks, exact disjoint union equal to the seed set (symmetric difference 0):

| block | factors | size |
|---|---|---:|
| `B1xB2` | 363 × 363 | 131,769 |
| `R1xX2^0` | 4 × 349 | 1,396 |
| `PH1xX2^H` | 4 × 9 | 36 |
| `PV1xX2^V` | 4 × 9 | 36 |
| `X1^0xR2` | 349 × 4 | 1,396 |
| `X1^HxP2^V` | 9 × 4 | 36 |
| `X1^VxP2^H` | 9 × 4 | 36 |
| **sum** | | **134,705** |

Every block is a Cartesian product of independent sets and all 21/21 block pairs are separated in the first or second coordinate (factor independence and cross-block separation re-verified exactly). Lemma-1 profile arithmetic: `(367,4,367,349,9,9)` squared `= (134705,2792,134689,122125,6282,6282)`.

## 4. First-layer interface map (`interface_map.json`, 4.4 MB)

Encoding: first-layer coset `c ∈ Z7^5` consists of `{c} × Z7^5`; `coset_id = sum_j c_j 7^(4-j)` (C-order, 0..16806); `point_id = coset_id*16807 + inner_id`. `coset_table.rows` has one row for every one of the 16,807 cosets with `[coset_id, coords, class, signature_index, min_blocker_count, b1_positions_including_seed_self, private_neighbor_count_external, allowed_inner_word_count, occupancy]`.

### 4.1 Occupancy of the 16,807 first-layer cosets

- Occupied cosets: **738**; empty cosets: **16,069**.
- Occupancy histogram `count -> #cosets`: `0:16069, 4:367, 9:4, 358:4, 363:363`. Sum `=134,705`.
- First-layer prefix set `= I ⊔ X ⊔ Q` (disjoint), sizes `367 + 367 + 4 = 738`. The first factor `I` uses 367 cosets; the translated auxiliary code `X=I+c` uses 367 more; the four private-neighbour words `Q` appear as four additional prefixes.
- Classes (exact lists in `first_layer_partition.cosets_by_class` and `inner_set_by_class`):

| class | #cosets | occupancy per coset | inner set `S_c` |
|---|---:|---:|---|
| `core_full_B363` | 363 | 363 | `B = I\R` |
| `core_large_R358` | 4 | 358 | `X0 ∪ XH` |
| `stub_Q9` | 4 | 9 | `XV` |
| `stub_X0_4` | 349 | 4 | `R` |
| `stub_XH_4` | 9 | 4 | `Q` |
| `stub_XV_4` | 9 | 4 | `R` |
| `empty` | 16,069 | 0 | `∅` |

Classification convention: "full" = large core-loaded cosets (occupancy ≥358: 367 cosets); "partial/stub" = routed stubs with 4 or 9 points (367 cosets); "empty" = 0 points (16,069 cosets). No coset is literally `7^5`-filled, and every coset is closed/saturated under single-word additions (Section 4.4).

### 4.2 Routed families vs pure Cartesian product `I×I`

- `|I×I| = 367^2 = 134,689`.
- `S ∩ (I×I) = B1×B2`, size **131,769**.
- `S \ (I×I)`: **2,936 routed points**; `(I×I) \ S`: **2,920 omitted pure-product points** (`B1×R2: 1452`, `R1×I2: 1468`).
- Net gain: `2936 − 2920 = 16`, hence `134,705 = 134,689 + 16`. There are **not** 16 routed points; the routed families contain 2,936 points, replacing 2,920 pure-product points. Full point list: `routed_points.json` (2,936 rows with block tag).

| routed block | points outside `I×I` | first-layer cosets touched | coset classes |
|---|---:|---:|---|
| `R1xX2^0` | 1,396 | 4 | `core_large_R358` (R) |
| `PH1xX2^H` | 36 | 4 | `core_large_R358` (R) |
| `PV1xX2^V` | 36 | 4 | `stub_Q9` (Q) |
| `X1^0xR2` | 1,396 | 349 | `stub_X0_4` (X0) |
| `X1^HxP2^V` | 36 | 9 | `stub_XH_4` (XH) |
| `X1^VxP2^H` | 36 | 9 | `stub_XV_4` (XV) |
| **total** | **2,936** | **375 distinct** (4+4+349+9+9) | 371 of them outside `I` |

### 4.3 Inner-layer templates and blocker signatures

Six neighbour templates (prefix class → inner set, closed-neighbourhood size in `Z7^5` out of 16,807):

| template | inner set | `|N_inner(S_t)|` | complement |
|---|---|---:|---:|
| `B363` | `B` (363) | 16,799 | 8 (`R∪Q`) |
| `R358` | `X0∪XH` (358) | 16,790 | 17 |
| `Q9` | `XV` (9) | 1,834 | 14,973 |
| `X0_4` | `R` (4) | 940 | 15,867 |
| `XH_4` | `Q` (4) | 936 | 15,871 |
| `XV_4` | `R` (4) | 940 | 15,867 |

For a coset `c`, its signature is the set of templates that occur among the 243 first-layer neighbours of `c` (closed `L∞` ball radius 1). There are **25 distinct signatures**; `blocker_signatures.signatures` lists each signature's coset ids, count, and the inclusion-minimal template subfamilies whose neighbourhood masks cover all 16,807 inner words (e.g. `['B363','X0_4']`, `['B363','XH_4']`, ...). All 25 signatures cover `Z7^5` completely.

### 4.4 Cavities and addable points (exact)

For `(c,w) ∈ Z7^10`, the number of seed blockers is
`b(c,w) = Σ_t n_t(c) g_t(w)`, where `n_t(c)` counts type-`t` neighbour cosets of `c` and `g_t(w)=|N_inner(w) ∩ S_t|` (all integer arrays; 908 distinct neighbourhood-weight rows).
A word `(c,w)` can be added to `S` with 0 conflicts iff `b(c,w)=0`.

- Allowed mask per coset computed exactly as `FULL & ~OR_{t present at c} tmask[t]` for all 16,807 cosets: **sum of allowed counts = 0**; histogram `allowed_counts_per_coset: {0: 16807}`.
- **Uncovered positions (b=0, individually addable): 0.** `single_addable_points=[]`, `is_maximal=true`.
- **Free cavity cosets: 0.** `free_cavity_cosets=[]`, `candidate_cavities_ranked_by_potential_size=[]`.
- **Maximum number of pairwise-compatible addable points: 0.**
- Every one of the 16,807 cosets is saturated: the only allowed second-layer subset with the seed fixed is `T=∅`.
- Independent confirmation via blocker counts over all 25 signatures: `min_b` over inner words is `>=1` for every coset. Min-blocker histogram over cosets: `1:744, 2:375, 3:2378, 4:4483, 5:3905, 6:3299, 7:1336, 8:273, 9:13, 10:1`.

### 4.5 Near cavities: private neighbours and one-blocker-release analysis

- **Private neighbours** = outside vertices `x∉S` with `|N(x)∩S|=1`. Total **4,893**, held by **4,863** blocker centres (4,834 groups of size 1, 28 of size 2, 1 of size 3). The remaining 129,842 seed points have no external private neighbours.
- Every seed point also has `b=1` trivially (it is its own unique blocker: `|S|=134,705` self positions). Those are excluded from the 4,893; raw `b=1` count is `134705+4893=139598`.
- **All external private-neighbour groups per blocker are cliques**: `(group size, alpha, conflict edges)->#groups = (1,1,0)->4834, (2,1,1)->28, (3,1,3)->1`. Hence removing one blocker can allow at most one private word to be added: **1-for-1 swaps exist (4,893 of them) but max gain from a single-blocker deletion exchange is 0**.
- **726 cosets contain external private positions** (363 `B363`, 4 `R358`, 4 `Q9`, 349 `X0_4`, plus **6 empty cosets**; ranks in `cavity_analysis.near_cavities_ranked_by_private_positions`, counts: `1:31, 3:336, 4:351, 8:1, 334:2, 352:4, 366:1`). The six empty near-cavity cosets are:
  - `(5,3,0,0,5)` id 13039 — 366 private positions;
  - `(5,2,1,5,4)` id 12779 and `(6,5,1,0,4)` id 16174 — 334 each;
  - `(5,3,0,6,5)` id 13081 — 8;
  - `(5,2,1,4,4)` id 12772 and `(6,5,1,6,4)` id 16216 — 4 each.
  Each is still blocked (`b>=1` everywhere); those positions become addable only after deleting their unique blocker (1-for-1 swap, no size gain).
- `private_neighbors.json`: all 4,893 rows `[coset_id, inner_word_id, blocker_point_id, point_id]`. 12 randomly sampled rows were additionally verified by direct enumeration of the full `3^10` neighbourhood (`cnt=1`, blocker matches, `x∉S`).

## 5. Honest limitations / hand-off

- No witness with `M>134705` was found; no baseline-beating witness was produced; no new record is claimed. The best object remains the verified input seed (d=10, M=134,705, root `3.2579046656150563... < B=3.2588407547461085`, 388 short of the 135,093 threshold). Per the lead's note, w02's M=134,753 is a recovery/equal of the prior BPZ record, not a new world record and not our artifact.
- The cavity statement is exact for **single-word additions with the seed fixed**; we did not run a joint multi-point exchange MILP. The interface map nevertheless gives the cavity-MILP/outer-code workers the exact templates, blocker signatures and near-cavity private positions; any gains must come from multi-point exchanges / different outer codes, since 0- and 1-blocker releases give zero gain.

## 6. Files

| file | description |
|---|---|
| `reverify_seed.py` / `reverify_seed.json` / `reverify_seed_stdout.txt` | two-method exact re-verification, sha256, exact baseline integer comparison |
| `gao_decomposition.py` / `gao_decomposition.json` / `gao_decomposition_stdout.txt` | gadget recheck, 7-block exact decomposition, profile arithmetic |
| `interface_analysis.py` / `interface_map.json` / `interface_summary.txt` | exact first-layer interface map (4.4 MB JSON) |
| `private_neighbors.json` | 4,893 external private neighbours with unique blocker ids |
| `routed_points.json` | 2,936 routed points outside `I×I` with block tags |
| `gadget_copy.json` | verbatim read-only copy of prior w07 gadget.json (sha256 `d400153d...`) |
| `shared_verifier_report.json`, `shared_verifier_stdout.txt`, `shared_verifier_stderr.txt` | pinned campaign verifier output (`verified`) |
| `hashes.txt` | sha256 of every deliverable script/output |
| `submission.json` | machine-readable submission |

Key output hashes: `interface_map.json` `94fc664193b7109cb748df67f5887207f3c9c6fe45d96afd8954116a9ab3bb86`; `private_neighbors.json` `1fe9bbdebfe13c76fd97e6d605bd8e047d89afb725208b814cf1af856341e318`; `routed_points.json` `691c9a7e5efea29eb907e684c0821fff861de4690021325834ce7d378eed5e82`; full list in `hashes.txt`.
