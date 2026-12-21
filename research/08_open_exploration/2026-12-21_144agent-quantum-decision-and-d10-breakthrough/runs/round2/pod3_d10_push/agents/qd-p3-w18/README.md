# qd-p3-w18 — Round-2 large-neighbourhood exact-repair search on d=10 M=134753

- **Agent:** `qd-p3-w18` (Pod 3 `pod3_d10_push`, Round 2; all Pod 3 seats reallocated to d=10)
- **Timeline:** tree `tree-a7e8c2de89848c9d`; delegated by `qd-pod3`; root `lead`.
- **Status:** `computer-assisted (exact arithmetic) + bounded heuristic large-neighbourhood search` — **no new witness, no improvement over M=134753, no baseline beat.** Best exact d=10 code remains the canonical-PS witness **M=134,753** (340 short of the target 135,093).
- **Write scope:** only this round-2 directory. Round-1 dirs and inputs read-only; no agents/git/installs/protected paths. All Python pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` with `CUDA_VISIBLE_DEVICES=""`; no `__pycache__`/binaries.
- **Input:** `input/witness_d10_M134753_canonicalPS.json` (copy of round-1 `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`, SHA-256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`).

## 1. Subtask and result in one paragraph

Assignment: large-neighbourhood exact-repair search on the 134,753 canonical-PS witness — drop k cosets/fibres/blocks (k=1,2,3,…), recompute allowed sets with **corrected** exact bitsets, refill with exact MIS/MILP/greedy, accept net-positive moves, iterate tabu/plateau; focus on size-359/367 fibres and the 4 size-358-type open masks; test coset exchanges between supports.  I built an exact 16807-bit fibre library (`scripts/d10lib.py`: no packed-column indexing bug is possible; all allowed/forbidden masks are Python integer bit operations on precomputed exact `{0,±1}^5` neighbourhood masks), re-verified the 134,753 witness exactly (0 conflicts; 710 used first-layer cosets; histogram `{8:335,19:3,26:5,341:5,348:3,359:327,367:32}`), and ran three exact/bounded repair searches.  **No net-positive move was found; M remains 134,753.**  The search produced new structural exact facts: (i) every large fibre is a 367-code minus an independent set `R` (`allowed = Z7^5 \ N[R]`, `|F|+|R|=367`), so improving a large fibre implies an independent set of size ≥368 in `C7^5` (d5-record level; consistent with the kill-list that this is not re-polished); (ii) the c=1 shell around the first-layer support is completely covered (0 single-addable points, matching round 1); (iii) all 16,097 unused first-layer cosets were screened for support exchange and none yields a positive exchange (only 4 exclusive-release pairs; best lower-bound gain 0); (iv) for 300/327 size-359 fibres, all R-subset large-neighbourhood moves (drop subsets of their 8-neighbours, add subsets of `R`, exact/greedy refill) gave best gain **−16**, zero positive (836 candidate moves); the remaining 27/327 were not reached at the round-2 checkpoint.  These are honest negatives, not global optimality claims.

## 2. Exact structural facts (captured)

### 2.1 Fibre census and exact validity (`outputs/lib_selftest.log`, `outputs/structure_analysis.json`)

- M = 134,753; used first-layer cosets = 710; fibre histogram `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`.
- Exact validity check (`d10lib.check_fibres_exact`): every fibre independent in `C7^5`; every adjacent first-layer pair cross-independent; result `{"ok": true, "used_cosets": 710, "M": 134753}`.
- First-layer adjacency among the 710 used cosets: **2014 edges**; degree histogram `{0:32, 2:2, 3:11, 4:35, 5:177, 6:250, 7:168, 8:25, 9:10}` (median 6, max 9). Neighbour-size structure is hierarchical:
  - size 359 (327 cosets): neighbours are **only** size-8 fibres (1952 directed pairs);
  - size 8 (335 cosets): neighbours `{359:1952, 26:13, 341:18, 348:17, 19:3}`;
  - size 367 (32 cosets): degree 0 — completely isolated first-layer cosets, `allowed = whole Z7^5`;
  - 341↔{8:18, 26:5}; 348↔{8:17, 19:3}; 19↔{8:3, 26:3, 348:3}; 26↔{8:13, 19:3, 341:5}.

### 2.2 Single-fibre refill: interior/R theorem (`outputs/structure_analysis.json`)

For a coset c, `allowed(c) = complement of OR_{c'∈N(c)} dilation(F_{c'})`
(from exact bitsets; `dilation` is closed `{-1,0,1}^5` box).  Its complement
`forbidden = Z7^5 \ allowed` equals `N[R]` for an independent set R contained
in the "interior" `{b : N[b] ⊆ forbidden}`.  Greedy independent subsets of the
interior gave exactly:

| fibre size s | allowed size | interior size | independent R found (r) | s+r |
|---:|---:|---:|---:|---:|
| 341 (5 cosets) | 11619 | 44 | 25 (one), 26 (others) | 366/367 |
| 348 (3 cosets) | 12531 | 33 | 19 | 367 |
| 359 (327 cosets) | 14123 (44), 14414 (29), 14636 (56), 14981 (198) | 16, 13, 11, 8 | 8 | **367** |
| 367 (32 cosets) | 16807 | 0 | 0 | 367 |

Consequence: for every `Y ⊆ allowed(c)` independent, `Y ∪ R` is independent in
`C7^5` (R is not adjacent to allowed cells by `N[R] ⊆ forbidden`), hence
`|Y| ≤ α(C7^5) − |R|`.  If `α(C7^5) = 367` (best known; not proved here, only
`≤ θ(C7)^5 < 402`), then no single-fibre refill can exceed the current size,
and any gain would construct an independent set of size ≥368 in `C7^5`.  For
the 32 isolated 367-fibres `allowed = Z7^5`, so refill gain is exactly a d5
record attempt; per the campaign kill-list this was not polished.  Small
cosets: exact sampled refills (one per size class) gave `α(allowed)=8,19,26`
equal to the old fibre sizes; all-class exact small refill was not rerun in
round 2 (round-1 lead analysis records allowed sizes 16/28/43).

### 2.3 Support exchange between cosets (`outputs/structure_analysis.json`)

For every one of the 16,097 **unused** first-layer cosets x, the active
neighbour fibres' dilations cover all cells (`cover_fail = 0`, matching 0
single-addable points).  For each unused x and each active neighbour c, the
exclusive cells released by dropping c are
`dil(F_c) \ OR_{d∈N(x)\{c}} dil(F_d)`.  Exact scan over all x:
- **only 4 nonzero exclusive pairs** among all unused cosets;
- released masks: 2 of size 8 (greedy/exact MIS = 8; dropping the corresponding
  8-fibre gives gain **0**), 2 of size 18 (MIS lower bound 11; dropping the
  covering 359-fibre gives gain −348);
- `best_gain_lb = 0`; **no positive single-coset exchange**.

### 2.4 R-subset large-neighbourhood moves around size-359 fibres

Move family: for a 359-coset c, take an independent `R ⊆ interior` of size 8
with `S = F_c ∪ R` a 367-code; choose a drop set D ⊆ N(c) of 8-neighbours and
add `R' = {r ∈ R : all neighbours covering r are in D}` to c; refill dropped
8-neighbours with exact MIS (≤42 allowed cells, branch-and-bound) or greedy
MIS after removing dilation(S) and compatibility with other refills; check
exact validity of the merged code.

- `scripts/r_extension_search.py` (`outputs/r_extension_search.json`): scans
  all 327 size-359 fibres with random independent R candidates and full-R
  extension; 0 candidates with net gain >0; `n_positive=0`.  Detail on sample
  coset 9261 (all 6 adjacent 8-fibres each conflict with all 8 points of R):
  dropping a single 8-neighbour alone frees allowed=16 and refills to exact
  α=8 (gain 0); dropping all 6 and refilling with full S gives allowed=0 in all
  six slots (new total 367 vs old 407).  Adding t R-points with all six
  dropped gives exact refill α = 8−t in each slot (t=1,2,4,8 tested:
  α=7,6,4,0), total `(359+t)+6(8−t) = 407−5t ≤ 407`.
- `scripts/rs_subset_search.py` (`outputs/rs_subset_search.partial.json`,
  `outputs/rs_subset_search_stdout.log`): exhaustive over computed candidate D
  subsets for 300/327 size-359 fibres (checkpoint at lead wrap-up; 27 remain):
  **836 candidate moves, 0 positive, best gain −16** (best record c=3043,
  t=8, D=[340,2756,2743], old total 383, new 367).  The script is runnable and
  writes the final JSON when completed.

## 3. Honest limitations / not claimed

- **No new witness; M=134753 unchanged; target 135093 (340 gap) not reached.**
  No baseline-beating witness exists in this dir.
- Single-fibre no-gain is **conditional** on `α(C7^5) ≤ 367`; only the d5
  upper bound `α(C7^5) ≤ θ(C7)^5 ≈ 401.94` is proved in the literature and no
  global optimality of 367 is claimed.
- General k≥2 joint drop-and-refill MILPs over arbitrary allowed sets
  (simultaneously dropping adjacent large cosets without restricting to
  `R`-subset extension) were **not** completed; only the R-subset family
  above (300/327 fibres) and all single-coset refills/support exchanges were
  screened.  No global optimality of 134753 is claimed.
- Heuristic refills (greedy MIS on larger allowed sets) are lower bounds, not
  exact optimum certificates; exact branch-and-bound was used only for small
  allowed masks (≤42 cells).

## 4. Exact commands

```bash
cd runs/round2/pod3_d10_push/agents/qd-p3-w18
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/d10lib.py 2>&1 | tee outputs/lib_selftest.log
$PY -B -W error scripts/analyze_structure.py 2>&1 | tee outputs/analyze_structure_stdout.log
$PY -B -W error scripts/r_extension_search.py 2>&1 | tee outputs/r_extension_search_stdout.log
$PY -B -W error scripts/rs_subset_search.py 2>&1 | tee outputs/rs_subset_search_stdout.log
```

## 5. Files

`README.md`, `submission.json`, `input/witness_d10_M134753_canonicalPS.json`,
`scripts/d10lib.py`, `scripts/analyze_structure.py`,
`scripts/r_extension_search.py`, `scripts/rs_subset_search.py`,
`outputs/lib_selftest.log`, `outputs/structure_interior.log`,
`outputs/structure_analysis.json`, `outputs/analyze_structure_stdout.log`,
`outputs/adjacency_used.json`, `outputs/r_extension_search.json`,
`outputs/r_extension_search_stdout.log`,
`outputs/rs_subset_search.partial.json`, `outputs/rs_subset_search_stdout.log`.
