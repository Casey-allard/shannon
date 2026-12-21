# Pod 3 Round-2 report — reallocated d=6 discrete support (task-31)

- **Campaign:** `2026-12-21_144agent-lower-and-quantum-breakthrough`
- **Timeline:** tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`
- **Pod directory:** `runs/round2/pod3_d6_support/`; protocol `ROUND2_PROTOCOL.md`; roster `ROSTER.json` (headcount **24** = 1 lead `lq-pod3` + the same 23 existing workers `lq-p3-w01..w23`, reactivated; **no new agents spawned**).
- **Machine-readable:** `ROUND2_REPORT.json` (23/23 members complete with `README.md`, `submission.json`, scripts, exact outputs).
- **Input base:** verified Round-1 intermediate record `d=6, M=1120`, `common/base/witness_d6_M1120.json` (copy of Pod1 `lq-p1-w09-d6-M1120-lns-v1`, sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`); also `M=1119` sha256 `53f0c2b0...`. Base re-verified exact by multiple workers and the shared verifier.
- **Target:** any d=6 witness `M>1120` (new intermediate record); corridor threshold **M>=1198** (`3.2589382857... > B=3.2588407547461085`).

## Headline result

**No d=6 witness of size >1120 was found by any worker; best M remains 1120; no baseline-beating witness; no corridor movement.** All 23 agents completed with honest exact/bounded results. The 1120 code is maximal, and exhaustive exact subproblem releases around it show zero gain; bounded stochastic searches (≈0.8M+ LNS/tabu/SA/plateau iterations across workers) also found no size >1120.

Exact arithmetic: `1197*10^96 < 32588407547461085^6 < 1198*10^96` (w01,w17,w23): M=1120 is **78 short** of the d=6 baseline threshold 1198; `1120^(1/6)=3.22257478... < B`. Lift arithmetic for Round 2: a d6 M=1198 factor would give d12 M=1,435,204 > d12 threshold 1,434,689; a d5 M=368 factor would give d10 M=135,424 > 135,093. Sub-baseline factors cannot lift above B (weighted geometric mean; R2-4 kill memo w23).

## Exact structural/negative results around M=1120

- **Base census (w01/w03/w04/w11/w17/w19/w20):** M=1120 exact, maximal (0 addable). Outside blocker-count histogram `c(v)=|N[v]∩S|`: `{1:238, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855, 9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58, 17:32, 18:9, 19:2}`, max 19; sum outside c = 815,360 = 1120*728. 238 private neighbours lie on 234 centres (230 centres own 1, 4 own 2; the 4 pairs are mutually conflicting, so no 1-for-2). 1D layer counts: coord0 `[197,145,208,84,213,122,151]`; other coords near-uniform (~150-168).
- **Single 2D-slice releases (w02):** all 15 coordinate pairs ×49 cells = **735/735** slices solved exactly by both bitset branch-and-bound and HiGHS MILP (status 0), optimum = current slice size in every slice; total gain 0.
- **Single 5D-layer releases (w03):** all 6×7=**42/42** layers solved Optimal by HiGHS MILP (gap 0); optimum = current layer size everywhere; total sum 6720=6×1120. All **234/234** single-point star releases have MIS=1 (max gain 0); even the four 2-private pairs conflict.
- **Exact small-blocker ball exchanges (w04; w11; w19):** all outside vertices with c∈{1,2,3} (6,376 targets; 5,774 distinct blocker sets) have exact free-set `alpha = c` (max gain **0**), cross-checked by exhaustive subset enumeration; c=1 alpha=1 (234 classes), c=2 alpha=2 (1,364), c=3 alpha=3 (4,176). w19 further covers all r=1 (1,120 sets), r=2 (626,640 pairs) and r=3 (233,527,840 triples via signature cases; 51,318 candidates pool>=4 solved exact B&B): max gain 0. w21 independently: k=1 (234 R, max gain 0), k=2 (28,581 R, max gain 0), k=3 not run; w11 same conclusion.
- **Exact slab/slice MILPs (w21):** all 214 fix-3 C7^3 slices with F>r optimal max gain 0; all 233 fix-2 C7^4 slabs with F>r optimal max gain ≤ -4 (0 positive); fix-1 layer probes time-limited; width-2/3 bands scanned only.
- **2x2 block and 3-layer MILPs (w06):** 226/226 consecutive **2×2 block** MILPs optimal with optimum = current occupancy (0 gains); 190/190 restricted band-pool MILPs optimal = current; 219 band-LNS and 669 block-greedy attempts no gain.
- **Exhaustive coordinate-fiber releases (w20):** all nonempty **1D lines** (6,307 blocks; 1,653 exact solves, max pool 6) gain 0; **2D fibers** (13,204 blocks; 4,698 exact solves, max pool 19) gain 0; **3D fibers** (6,402 blocks; 5,121 exact solves, max pool 34) gain 0. w12 similarly: k=2,3,4 fiber/projection releases all exact gains 0 (k=5 pools and 183 timed-out/skipped blocks recorded as blockers). w21's exact small exchanges agree.
- **Restricted full-pool MILP exchange (w13):** P1 (c≤1, 238 pool, 1,358 vars) **INFEASIBLE** for target >1120 (exact, 0.09s); P2 (c≤2, 1,751 pool, 2,871 vars) **INFEASIBLE** (exact, 5.33s); P3 (c≤3, 6,376 pool, 7,496 vars, rows 112,546) TIME LIMIT 60s, no incumbent/dual; P4 built not run; drop-capped k=3 runs inconclusive/time-limit. (Warm-start plain optima 0 for P1/P2 confirm no gain.) w09 exact MILP on M1120 + all c≤1 and M1120 + all c≤2: Optimal 1120.
- **Translation/orbit augmentation (w10):** all **117,649** translations of Z7^6 (exact bipartite-matching union-MIS) have deficiency 0 → `MIS(S∪(S+t))=1120` for every t; all 720 coordinate permutations, all 64 sign flips, and 2,000 sampled full affine monomial elements (`D14^6×S6`) also deficiency 0; private sets under one-codeword removal are cliques of size ≤3. w03 Round-1-style union tests agree.
- **Recombination (w09):** exact pair-union MIS: (1120,1119)→1120, (1120,1118)→1120, (1119,1118)→1119; triple union (1120,1119,1118) Optimal **1022**; union 1119∪1120 has explicit conflict `[0,0,0,1,4,5]` vs `[1,0,0,1,4,5]`; exact MILP on M1120 + c≤2 pool Optimal 1120; 5,000 sampled ball moves exact excess 0; 8 parallel LNS/plateau workers ×300s = **490,432 iterations**, no M≥1121.
- **Subgroup/quotient structured search (w16):** 60 sampled valid order-49 subgroups H≤Z7^6; max quotient independent set 22 cosets → best structured M=**1078** (22×49), both exact methods and shared verifier accepted (sha256 `8776cb72...`); 23 cosets needed for 1127 never reached; order-7 greedy prototypes gave 114/108 cosets (M 798/756) vs 161 needed; base M1120 has no nonzero translation stabilizer. 8×30k local search on best H did not exceed 22.
- **Band MILPs (w05):** 7 of 42 2-layer bands completed; 3 exact optima equal current band size (coord0 {0,1} 342, {2,3} 292, {5,6} 273; status 0 root), 4 time-limited, 35 not completed — **not** all negative proofs.

## Bounded stochastic searches (all positive-checked, none improved M=1120)

| worker | method | effort | best |
|---|---|---|---:|
| w07 | LNS set A (blocker-ball/random-k, sideways) | 6×75s + 4×60s, 125,082 iters, 38,403 accepted | 1120 |
| w08 | LNS set B (destroy 5-100, degree refill, tabu/SA) | 15s seed101, 812 iters (hard-sync bound) | 1120 |
| w09 | 8 parallel LNS/plateau | 8×300s, 490,432 iters | 1120 |
| w14 | SA/tabu with incremental conflict energy | bounded fixed-seed runs (≈571+835 iters) | 1120 |
| w15 | diversified greedy/plateau pool | 3,500 iters (3 seeds), pool 19 codes ≥1100 (max 1120) | 1120 |
| w20 | exact-repair LNS benchmark | 10 steps, rng seed fixed, max_nodes 300k | 1120 |

No witness >1120 was produced; saved valid witnesses are copies of base M=1120 (w07 `12771f82...`, w09/w14 equal base file hash `ed86c4fe...`) or structured M=1078 (w16). w22/w18 verifiers scanned candidates: best valid M=1120, new_intermediate_M>1120=[], baseline_beating=[]. Shared campaign verifier accepted base M=1120 and w16 M=1078.

## Observability / verification / artifacts

- `lq-p3-w22` built d6 exact verifier `d6_verify_r2.py` (two independent exact methods: center-bitset closed-box over 7^6=117,649 cells and literal direct cyclic pairwise; 28/28 selftests; base M1119/M1120 own+shared accepted; scan report `verification_report.json`).
- `lq-p3-w18` canonical registry/hasher `scripts/d6gw.py`: 3 distinct/known d6 witness files at snapshot (M1120 w07 identical set to base, M1120 base, M1119 base); union invalid with explicit conflict; shared verifier 3/3 accepted; 26/26 selftests.
- `lq-p3-w14/w17/w18/w20/w21/w03/w04/w07/w13` each ran the shared `checks/verify_lower_and_quantum.py` on the base M=1120; all report `ok=true`, both methods pass, `beats_certified_baseline=false`.
- Lead artifacts: `ROUND2_PROTOCOL.md`, `ROSTER.json`, `ROUND2_REPORT.md/json`, `common/base/` (M1120, M1119), `common/build_round2_report.py`, `common/lead_lns_d6.py` (lead smoke/bounded LNS; best 1120), `common/lead_subgroup_quotient.py` (written tool, not run due wrap-up).
- `lq-p3-w23` wrote `ROUND2_KILL_MEMO.md` + checks: thresholds d1..24; d6 M1198; products 368^2=135,424 (d10 threshold 135,093) and 1198^2=1,435,204 (d12 threshold 1,434,689); sub-baseline lift closure by geometric mean; no closed bucket 1–37 revived.

## Blockers / honest limits

- Global optimality of `alpha(C7^⊠6)=1120` is NOT claimed; the entire 117,649-variable problem was not solved. Pools c≤1 and c≤2 are exact-infeasible; c=3 (w13) and c=4, all fix-1 C7^5 layer releases, most 2-layer/3-layer/width-2/3 band MILPs, and k≥4 exchanges remain open/time-limited. Stochastic searches are bounded, not proofs.
- Best verified M remains **1120** (intermediate only; Round-1 Pod1 record). No M>=1198; no corridor movement.
- All writes under `runs/round2/pod3_d6_support/`; no git/protected/old paths; no pycache/binaries; all Python pinned; no new agents. Deliverables are ready for Pod6 SYNC_02 audit.
