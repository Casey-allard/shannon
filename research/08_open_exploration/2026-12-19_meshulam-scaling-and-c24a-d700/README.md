# Meshulam-star scaling and Cycle 24-A d=700 primal push

| Field | Value |
| :--- | :--- |
| Status | **closed — Side B produced a new rigorously replayed d=700 world record; Side A reproduced n=2 and reached no n=3 result** |
| Started | 2026-12-19 |
| Question | Does the star-strategy Meshulam lower bound climb with n on C7^n? Can a Cycle 24-A engine/donor pass improve the C23 d=700 record? |
| Builds on | Cycle 23 `joint_physical_c23.json` / `RESEARCH_DECISION.md`; Meshulam game definition; prior 500,650,591-pair audit |

## Headline

- **Side B: NEW d=700 RECORD.** Cycle-24-A C++ engine pass from the C23 state, then one
  Dinic cross-book donor win `shared9 -> H[9,155,15,0]`, produced
  **root `3.258840754748926697751510405924`** (old C23
  `3.258840754746108517194270523056`; delta **+2.8181805572398829e-12**).
  The frozen candidate (`checks/bridge_out/joint_physical_c24a_dinic.json`,
  SHA-256 `3ef45cd39f8b558708b3c09d4d63f7988f0a64cbbf8c95b8c263b1542bdcb2dd`)
  was verified by the **unmodified upstream** `cycle5_physical/verify.py`
  against pinned Ahmed/Sparks checkouts: **PASS, 262,476,390 side pairs**,
  same 360-digit M/root from the independent replay.  566 factors / 47,049 pts.
- **Side A:** exact minimax calibrations C4,C5,C6,C7 = 1,2,2,2 reproduced;
  full top-fixed-root max-center star recursion gives **ψ(C7²) ≥ 6**
  (509,374,589 states, 675.5 s), reproducing the claimed n=2 bound, and
  **ψ(C5²) ≥ 3**.  Fixed-center policies give ψ(C5×C7) ≥ 4, ψ(C9) ≥ 3,
  ψ(C7×C9) ≥ 6.  C5³ first-alive star recursion did **not finish** in
  1,800 s (no output); C7³ was not reached.  We obtained **no certified
  Conspirator upper-bound strategy** for the requested [3,4]/[6,7] brackets.

## 1. Side A — Meshulam star strategy

### Game and star-strategy recurrence used

`ψ(G)=0` for empty G.  An isolated vertex means score `+∞`.  Otherwise
CON chooses an edge e=(u,v); NON chooses D (delete e, score0) or E
(explode e: remove N_G[u]∪N_G[v], score+1); CON maximizes, NON minimizes.

For a fixed Algorithm policy, let `S(A)` be its guaranteed score on induced
subgraph A.  The star-centre policy fixes u∈A and min-imises over NON's
repairs: choose v∈N(u) and any S⊆N(u)\N[v] to spare by deleting (u,w) first.
Then the child vertex set is
`(A \\ (N[u]∪N[v])) ∪ S`, and CON gets `1+min_{v,S} S(child)`.
Any deterministic choice of u (function of state) gives a **rigorous lower
bound** on ψ.  Full adaptive recursion takes `max_u` at every state.
The values below are exact minimax/recursion values of the indicated policy.

| G | vertices | star-LB on ψ(G) | UB found | ψ^{1/n} | α(G)^{1/n} | ψ/α |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: |
| C4 | 4 | 1 | 1 (exact minimax) | 1 | 1.414214 | 0.5000 |
| C5 | 5 | 2 | 2 (exact minimax) | 2 | 1.414214 | 1.0000 |
| C6 | 6 | 2 | 2 (exact minimax) | 2 | 3.000000 | 0.6667 |
| C7 | 7 | 2 | 2 (exact minimax) | 2 | 3.000000 | 0.6667 |
| **C5²** | 25 | **3** | — (γ=4 candidate*) | 1.732051 | 2.236068 | 0.6000 |
| **C7²** | 49 | **6** | — (γ=7 candidate*) | 2.449490 | 3.162278 | 0.6000 |
| C5 ⊠ C7 | 35 | 4 | — | 2.000000 | 2.645751 | 0.5714 |
| C9 | 9 | 3 | — | 3.000000 | 4.000000 | 0.7500 |
| C7 ⊠ C9 | 63 | 6 | — | 2.449490 | 3.605551 | 0.4615 |
| C5³ | 125 | — (**timeout**) | — | — | 2.154434 | — |
| C7³ | 343 | — (not run) | — | — | 3.207534 | — |

`α(C5³)=10`, `α(C5⊠C7)=7`, `α(C7⊠C9)=13` computed exactly with CP-SAT;
the other α values are the known exact ones (C7³=33).  `n` in the root
column is 2 for two-factor products and 3 for the cube.

Exact values for C4–C7 come from full minimax; for C5² the full star
recursion gives 3 and the first-alive fixed policy also gives 3.  For C7²:
full top-fixed-root adaptive recursion = **6** (states 509,374,589, 675.5 s);
first-alive policy = 5; maximum-degree policy = 4 (these two weaker policies
are rigorous lower bounds but not optimal).  For C5⊠C7/C9/C7⊠C9 the values
are first-alive fixed-policy exact values (states 37,754 / 20 / 3,388,244).

**Upper bound / bracket status (honest):** We computed domination numbers
γ(C5²)=4 and γ(C7²)=7 exactly by CP-SAT, and ψ≤γ held on all graphs with
≤5 vertices and random n=6,7 samples.  But a naive fixed-minimum-domination-set
induction strategy fails on a 5-vertex counterexample; we did **not** find or
prove a Conspirator strategy giving ψ≤γ in general.  Therefore the [3,4]
and [6,7] brackets are **numeric candidates, not certified upper bounds**;
UB column is "—".

### n=3 status

`star_multi.cpp` (multiword bitset, first-alive policy) was run on C5³ for
1,800 s and was killed by timeout without completing; no value is claimed.
C7³ was not reached because the same recursion already exceeded the budget
at 125 vertices.  We therefore have no n3 data on the climb/flatten question.
This is a computational timeout, not a proof of any value.

## 2. Side B — Cycle 24-A d=700 record

### Baseline gate (PASS)

Fresh replay of `joint_physical_c23.json` by the **unmodified upstream**
`primal/cycle5_physical/verify.py`, with freshly cloned pinned donors
(Ahmed `312ee77f`; Sparks `708730d9`), returned the exact same 360-digit M
and root **3.258840754746108517194270523056**, `sidePairs=258,639,591`.
The canonical audit receipts further record terminal pairs 242,011,000,
total 500,650,591, 567 factors/47,208 points.  Receipt:
`checks/c23_baseline_replay_out.json`.

### Cycle-24-A runs and exact results

| run | what | result | delta vs C23 | zero-conflict check |
| :--- | :--- | :--- | :--- | :--- |
| C23 baseline | upstream replay | root `3.258840754746108517194270523056`, sides 258,639,591 | 0 | PASS |
| 24-A C++ engine (279.59 s, 8 threads, s1=0) | full 4-slot/3-slot/2-blocker/slide/cascade pass from C23 state; 170 2-splits, 11 3-splits, 22 4-splits, 13 x1, 10 x2, 35 sl1, 108 cascades; changes in shared8 (`+441,700,608` Q), shared9 and H9; shared4/5 zero change | root `3.258840754748926697680799592722`, sides 260,705,457 | root +2.8181804865290697e-12; M rel +6.0534603855e-10 | C++ `[0-CONFLICT]` all books |
| Dinic donor pass (1 win) | `shared9 → H[9,155,15,0]`: −44 R, +158 D; dJ=0, dQ=+364,493,600,456,512 | **root `3.258840754748926697751510405924`**, sides 262,476,390 | **root +2.8181805572398829e-12**; M rel **+6.053460537435338e-10** | upstream verify PASS |
| baseline/terminal counts | terminal 242,011,000 (unchanged grammar) | total final pairs 504,487,390 | — | upstream side replay 262,476,390 chosen rows |

Normalized candidate: `checks/bridge_out/joint_physical_c24a_dinic.json`
(566 factors, 47,049 points, SHA-256
`3ef45cd39f8b558708b3c09d4d63f7988f0a64cbbf8c95b8c263b1542bdcb2dd`).
Fresh upstream replay receipt: `checks/c24a_final_replay_out.json`
(root and M bit-identical to candidate, `sidePairs=262476390`).
Exact receipt: `checks/c24a_summary.json`.
The shared4/5 books were included in the engine state and showed zero
change (`dJ=dQ=0`); no separate 3-row LNS was required because the engine
found headroom in shared8/shared9.  No donor-positive headroom remained
after the one Dinic transfer (bridge post-Dinic root equals final).

**This is a new verified lower bound on Θ(C7):**
`3.258840754748926697751510405924 < Θ(C7) <= 3.3176672073940954`.

## 3. Verdict

- **Side A:** modest/reproduction.  n=2 full star recursion reproduced
  ψ(C7²)≥6; product checks give ≥4 for C5⊠C7 and ≥6 for C7⊠C9.  No clean
  supermultiplicativity law: C5⊠C7 and C7⊠C9 meet ψ(G)ψ(H), C7² beats it
  (6>4), C5² gives 3<4.  n=3 produced no value (C5³ timeout); no certified
  upper strategy for [3,4]/[6,7].  No lead on a scalable ψ/Θ mechanism.
- **Side B:** **lead — a new d=700 world record** from Cycle-24-A:
  `3.258840754748926697751510405924`, verified across all side pairs by
  the independent upstream pair checker.  Corridor moves up by
  +2.8181805572398829e-12 in the 700th-root lower bound.

## 4. Files

`checks/c24a_export_state.py`, `c24a_dinic_bridge.py` (path-redirected),
`star64.cpp`, `star64_policy.cpp`, `star64_first.cpp`, `star64_random.cpp`,
`star64_root.cpp`, `star_multi.cpp`, `star_results.json`,
`c24a_summary.json`, `c23_baseline_replay_out.json`,
`c24a_replay_out.json`, `c24a_final_replay_out.json`,
`bridge_out/joint_physical_c24a_dinic.json`,
`bridge_out/lr1p4_final_summary.json`.
