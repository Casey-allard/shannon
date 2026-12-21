# Pod 2 Round-2 report — direct discrete d=5 push (M=367→368)

- Pod: `pod2_d5_push`; Round 2 reallocation R2-2/R2-3; tree `tree-cf3b9aaf4be9b9c1`; shared task `task-30`
- Headcount: **24** (1 lead + 23 existing workers reallocated; no new workers)
- Submissions: 24/24; READMEs: 24/24; valid statuses: 24/24
- Witness JSONs: 34 total = 19 candidate witnesses verified ok + 15 intentional fixture/control files (excluded from candidate accounting; failed negative fixtures: True)
- **Witnesses with M>=368: 0. Target M=368 reached: False. Certified baseline unchanged: 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954**

## Best exact verified result

- Best exact zero-conflict `Z_7^5` code: **M=367** (agents/lq-p2-w22/seed_d5_M367_witness.json, sha256 `b900af3733c6bbc25ec731a69c11f852d1924a3d58e11daee5354f18e5ad3b8f`, root 3.257865966784, beats baseline `False`, threshold 368 not met).
- This matches the read-only seed `seeds/d5_M367.txt`; no new record was found.

## Lead result — exhaustive k=2 linear-quotient search

- All **140,050** 2-dim F7-subspaces H of F7^5 enumerated: **97,240 valid** (`H∩{-1,0,1}^5={0}`), independently confirmed by w05 and split by w01 (pivot (0,1): 84,168 of 117,649) + w02 (other pivots: 13,072 of 22,401).
- Quotient `G=F7^5/H ≅ F7^3` (343 cosets), `F=π(B)\{0}`: `|F|` ∈ [122,228], mean 188.363. One-priority greedy max `|I|=7` → M=343 (62 planes); w01 with 8+300 orders max 7; w02 exact MILP on one minimal-|F| plane gave α=7. Theta caps `|I|≤8` → M≤392. Exact α=8 (M=392) remains open for saved greedy-7 planes.
- Full table: `agents/lq-pod2/lead_k2_all_valid.npz` (pivot, r1, r2, |F|, greedy size).

## Other exact results (all below M=368)

- k=3 quotient family closed exactly (w05): all 140,050 3-dim subspaces enumerated, 1,920 valid, every quotient support is all 48 nonzero elements of F7^2 -> alpha=1 -> every k=3 coset-union code has M=343.
- k=1 quotient family: all 2,801 lines -> 2,680 valid; greedy/ILS best |I|=39 (M=273), target 53 (M=371); exact alpha open.
- Exact upper bound alpha(C7^5) <= 401 (vartheta^5 in (401,402); w06, w23 Delsarte LP equals theta^5); integer window [368,401] not closed; target 368 is ~91.6% of theta ceiling.
- Exact local obstructions around seed 367: no r-removal/(r+1)-insertion augmentation for r<=4 (w18; w12 r<=3; w20 r<=2; w16 r<=2); K=1/K=2 exchange pools exact optimum 367; K=3 pool (2109 vars, 24935 edges) LP gain bound 5.954 with clique cuts, MILP undecided (no gain>=1 found); K=4 pool built not solved.
- Exact 1-slice and 2-slice local optimality of seed (w15), width-2 coordinate band exact MIS=seed count gain 0 (w19), many LNS windows gain 0 (w10); 70 alternative 367-codes from r<=3 exchange pools; 14 distinct 367 codes verified in w22 library; all maximal with 0 addable vertices.
- Full-graph clique MILP (w21): 16,807 vars, 16,807 maximal cliques size 32, LP optimum 16807/32=525.21875, no incumbent before time limit.

## Open items / blockers

- No M=368 witness; d5 threshold not reached; corridor unmoved.
- Open: exact alpha=8 check for the 62 greedy-7 k=2 planes (and other k=2 planes); exact alpha for top k=1 lines; multi-step traversal of alternative 367-codes; K=3/K=4 MILP completion; deeper nonlocal search (r>=5, memetic/tabu runs) was stopped at hard sync.
- Negative search/local-obstruction results are not global optimality proofs for alpha(C7^5)=367.

## Member ledger

| agent | role | status | README | files | claim |
|---|---|---|---|---:|---|
| lq-pod2 | lead | computer-assisted (exact arithmetic) | yes | 6 | Round-2 Pod2 lead: exhaustive enumeration of all 140,050 2-dimensional F7-subspaces H<=F7^5 for k=2 linear-quotient coset codes (/H/=49, quotient G=F7^3 with 343 vertices |
| lq-p2-w01 | worker | computer-assisted (exact arithmetic) | yes | 21 | Exhaustive k=2 linear-quotient coset search over all 117,649 RREF pivot-(0,1) planes H<=F7^5: 84,168 planes feasible (H cap {-1,0,1}^5={0}), /F/=/pi(B)\{0}/ in [122,228]; |
| lq-p2-w02 | worker | numerical | yes | 13 | Exhaustively enumerated all 22,401 two-dimensional F7-subspaces H<=F7^5 with pivot pairs other than (0,1); 13,072 pass H cap B={0}; after exact construction of F=pi(B)\{0 |
| lq-p2-w03 | worker | killed | yes | 17 | Round-2 independent random/GL sampling of k=2 2-dim subspaces H <= F7^5 (8,737 distinct sampled, 6,000 valid H with H cap B={0}) and exhaustive scan of all 2,801 projecti |
| lq-p2-w04 | worker | numerical | yes | 9 | Exact census of all 2801 projective order-7 lines in F7^5: 2680 valid (H cap B={0}), degrees /F/ in {188,206,218,224,226,230,234,236,238,240,242} (distribution in results |
| lq-p2-w05 | worker | computer-assisted (exact arithmetic) | yes | 16 | Exhaustive classification of d=5 linear/coset quotient families: (a) all 140,050 3-dimensional subspaces H<=F7^5 enumerated via dual k=2 RREF; exactly 1920 are valid (H c |
| lq-p2-w06 | worker | computer-assisted (exact arithmetic) | yes | 5 | Rigorous cheap upper bounds for alpha(C7^5): Lovasz theta(C7^5)=theta(C7)^5 is in (401.94..,402), hence alpha(C7^5)<=floor=401 exactly via exact rational root isolation o |
| lq-p2-w07 | worker | numerical | yes | 7 | Round-2 direct discrete Z7^5 search from the verified M=367 seed: no independent set of size >=368 found. Seed re-verified zero-conflict (pair+kdtree). Prototype plateau/ |
| lq-p2-w08 | worker | numerical | yes | 15 | Round-2 direct discrete Z7^5 search: fixed-size M=368 simulated annealing (C, exact incremental conflict energy; Metropolis swaps; conflict-focused proposals) from the ve |
| lq-p2-w09 | worker | numerical | yes | 6 | Exact Z7^5 conflict-graph probe of the 367 seed: seed is independent (internal conflicts 0); outside-neighbour counts range 1..10 with minimum 1 attained by exactly 7 ver |
| lq-p2-w10 | worker | numerical | yes | 5 | Negative on all executed LNS windows: exact MILP optimum alpha(R union F(R)) = /R/ (best gain 0) for 10 deep-void c=2 windows, 45 random windows k=5..200, the union/prefi |
| lq-p2-w11 | worker | numerical | yes | 20 | Round-2 K=3/K=4 exchange MILP pools around d=5 seed M=367. Exact pool rebuild (K=3: 1742 outside + 367 seed = 2109 vars, 24935 conflict constraints; K=4: 4864 outside + 3 |
| lq-p2-w12 | worker | numerical | yes | 5 | Exact single-exchange solution-space traversal around the Z7^5 M=367 seed: classified every outside vertex by its conflict set C(v) vs the 367 seed cells (7 vertices with |
| lq-p2-w13 | worker | computer-assisted (exact arithmetic) | yes | 6 | Implemented and validated an exact bitset maximum-independent-set branch-and-bound engine (greedy clique-cover / complement-coloring Tomita-style bounds) for C7^5 exchang |
| lq-p2-w14 | worker | computer-assisted (exact arithmetic) | yes | 8 | Round-2 symmetry-reduced/orbit-structured search in Z7^5 from the d=5 M=367 seed. No zero-conflict M>=368 witness was found (target open in this lane). Structural facts ( |
| lq-p2-w15 | worker | computer-assisted (exact arithmetic) | yes | 17 | Slice-based/meet-in-the-middle search for discrete Z7^5 M>=368 from seeds/d5_M367.txt found no M>=368 witness. Exact HiGHS MILP proves the M=367 seed is locally optimal f |
| lq-p2-w16 | worker | numerical | yes | 26 | From-scratch randomized greedy + ARW iterated local search in C7^{boxtimes 5} (16807 vertices, degree 242) found best independent sets of size 326-331 in 6x45s runs (best |
| lq-p2-w17 | worker | computer-assisted (exact arithmetic) | yes | 9 | No zero-conflict M=368 independent set found. Verified seed seeds/d5_M367.txt exactly (367 points, 0 conflicts by kdtree+pair+bitset in tools/pod2_exact.py). Exact exhaus |
| lq-p2-w18 | worker | computer-assisted (exact arithmetic) | yes | 12 | ROUND-2 d=5 M=367 -> 368 defect/ejection-chain analysis: exact conflict histogram reproduced {1:7,2:231,3:1504,4:3122,5:3681,6:3887,7:2787,8:948,9:205,10:68}; 7 single-co |
| lq-p2-w19 | worker | computer-assisted (exact arithmetic) | yes | 7 | Round-2 multi-direction LNS / coordinate-band MILP on the d=5 M=367 seed: exact bitmask sizing of all single coordinate bands (w=1,2,3), all 2-coordinate band intersectio |
| lq-p2-w20 | worker | numerical | yes | 8 | Round-2 direct discrete Z_7^5 search from seeds/d5_M367.txt: exact local-move audit of the verified M=367 seed found no (1,2) or (2,3) augmenting swap (cannot grow to 368 |
| lq-p2-w21 | worker | numerical | yes | 11 | Full-graph maximal-clique MILP/LP attack on alpha(C7^strong 5) targeting M=368. Exact compressed clique formulation with 16807 binary variables and 16807 clique rows of s |
| lq-p2-w22 | worker | computer-assisted (exact arithmetic) | yes | 42 | Round-2 exact verification/audit support for discrete Z7^5 M=368 target: independent two-method exact checkers selftested on 16 fixtures (all pass); seed d5_M367 exact 0- |
| lq-p2-w23 | worker | numerical | yes | 5 | Delsarte/Fourier-multiplier LP for alpha(C7^boxtimes 5) over the 56 signed-permutation orbit types of Z_7^5 (exact Q(2cos(2pi/7)) orbit transform, float HiGHS solve) atta |

## Hygiene

- Compiled Mach-O binaries found and deleted: `agents/lq-p2-w08/sa_d5`, `agents/lq-p2-w16/d5_ils_tmp`; source only remains. No `__pycache__`/`.pyc`.
- No git operations; all writes only under `runs/round2/pod2_d5_push/`; no protected/old paths written.
