# Pod 1 Round-2 Report — R2-1 d6 push (M=1120 -> M>=1198) + d5 secondary route

- Pod `pod1_d6_push` (`lq-pod1`), Round 2, tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod1,lq-reallocate`, shared task `task-29`
- Headcount: **24 / 24** (Round-1 roster reactivated; no new workers spawned; ROSTER verified: True)
- Starting witness: `START_d6_M1120.json`, d=6 M=1120, SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` (from Round-1 w09)
- Certified baseline: `Theta(C7) >= 3.2588407547461085`; d6 needs **M>=1198**, d5 needs **M>=368** to beat it.

## Best verified M per dimension

| d | Round-1 best M | Round-2 best verified M | target to beat baseline | baseline beaten? |
|---:|---:|---:|---:|---|
| 4 | 108 | **108** | n/a | n/a |
| 5 | 367 | **367** | 368 | NO |
| 6 | 1120 | **1120** | 1198 | NO |
| 7 | 3686 | **3686** | n/a | n/a |
| 8 | 12143 | **12143** | n/a | n/a |

## New records / baseline beaters

No new verified record above the Round-1 best was produced by Pod 1 in Round 2.

**No Pod-1 witness beats the certified baseline** (d6 M<1198; d5 M<368). Corridor unchanged.

## Per-member ledger (24 agents)

| agent | status | evidence | witnesses | claim (short) |
|---|---|---|---|---|
| `lq-pod1` | computer-assisted (exact arithmetic) | complete | 0 | Round-2 R2-1 lead: reactivated the 24-agent Round-1 roster (no new workers) and coordinated the d6 push from exact M=1120. No Pod-1 Round-2 witness >M=1120 was found (lead LNS 12,340 total iterations over 2 seeds best M=1120, impr... |
| `lq-p1-w01` | computer-assisted (exact arithmetic) | complete | 0 | NO d=6 M>1120 IMPROVEMENT FOUND. Best verified M=1120 is the Round-2 starting witness runs/round2/pod1_d6_push/START_d6_M1120.json (sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7), re-verified 0-conflict b... |
| `lq-p1-w02` | computer-assisted (exact arithmetic) | complete | 0 | d=6 cover-set destroy LNS from the verified Round-2 START witness M=1120 found NO independent set larger than 1120: best verified M=1120 (the read-only START witness only; no new witness; 1120^(1/6)=3.222574778605177 does NOT beat... |
| `lq-p1-w03` | numerical | complete | 1 | Round-2 d=5 (Z_7^5) 367->368 push: NO 0-conflict set of size 368 or larger was found, so best verified M remains 367 (read-only campaign seed, copied as witness_d5_M367_seed_baseline.json, SHA-256 56a691427905dd52fe56e4e41c7edc269... |
| `lq-p1-w04` | numerical | complete | 0 | Round-2 d6 push around START_d6_M1120.json (M=1120, d=6, file SHA-256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7): the start set passes our two independent exact zero-conflict checks and the shared Pod-6 veri... |
| `lq-p1-w05` | computer-assisted (exact arithmetic) | complete | 0 | The read-only Round-2 START witness of M=1120 in Z_7^6 is verified by the shared verifier (SHA-256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7; two methods, 0 conflicts), and the M=1120 seed is exactly rigid a... |
| `lq-p1-w06` | computer-assisted (exact arithmetic) | complete | 0 | Round-2 negative result: starting from the exact d6 M=1120 witness START_d6_M1120.json (sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7, re-verified by our two-method verifier and the shared Pod-6 verifier)... |
| `lq-p1-w07` | numerical | complete | 0 | Best verified d=6 M is 1120: the read-only M=1120 start witness passes two independent exact zero-conflict checks (local direct Chebyshev over all 626,640 pairs and 729-offset big-int bitmask) and the shared verifier (ok=true, bea... |
| `lq-p1-w08` | numerical | complete | 0 | Best verified d=6 discrete packing size in Round 2 is M=1120, the read-only START witness START_d6_M1120.json (sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7), re-verified with 0 pairwise conflicts by loca... |
| `lq-p1-w09` | computer-assisted (exact arithmetic) | complete | 0 | No new d=6 integer record found in the Round-2 window before the wrap-up stop order: best verified M remains the starting intermediate record M=1120 (from Round-1 LNS, 0 conflicts, canonical points SHA-256 19df6ed70adddaea52c4ec63... |
| `lq-p1-w10` | computer-assisted (exact arithmetic) | complete | 0 | Exact Round-2 full-allowed-pool release-and-repack analysis around START d=6 M=1120: START is two-method and shared-verifier verified (626,640 pairs, 0 conflicts; shared verifier accepted 12/12), maximal (0 uncovered cells). Exact... |
| `lq-p1-w11` | numerical | complete | 0 | d=6 START witness M=1120 (file sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7) is exactly verified 0-conflict by two independent methods and by the shared Pod-6 verifier; its weighted Lovasz field has mean... |
| `lq-p1-w12` | numerical | complete | 0 | Starting from the read-only d=6 START witness M=1120 (SHA-256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7, re-verified exactly by two independent methods and by the shared Pod-6 verifier on a baseline copy), e... |
| `lq-p1-w13` | numerical | complete | 0 | Round-2 d5 367->368 push: NO verified zero-conflict 368-point set in Z7^5 was found; best verified M(d=5)=367 (read-only seed seeds/d5_M367.txt, sha256 d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0, 0 conflicts ... |
| `lq-p1-w14` | computer-assisted (exact arithmetic) | complete | 0 | Exact fiber/base-cell release-and-repack screens on the d=6 M=1120 START witness find zero augmentations: single 1D lines (all 6 axes), single 2D fibers (all 15 coordinate pairs, 36,015 base cells), all adjacent occupied+occupied ... |
| `lq-p1-w15` | computer-assisted (exact arithmetic) | complete | 0 | The d=6 M=1120 start witness is exactly verified 0-conflict (two methods, all 626,640 pairs; shared Pod-6 verifier accepted=true) and decomposes as 772 distinct 5D prefixes (coords 1..5) with 1D-tail sets (coord 0) of size 1-2 acr... |
| `lq-p1-w16` | computer-assisted (exact arithmetic) | complete | 0 | Exact Round-2 d=6 push from START_d6_M1120.json (M=1120, sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7; exact 0-conflict by sparse integer convolution and direct cyclic-Chebyshev pairwise check; shared Po... |
| `lq-p1-w17` | computer-assisted (exact arithmetic) | complete | 1 | Round-2 d=6 reaction from START_d6_M1120.json (M=1120, sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7): (1) the M=1120 start is re-verified exactly (0 conflicts by two independent methods: row-level big-in... |
| `lq-p1-w18` | computer-assisted (exact arithmetic) | complete | 1 | Round-2 R2-1 d=6 push: NO d=6 zero-conflict witness with M>1120 was found; best verified M remains 1120 (START_d6_M1120.json, sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7, verified 0-conflict by two inde... |
| `lq-p1-w19` | computer-assisted (exact arithmetic) | complete | 0 | From the exact d=6 M=1120 START witness (file SHA-256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7; 0 conflicts via big-int bitmask, direct cyclic Chebyshev, and shared verifier), exact release-and-repack found... |
| `lq-p1-w20` | computer-assisted (exact arithmetic) | complete | 0 | Round 2 (R2-1, task-29): exact two-method verification of the read-only d=6 START witness M=1120 (sha256 ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7; 0 conflicts), exact coord-0 7-fiber decomposition (slices [... |
| `lq-p1-w21` | computer-assisted (exact arithmetic) | complete | 0 | Round-2 explicit algebraic/coset/quotient/product constructions for d=6 reached at most M=1101 (re-verified product seed_d5(367) x A1(3)) and a new exact order-49-subgroup coset-union lift of size M=882 (r=4 quotient, alpha=18); n... |
| `lq-p1-w22` | computer-assisted (exact arithmetic) | complete | 0 | Round-2 audit only (task-29, tree-cf3b9aaf4be9b9c1; no record claim). Final scan index 16 at 2026-12-21T04:23:51Z (completed 04:23:52Z), after 16 polling scans from 04:02:50Z to 04:23:51Z, verified the START witness plus all 2 wit... |
| `lq-p1-w23` | numerical | complete | 0 | Exact Q(c1) weighted-Lovasz-field analysis, r<=3 augmenting-set probe, and variance/void relocation descent from the exact d6 M=1120 START witness found NO verified M>1120 improvement: best verified M remains 1120 (START sha256 ed... |

## Member files and blocked items

### `lq-pod1` — computer-assisted (exact arithmetic) (lead)
- Assignment: Round-2 lead: coordination, independent exact verification of all Round-2 witnesses, shared verifier runs, lead d6 LNS sweep, ROSTER/POD_REPORT.
- Dir: `agents/lead/`; files=26 (scripts=5, outputs=21)
- Evidence complete: True; submission_error: None
- Blocked/limit: none stated

### `lq-p1-w01` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 Lovasz-field variance minimization / deep-void-guided insertion and LNS from M=1120.
- Dir: `agents/lq-p1-w01/`; files=16 (scripts=3, outputs=13)
- Evidence complete: True; submission_error: None
- Blocked/limit: Hash/fields exact: Phi min=1, 0 insertable, 238 external B=1 sites, 18,347 deep voids L<0.7; variance descent (108/131 moves) kept M=1120 and opened no insertable point.
- Blocked/limit: Wrap-up arrived before void-freeze/multi-point LNS probe; no impossibility claim.

### `lq-p1-w02` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 cover-set destroy/tabu/plateau LNS from M=1120.
- Dir: `agents/lq-p1-w02/`; files=21 (scripts=7, outputs=14)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact all 16,102 single-cover-set destroys with |R|<=4 (15,216 non-trivial exact solves) gave 0 improvements/0 aborts; c=5..19 cover sets, unions, plateau walk and randomized/tabu larger LNS were stopped by wrap-up.

### `lq-p1-w03` — numerical (worker)
- Assignment: d5 secondary route 367->368 via bit-parallel parallel tempering / plateau walk.
- Dir: `agents/lq-p1-w03/`; files=30 (scripts=9, outputs=21)
- Evidence complete: True; submission_error: None
- Witness: `agents/lq-p1-w03/witness_d5_M367_seed_baseline.json` (d=5, M=367, sha256=56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f, lead_pass=True, shared=verified, baseline_beaten=False)
- Blocked/limit: d5 secondary route: exhaustive k->k+1 releases for k=1,2,3 found no augmentation (k=3: 91,038 triples, 30 pools with >=4, none independent 4-subset); fixed-M=368 PT best E=1 never E=0; PT jobs stopped after ~30-40s each by wrap-up; no long ramp/plateau walk.

### `lq-p1-w04` — numerical (worker)
- Assignment: d6 multi-slice exact MILP / HiGHS subproblems around M=1120.
- Dir: `agents/lq-p1-w04/`; files=18 (scripts=5, outputs=13)
- Evidence complete: True; submission_error: None
- Blocked/limit: All 234 size-1 + 1,364 size-2 conflict-signature pools: 4 + 530 non-trivial exact HiGHS MILPs solved optimal with gain 0 (others trivially skipped); larger random/ball/1D-2D-slice LNS MILPs stopped by wrap-up.
- Blocked/limit: Negative is local to |sig(v)|<=2 pools only, not an upper bound or proof that M=1121 is impossible.

### `lq-p1-w05` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 exact release-and-repack scans (owner sets, fibers, slices, sheared boxes) from M=1120.
- Dir: `agents/lq-p1-w05/`; files=14 (scripts=6, outputs=8)
- Evidence complete: True; submission_error: None
- Blocked/limit: All 731 nonempty 2D-slice cavities exact alpha=|R| (zero gain); 42 1D fiber cavities (383-2004 vs removed 84-213) computed but exact alpha not completed; single/pair/triple owner-set/sheared releases not completed before stop.

### `lq-p1-w06` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 corrected LNS/variance search from M=1120 (index-safe, exact-MIS destroy, variance-guided moves).
- Dir: `agents/lq-p1-w06/`; files=41 (scripts=8, outputs=33)
- Evidence complete: True; submission_error: None
- Blocked/limit: Index-safety mapping self-test passed; 0 insertable points, 1358 Phi=1 (1120 seed + 238 tight), T_p {0:886,1:230,2:4}; exact single-hyperedge LNS r=1..10 over 107,562 windows gain 0; generalized exact LNS 18,473 windows max gain 0; variance Metropolis 120k trials and tabu relocation 4x2000 kept min Phi=1.
- Blocked/limit: Larger structured destroy windows not run before stop order.

### `lq-p1-w07` — numerical (worker)
- Assignment: d6 LNS/tabu from M=1120 (exact-MIS destroy neighborhoods, plateau).
- Dir: `agents/lq-p1-w07/`; files=18 (scripts=7, outputs=11)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact M=1120 maximal/0 1-for-2; random exact-MIS k=1..25 40 trials each gain 0; plateau walk 295,000 steps/64,795 swaps 0 improvements; three 600s LNS runs (141,701 iterations total) gains 0; probe_structured_r2.py not run before wrap-up.

### `lq-p1-w08` — numerical (worker)
- Assignment: d6 simulated annealing / fixed-cardinality swap parallel tempering from M=1120.
- Dir: `agents/lq-p1-w08/`; files=16 (scripts=5, outputs=11)
- Evidence complete: True; submission_error: None
- Blocked/limit: Two fast LNS runs from M=1120: 216,704 iterations total, best_M=1120, gains=0; fixed-cardinality swap PT engine implemented/syntax-checked but not executed before wrap-up.
- Blocked/limit: Host load ~400 and swap ~14.8 GB limited throughput to ~100-160 it/s; negative heuristic only.

### `lq-p1-w09` — computer-assisted (exact arithmetic) (worker)
- Assignment: Round-2 lead d6 LNS seat: improve LNS/plateau search seeded at M=1120; save every verified improvement.
- Dir: `agents/lq-p1-w09/`; files=12 (scripts=5, outputs=7)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact ball_exact2 test over all 87,577 non-member vertices with blocker count 1..8: alpha(free(R))<=|R| for every one, max gain 0 (94.5s). Upgraded LNS2 engine benchmarked (~60-109 it/s) but planned long multi-worker batch not launched because of stop order.
- Blocked/limit: M=1120 is a strong local optimum (no improving ball up to 8 blockers); escaping needs longer multi-restart/kick LNS.

### `lq-p1-w10` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 P4-tail / fiber-slice release-and-repack from M=1120 with exact MIS subproblems.
- Dir: `agents/lq-p1-w10/`; files=21 (scripts=8, outputs=13)
- Evidence complete: True; submission_error: None
- Blocked/limit: All 42 single 1-D fibers + 731 nonempty 2-D slices + 5,849 3-coordinate 3-D sub-slices solved exactly by HiGHS (status 0 optimum = current, gain 0); single-point releases 0/1120 gain; multi-fiber pools (band2/band3/same-coordinate pairs/cross-fiber) only profiled, MILPs not launched before wrap-up.

### `lq-p1-w11` — numerical (worker)
- Assignment: d6 exact Phi structure and variance-guided relocation/LNS from M=1120.
- Dir: `agents/lq-p1-w11/`; files=17 (scripts=7, outputs=10)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact Phi stats (mean 0.839887, var 0.018568, min 0.147489, 18,347 void sites <0.7, 0 insertable), exact one-point relocation 238 candidates, 131 negative, best deltaVar=-1.155e-4; iterative steepest variance relocation 108 moves kept M=1120 with no insertions/exchanges.
- Blocked/limit: Deep-void-targeted LNS not executed after stop order; main remaining work is cover-set removal + MIS on freed cells and multi-restart/lateral moves.

### `lq-p1-w12` — numerical (worker)
- Assignment: d6 void/cover-set probes and cell/fiber LNS from M=1120.
- Dir: `agents/lq-p1-w12/`; files=33 (scripts=10, outputs=23)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact all 48,976 single-vertex cover-set releases |R|<=6 max repacking = |R| (gain 0); larger structured LNS stopped by wrap-up.

### `lq-p1-w13` — numerical (worker)
- Assignment: d5 secondary route 367->368 via adapted C parallel-tempering engine and exact k->k+1 releases.
- Dir: `agents/lq-p1-w13/`; files=36 (scripts=6, outputs=30)
- Evidence complete: True; submission_error: None
- Blocked/limit: d5 secondary route blocked by wrap-up before production PT runs; best d5 remains M=367; no witness >=368.

### `lq-p1-w14` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 exact fiber/base-cell release-and-repack from M=1120.
- Dir: `agents/lq-p1-w14/`; files=27 (scripts=7, outputs=20)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact: single-line all 6 axes 0 gains; single 2D-fiber/base-cell all 15 coordinate pairs (36,015 cells) 0 gains; 2-cell occupied+occupied 185,099 pairs screened/423 exact solved 0 gains; free+occupied 686,122 pairs/1,941 exact solved 0 gains.
- Blocked/limit: 3+ cell joint releases and heuristic plateau/LNS not attempted before wrap-up.

### `lq-p1-w15` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 prefix/tail decomposition and structured-lift search from M=1120.
- Dir: `agents/lq-p1-w15/`; files=23 (scripts=7, outputs=16)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact compressed prefix/tail structure: 772 prefixes, 16 tail patterns, coordinate-wise maximal (0 of 16,035 inactive prefixes addable, 0 active enlargeable); compressed LNS 1,318 iters kept M=1120; d6_sa.py written but not executed before stop.
- Blocked/limit: Improvement requires unrun multi-prefix plateau/SA/gluing or a different split (4+2/3+3).

### `lq-p1-w16` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 exact exchange sweep + focused LNS from M=1120.
- Dir: `agents/lq-p1-w16/`; files=15 (scripts=4, outputs=11)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact exhaustive exchanges: no 1-for-2, no 2-for-3 (1,364 size-2 keys) and no 3-for-4 (7,366 candidate R); blocker-set LNS scan over all distinct R=N_I(x) with |R|<=12 (110,242 R, max pool 57) exact MIS reinsertion gave ZERO improving moves.
- Blocked/limit: Randomized plateau/annealing multi-target LNS, union-of-blockers R=N(x)∪N(y), larger MILP LNS not launched before wrap-up.

### `lq-p1-w17` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 exact star-exchange sweep r<=5 + LNS/tabu from M=1120.
- Dir: `agents/lq-p1-w17/`; files=16 (scripts=5, outputs=11)
- Evidence complete: True; submission_error: None
- Witness: `agents/lq-p1-w17/witness_d6_M1120_baseline_reverified.json` (d=6, M=1120, sha256=ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7, lead_pass=True, shared=verified, baseline_beaten=False)
- Blocked/limit: Exhaustive exact star-exchange sweep over all 112,018 distinct R=C(p) (r=1..19) proves max gain 0; no improving star exchange from M=1120. General LNS/tabu not run before wrap-up.
- Blocked/limit: witness_d6_M1120_baseline_reverified.json is a baseline copy only (not a new record).

### `lq-p1-w18` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 exact fiber/small-region MILP optimization and LNS from M=1120.
- Dir: `agents/lq-p1-w18/`; files=28 (scripts=4, outputs=24)
- Evidence complete: True; submission_error: None
- Witness: `agents/lq-p1-w18/witness_d6_M1120.json` (d=6, M=1120, sha256=f54ff93749b5884028edea14ae9497ef6084ab133882c82d8762bc92b0495074, lead_pass=True, shared=verified, baseline_beaten=False)
- Blocked/limit: Exact HiGHS MILP on every single 2-coordinate fiber (15 pairs x 49 = 721 MILPs) and single 3-coordinate fiber (20 triples, 3,960 MILPs) gain 0; 2,000,000 plateau swap proposals no addable point; fixed-target M=1121 SA 4 seeds x 250k proposals never reached E=0 (best E=1).
- Blocked/limit: witness_d6_M1120.json is an alias copy of the START 1120-point set (not a new record).

### `lq-p1-w19` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 window/exact-repack MILP and fiber-release from M=1120.
- Dir: `agents/lq-p1-w19/`; files=28 (scripts=9, outputs=19)
- Evidence complete: True; submission_error: None
- Blocked/limit: All 42 single-slice exact MILP repacks alpha=current (gain 0); 47,856 owner-set releases |S|<=6 exact MIS gain 0; 6,307 1-D fiber releases gain 0; 225-window exact checkpoint all proved gain 0 (partial, stopped); one adjacent two-slice MILP probe timed out unsolved (no incumbent).

### `lq-p1-w20` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 fiber-lift / catalyst deconstruction and alternative-design search from M=1120.
- Dir: `agents/lq-p1-w20/`; files=20 (scripts=9, outputs=11)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact HIghS two-method verification of START M=1120; coord-0 7-fiber decomposition slices [197,145,208,84,213,122,151], adjacent sums [342,353,292,297,335,273,342]; all 7 single-slice MILPs optimal equal current; zero single-point additions at k=1 and k=2; adjacent pair-slice MILPs optimal equal current for 3/7 pairs (4/7 time-limited inconclusive).
- Blocked/limit: Six 180s LNS runs from M=1120 (~95,861 iterations total, gains=0, best_M=1120). Wrap-up interrupted longer multi-fiber/larger MILP runs; no structural catalyst found like R1 d8.

### `lq-p1-w21` — computer-assisted (exact arithmetic) (worker)
- Assignment: d6 explicit algebraic/coset/quotient/product constructions aiming >M=1120.
- Dir: `agents/lq-p1-w21/`; files=18 (scripts=8, outputs=10)
- Evidence complete: True; submission_error: None
- Blocked/limit: No construction beat START M=1120: product seed_d5(367)xA1(3)=1101; new order-49-subgroup coset-union lift (quotient codim r=4, alpha=18) gives 882; r=4 maps alpha<=18 (need alpha>=23 for 1127); r=5 fast-greedy alpha<=109 (need >=161); r=3 capped <=1029; block-diagonal (2x3)^2 alpha<=17.
- Blocked/limit: Negative construction statements are heuristic/search-bounded (50 ILS r=4 maps, 260 fast-greedy maps, 40 r=5 maps), not exhaustive optimality proofs; stop order arrived before r=4 matrix optimization / r=5 ILS.

### `lq-p1-w22` — computer-assisted (exact arithmetic) (worker)
- Assignment: Round-2 independent exact verifier and witness audit (d6 push + d5 secondary); shared-verifier invocation; audit-only.
- Dir: `agents/lq-p1-w22/`; files=42 (scripts=5, outputs=37)
- Evidence complete: True; submission_error: None
- Blocked/limit: Audit-only role; 16 polling scans; final scan index 16 found 3 Round-2 witness files (all baseline/alias copies, no new record) and all PASS two-method exact + shared verifier (3/3, 0 failures). No blockers.

### `lq-p1-w23` — numerical (worker)
- Assignment: d6 exact c1-weighted Lovasz-field / variance-guided augmenting-set search from M=1120.
- Dir: `agents/lq-p1-w23/`; files=19 (scripts=7, outputs=12)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact Q(c1) field arithmetic for M=1120: Var=0.0185679704, global min 0.1474889823, 0 sites Phi=0, 18,347 sites <0.7; 238 exclusive relocation sites; r<=3 augmenting probe over 1,029 r2 + 567 r3 pools found 0; bounded variance/void relocation descent stayed M=1120.
- Blocked/limit: Production LNS not launched per stop order; M>=1121 appears to require >=4-point coordinated moves or longer LNS.

## Pod-level blockers and limitations

- No Pod-1 Round-2 witness exceeds the Round-1 best d6 M=1120 or d5 M=367: d6 M>=1121 not reached (certified threshold M>=1198), d5 M>=368 not reached. Certified lower bound 3.2588407547461085 unchanged by Pod 1; no corridor movement.
- 24/24 Round-2 agent directories complete (submission.json + README.md + scripts + captured outputs). Same official 24 roster as Round 1 reactivated via messages; no new workers spawned. All workers finalized their own metadata (the lead only supplied verification/integration files in agents/lead/).
- Round-2 witness files are baseline/alias copies only (w03 d5 M367 baseline; w17 d6 M1120 baseline re-verification; w18 d6 M1120 alias with distinct id/bytes). Lead verifier and shared Pod-6 verifier v1.1.0 both pass all 3 (0 failures); no new record is claimed from Round 2.
- M=1120 is strongly locally saturated with exact negative evidence across many neighborhood families: no insertable point; exact zero gain for 1-for-2/2-for-3/3-for-4 exchanges (lead, w16), all blocker-set releases |R|<=8 (w09) or |R|<=12 (w16), all star exchanges r<=19 (w17), all single 1D/2D/3D fibers and slices (w05,w10,w14,w18,w19), signature pools |sig|<=2 (w04), single and 2-cell fiber releases (w14), plus hundreds of thousands of LNS/PT/SA/plateau iterations across workers.
- All negative search/construction results are finite-neighborhood/run-specific or search-bounded; none is a proof that M=1121 is impossible, and no global optimality or upper-bound claim is made. Many planned longer LNS/MILP runs were cut by the Round-2 wrap-up order; host load averages were ~240-400 during Round 2, limiting throughput.
- Hygiene: no __pycache__/.pyc/ELF binaries/tmp dirs left under runs/round2/pod1_d6_push; only the Round-2 pod dir was written (plus Round-1 untouched); no git operations; no protected or old-tournament paths touched.

## Verification

- Lead independent exact verifier: `agents/lead/verify_exact.py` -> `agents/lead/lead_verify_report.json` (all seeds/START and all Round-2 `witness_*.json` present at final scan).
- Shared Pod-6 verifier final run: 3/3 passed, 0 failed (`agents/lead/shared_verifier_report.json`).
- Every claimed new record is an explicit integer `Z7^d` witness in WITNESS_FORMAT; no unverified record is claimed. Negative search statements are finite-neighborhood/heuristic, not optimality proofs.
