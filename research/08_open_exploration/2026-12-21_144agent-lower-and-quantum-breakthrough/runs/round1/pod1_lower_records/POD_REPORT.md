# Pod 1 Round-1 Report — Direct Discrete Lower-Bound Records (d=5..8)

- Pod: `pod1_lower_records` (`lq-pod1`), tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod1`, shared task `task-22`
- Headcount: **24 / 24** (1 lead + 23 direct workers; ROSTER verified: True)
- Certified baseline: `Theta(C7) >= 3.2588407547461085`; no Pod-1 witness beats it.

## Best verified M per dimension

| d | seed M | best Pod-1 verified M | M^(1/d) | beats certified baseline? | threshold |
|---:|---:|---:|---:|---|---:|
| 4 | 108 | **108** | 3.223709795471 | not applicable (validation seed) | 113 |
| 5 | 367 | **367** | 3.257865966784 | NO | 368 |
| 6 | 1118 | **1120** | 3.222574778605 | NO | 1198 |
| 7 | 3686 | **3686** | 3.232272032089 | NO | 3904 |
| 8 | 12143 | **12143** | 3.239968212767 | NO | 12721 |

## Claimed new records (all explicit `Z_7^d` witnesses, exact 0-conflict)

| witness | d | M | beats baseline? | lead verify | shared verifier | SHA-256 |
|---|---:|---:|---|---|---|---|
| `agents/lq-p1-w09/witness_d6_M1119.json` | 6 | 1119 | no (intermediate) | True | verified | `53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e` |
| `agents/lq-p1-w09/witness_d6_M1120.json` | 6 | 1120 | no (intermediate) | True | verified | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` |

The d=6 M=1120 witness (and the M=1119 witness from the same LNS run) are new intermediate integer records above the seed M=1118, but `1120^(1/6) = 3.224... < 3.2588407547461085`; d=6 needs **M>=1198** to beat the certified lower bound. No certified-baseline improvement was established by Pod 1 in Round 1.

## Per-member ledger (24 agents)

| agent | status | evidence | witnesses | claim (short) |
|---|---|---|---|---|
| `lq-pod1` | computer-assisted (exact arithmetic) | complete | 0 | Lead audit + integration: all five campaign seeds (d4 M=108, d5 M=367, d6 M=1118, d7 M=3686, d8 M=12143) pass an independent three-method exact 0-conflict verification; the d4/d5/d6 seeds have no insertable point and no ... |
| `lq-p1-w01` | computer-assisted (exact arithmetic) | complete | 0 | NO d=5 IMPROVEMENT: best verified M=367 is the read-only seed, re-verified 0-conflict by two independent exact methods (bitmask + direct cyclic Chebyshev); no 368-point witness was found. Seed exact field stats over Z_7^... |
| `lq-p1-w02` | computer-assisted (exact arithmetic) | complete | 0 | d=5 LNS/plateau search from the verified M=367 seed in Z_7^5 found NO independent set larger than 367 (best verified M=367 = the read-only seed only; no new witness; 367 does NOT beat the certified baseline because 367 <... |
| `lq-p1-w03` | numerical | complete | 1 | At d=5 in Z_7^5 the read-only M=367 seed is independently exact-verified (two methods) as a 0-conflict baseline witness (rate 367^(1/5)=3.257865966783516, SHA-256 56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f... |
| `lq-p1-w04` | numerical | complete | 0 | Full dense 0-1 MILPs over Z_7^d (SciPy 1.18.1/HiGHS 1.12.0; clique inequalities + WLOG origin fix + valid fiber-alpha cuts): d=2 returns HiGHS Optimal M=10 with gap 0 (d2_cuts1, cliques + 1-D line cuts <=3 only; d2_allcu... |
| `lq-p1-w05` | computer-assisted (exact arithmetic) | complete | 0 | The read-only d=5 M=367 seed is re-verified by two independent exact methods as a 367-point zero-conflict set in Z_7^5 (file SHA-256 d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0), and exact local repa... |
| `lq-p1-w06` | numerical | complete | 0 | NO d=6 IMPROVEMENT: best verified M=1118 is the read-only seed only, exact 0-conflict by direct counting and independent FFT cross-check. Reconstructed Phi_I = 1_I * K_1^{tensor 6} on Z7^6 has min=1, max=18, mean=6.92757... |
| `lq-p1-w07` | numerical | complete | 0 | At d=6, the read-only seed M=1118 independent set in Z_7^6 passes exact two-method zero-conflict verification (direct cyclic Chebyshev over all 624403 pairs and big-integer 729-offset bitmask intersection); deterministic... |
| `lq-p1-w08` | numerical | complete | 0 | Best verified d=6 discrete packing size is M=1118, the read-only campaign seed re-verified with 0 pairwise conflicts by two independent exact methods (direct cyclic-coordinate check and 7^6-bit big-integer bitmask); no z... |
| `lq-p1-w09` | computer-assisted (exact arithmetic) | complete | 2 | Constructed and independently exact-verified a 0-conflict discrete code of M=1120 points in Z_7^6 (seed M=1118, gain +2), plus two M=1119 witnesses from independent LNS seeds. This is an intermediate d=6 integer record o... |
| `lq-p1-w10` | computer-assisted (exact arithmetic) | complete | 0 | Exact profiling and release-pool analysis of the provided d=6 M=1118 seed: the seed is zero-conflict (two-method verified), maximal in Z_7^6, and no single-point release-and-repack move can improve it (0/1118 points admi... |
| `lq-p1-w11` | numerical | complete | 0 | For d=7 the M=3686 seed (sha256 a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a) is exactly verified 0-conflict by two independent methods; its weighted Lovasz field Phi_I has mean 0.833154587475554, var... |
| `lq-p1-w12` | numerical | complete | 0 | Starting from the read-only d=7 seed M=3686 (re-verified exactly by two independent methods), exhaustive void-centre LNS over all 10,215 distinct covering sets of size <=2 and 122 (x5,x6)-cell-fiber remove-and-repack pro... |
| `lq-p1-w13` | numerical | complete | 0 | d=7 Z7^7 SA/PT track: NO zero-conflict set of size >3686 was found; best verified M for d=7 remains the read-only seed M=3686. The seed is exactly verified zero-conflict by two independent methods (Python big-integer bit... |
| `lq-p1-w14` | computer-assisted (exact arithmetic) | complete | 0 | The d=7 M=3686 seed is verified zero-conflict by three exact methods, and exact exhaustive release-and-repack of every single base cell (all 16,807 2D fibers over coordinates 5,6, occupied and free) and every single 1D l... |
| `lq-p1-w15` | computer-assisted (exact arithmetic) | complete | 0 | The d=7 M=3686 seed is exactly verified 0-conflict and has a 5D-prefix/2D-tail decomposition into 710 prefixes over 21 occupied tail cells (8 exact tail-pattern groups), hiding four 367-element d=5 independent sets; in t... |
| `lq-p1-w16` | computer-assisted (exact arithmetic) | complete | 0 | Exact reconstruction on Z_7^8 of the d=8 field Phi_I=(1_I*K_1^{otimes 8}) for the read-only M=12143 seed (SHA-256 79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59; 0 conflicts by exact sparse integer conv... |
| `lq-p1-w17` | computer-assisted (exact arithmetic) | complete | 1 | Exact re-verification of the d=8 starting seed S (M=12143 points in Z_7^8, seeds/d8_M12143.txt): 0 conflicts by two independent exact methods (row-level big-integer bitmasks; direct cyclic Chebyshev pairwise test), and a... |
| `lq-p1-w18` | computer-assisted (exact arithmetic) | complete | 0 | d=8 exact evidence: the read-only seed seeds/d8_M12143.txt (SHA-256 79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59, M=12143) is verified 0-conflict by two independent exact methods (big-integer bitmask ... |
| `lq-p1-w19` | computer-assisted (exact arithmetic) | complete | 0 | The d=8 seed seeds/d8_M12143.txt (M=12143, 0 conflicts by two exact methods, SHA-256 79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59) is unchanged as the best verified M: exact release-and-repack found n... |
| `lq-p1-w20` | computer-assisted (exact arithmetic) | complete | 0 | Exact two-method verification of the read-only d=8 seed M=12143 (0 conflicts; sha256 79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59), exact 6-type fiber-lift decomposition over 67 prefix triples in Z7^3... |
| `lq-p1-w21` | computer-assisted (exact arithmetic) | complete | 0 | Explicit algebraic/coset/product constructions for C7^d (d=5..8) were built and two-method exact-verified at sizes d5=343 (linear code k=3 and coset-union lift r=3 alpha=7), d6=1101 (seed_d5 x A1 product), d7=3670 (seed_... |
| `lq-p1-w22` | computer-assisted (exact arithmetic) | complete | 0 | Independent exact audit only (no record claim). Recovery-pass final outcome: seeds d4..d8 still PASS both exact zero-conflict methods with matching SHA-256 (M=108,367,1118,3686,12143). Final Pod-1 witness_*.json scan ind... |
| `lq-p1-w23` | numerical | complete | 0 | Provenance audit: exp143/exp144 do not exist in this checkout (only the prompt's own citation at COMMON_BRIEF.md:103; prior exp ledger/index stops at exp133), while prior Lovasz-field material exists (Stage-26 Cycle-1 Ph... |

## Member files and blocked items

### `lq-pod1` — computer-assisted (exact arithmetic) (lead)
- Assignment: Pod coordination, ROSTER/POD_REPORT, independent exact verification of all pod witnesses, final integration.
- Dir: `agents/lead/`; files=27 (runnable scripts=7, captured outputs=20)
- Evidence complete: True; submission_error: None
- Blocked/limit: none stated

### `lq-p1-w01` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=5 Lovasz-field variance minimization + deep-void insertion (reconstruct Phi_I; exp143/144 provenance).
- Dir: `agents/lq-p1-w01/`; files=21 (runnable scripts=6, captured outputs=15)
- Evidence complete: True; submission_error: None
- Blocked/limit: Only exact single-relocation variance descent completed (2 moves on d5); full swap/LNS/annealing variance campaign interrupted by the restart; no 368-point witness found.
- Blocked/limit: Negative search evidence only; no impossibility proof for M=368.

### `lq-p1-w02` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=5 LNS + tabu search from M=367 seed.
- Dir: `agents/lq-p1-w02/`; files=28 (runnable scripts=10, captured outputs=18)
- Evidence complete: True; submission_error: None
- Blocked/limit: Session interruption prevented a depth>=2 plateau BFS or full tabu/SA walk; the negative result is a bounded local search, not a proof that alpha(C7^5)=367.

### `lq-p1-w03` — numerical (worker)
- Assignment: d=5 simulated annealing / parallel tempering.
- Dir: `agents/lq-p1-w03/`; files=20 (runnable scripts=10, captured outputs=10)
- Evidence complete: True; submission_error: None
- Witness: `agents/lq-p1-w03/witness_d5_M367_seed.json` (d=5, M=367, sha256=56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f, lead_pass=True, shared=verified)
- Blocked/limit: Heuristic non-exhaustive searches; production-length parallel-tempering ramp was not completed; heavy shared-CPU contention limited search volume.

### `lq-p1-w04` — numerical (worker)
- Assignment: d=5 exact 0-1 ILP with SciPy/HiGHS, with d=4 validation.
- Dir: `agents/lq-p1-w04/`; files=42 (runnable scripts=6, captured outputs=36)
- Evidence complete: True; submission_error: None
- Blocked/limit: scipy.optimize.milp has no MIP start and the clique LP is weak; d4 MILP (240s) incumbent 91, dual bound 121, gap 32.97%; d5 MILP hit its 60s requested time limit during presolve with no incumbent and no dual bound. No optimality claim for d4/d5 and no claim that M=368 is infeasible.

### `lq-p1-w05` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=5 P4-tail and fiber/slice-release lifts.
- Dir: `agents/lq-p1-w05/`; files=26 (runnable scripts=8, captured outputs=18)
- Evidence complete: True; submission_error: None
- Blocked/limit: Local rigidity rules out only the tested neighborhoods (all single-point removals, 2,738 pair removals, 35 coordinate 1D fibers, 490 coordinate 2D slices); larger multi-fiber unions or sheared-form release were identified but not executed before the restart.

### `lq-p1-w06` — numerical (worker)
- Assignment: d=6 Lovasz-field variance minimization + deep-void insertion.
- Dir: `agents/lq-p1-w06/`; files=39 (runnable scripts=8, captured outputs=31)
- Evidence complete: True; submission_error: None
- Blocked/limit: An earlier `r=1 M=1119` line was a FALSE POSITIVE from a seed-array-index vs flat-index bug; it is retracted in CORRECTION_NOTE.md, corrected r=1..8 scan gives best gain 0, and construct_witness_1119.py failed with no improving move. M=1119 is NOT a record from this worker.
- Blocked/limit: Restart cut the longer variance/LNS campaign; only the listed 5 variance runs and LNS scans are claimed.

### `lq-p1-w07` — numerical (worker)
- Assignment: d=6 LNS + tabu search from M=1118 seed.
- Dir: `agents/lq-p1-w07/`; files=11 (runnable scripts=7, captured outputs=4)
- Evidence complete: True; submission_error: None
- Blocked/limit: Negative exact/heuristic LNS k=1..20 and fiber probes only; not a global optimality proof; d6 target M>=1198 far above seed.

### `lq-p1-w08` — numerical (worker)
- Assignment: d=6 simulated annealing / parallel tempering.
- Dir: `agents/lq-p1-w08/`; files=24 (runnable scripts=8, captured outputs=16)
- Evidence complete: True; submission_error: None
- Blocked/limit: Restart interrupted planned multi-seed long LNS runs and the fixed-cardinality swap parallel-tempering engine (sa_swap_d6.py was never written); only a 20.1s single-seed LNS trial was captured. Negative heuristic evidence only.

### `lq-p1-w09` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=6 multi-slice CP/MILP and band-structured search (HiGHS).
- Dir: `agents/lq-p1-w09/`; files=79 (runnable scripts=20, captured outputs=59)
- Evidence complete: True; submission_error: None
- Witness: `agents/lq-p1-w09/witness_d6_M1119.json` (d=6, M=1119, sha256=53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e, lead_pass=True, shared=verified)
- Witness: `agents/lq-p1-w09/witness_d6_M1120.json` (d=6, M=1120, sha256=ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7, lead_pass=True, shared=verified)
- Blocked/limit: M=1120 and M=1119 are intermediate integer records only, below the certified-baseline threshold M>=1198 for d=6; LNS plateaued at M=1120 over ~37k-iteration runs.
- Blocked/limit: Two-layer band MILPs were exact-optimal equal to current for 4 coordinate pairs and timed out inconclusively for the other 4 (not obstructions).
- Blocked/limit: Byte-identical duplicate witness copies (*_lq-p1-w09.json) were removed by the lead during finalization to satisfy the shared verifier's global.unique_id check; canonical witness_d6_M1120.json and witness_d6_M1119.json remain unchanged (SHA-256 ed86c4fe... and 53f0c2b0...).

### `lq-p1-w10` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=6 P4-tail and fiber/slice-release lifts.
- Dir: `agents/lq-p1-w10/`; files=9 (runnable scripts=4, captured outputs=5)
- Evidence complete: True; submission_error: None
- Blocked/limit: After the restart no long searches were run; P4-tail shift/swap/gluing was not executed (only tail-structure profiling). Exact MIS on fiber/slice/ball allowed pools (sizes up to 1633) was not solved; pool sizes are upper-bound windows only.

### `lq-p1-w11` — numerical (worker)
- Assignment: d=7 Lovasz-field variance minimization + deep-void insertion.
- Dir: `agents/lq-p1-w11/`; files=11 (runnable scripts=4, captured outputs=7)
- Evidence complete: True; submission_error: None
- Blocked/limit: Harness restart interrupted iterative variance descent and multi-restart LNS; completed exact seed/void stats, exact one-move relocation gradient, and a sampled 500-cell deep-void LNS probe.

### `lq-p1-w12` — numerical (worker)
- Assignment: d=7 LNS + tabu search from M=3686 seed.
- Dir: `agents/lq-p1-w12/`; files=28 (runnable scripts=9, captured outputs=19)
- Evidence complete: True; submission_error: None
- Blocked/limit: Negative result is exact only for the enumerated <=2-cover moves under greedy reinsertion and 122 fiber-cell probes under greedy refill; not a proof that alpha(C7^7)=3686. Deeper tabu/larger exact k-for-(k+1) repacking was not completed.

### `lq-p1-w13` — numerical (worker)
- Assignment: d=7 simulated annealing / parallel tempering.
- Dir: `agents/lq-p1-w13/`; files=22 (runnable scripts=6, captured outputs=16)
- Evidence complete: True; submission_error: None
- Blocked/limit: No zero-conflict M>=3687 found; short parallel tempering never reached E=0 and the seed has no 1->2 free release. Longer/deeper search is needed; no impossibility claim.

### `lq-p1-w14` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=7 fiber-release and local-release exact search beyond map §3.
- Dir: `agents/lq-p1-w14/`; files=24 (runnable scripts=7, captured outputs=17)
- Evidence complete: True; submission_error: None
- Blocked/limit: Multi-cell releases (>=2 base cells jointly, e.g. old section-3-style 1-4 occupied fibers / free-cell clusters) were not completed before the restart; no claim is made there.

### `lq-p1-w15` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=7 P4-tail, band, and structured lifts.
- Dir: `agents/lq-p1-w15/`; files=32 (runnable scripts=10, captured outputs=22)
- Evidence complete: True; submission_error: None
- Blocked/limit: No long multi-prefix LNS/gluing run was performed after the restart; escaping coordinate-wise maximality needs that search or a different split/structured lift. M>=3904 not reached.

### `lq-p1-w16` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=8 Lovasz-field variance minimization + deep-void insertion.
- Dir: `agents/lq-p1-w16/`; files=16 (runnable scripts=3, captured outputs=13)
- Evidence complete: True; submission_error: None
- Blocked/limit: Only exhaustive k=1 swap search was completed; variance annealing / k>=2 conflict-cluster LNS was not run because of the restart; the gap to M=12721 remains open.

### `lq-p1-w17` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=8 LNS + tabu search from M=12143 seed.
- Dir: `agents/lq-p1-w17/`; files=23 (runnable scripts=8, captured outputs=15)
- Evidence complete: True; submission_error: None
- Witness: `agents/lq-p1-w17/witness_d8_M12143_baseline_reverified.json` (d=8, M=12143, sha256=e6f3080976cdf6458d7372b34f629974af54ef7639588fccb2cf50921aef11bc, lead_pass=True, shared=verified)
- Blocked/limit: Restart interrupted the assigned LNS/tabu loop, so no LNS/tabu result is claimed; r=6 star scan was killed before any output (setup-only, NOT a negative result); small_exchange_scan_T5 is superseded by the corrected star_gain_exact_T5.

### `lq-p1-w18` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=8 simulated annealing / parallel tempering.
- Dir: `agents/lq-p1-w18/`; files=22 (runnable scripts=12, captured outputs=10)
- Evidence complete: True; submission_error: None
- Blocked/limit: Restart cut the SA/PT production search (primitives benchmarked only); large fibers (sizes 341/359/367) were not solved exactly; best M remains 12143.

### `lq-p1-w19` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=8 fiber-release / slice-repacking local optimization.
- Dir: `agents/lq-p1-w19/`; files=30 (runnable scripts=10, captured outputs=20)
- Evidence complete: True; submission_error: None
- Blocked/limit: Exact optimization of large slice/two-slice pools (28k-342k points) and the interrupted exact-window run are unfinished (one window hit a node limit with incumbent 109, not proved optimal); no M>=12144 found.

### `lq-p1-w20` — computer-assisted (exact arithmetic) (worker)
- Assignment: d=8 P4-tail / tail-lift / structured-symmetry search.
- Dir: `agents/lq-p1-w20/`; files=26 (runnable scripts=16, captured outputs=10)
- Evidence complete: True; submission_error: None
- Blocked/limit: Fixed-fiber lift is locally saturated; improvement requires a different catalyst/fiber design, and the exact fixed-fiber MILP optimum (3430 binaries) is unsettled because the sign-correct solve did not finish/save before interruption.

### `lq-p1-w21` — computer-assisted (exact arithmetic) (worker)
- Assignment: Explicit algebraic / coset / product / structured constructions for d=5..8.
- Dir: `agents/lq-p1-w21/`; files=25 (runnable scripts=9, captured outputs=16)
- Evidence complete: True; submission_error: None
- Blocked/limit: Quotient-coset search was completed only for d=5 (random maps, non-exhaustive; alpha=8/53 not found, no optimality proof); d=6..8 coset-union lifts, d4-seed translation/gluing and cyclic-orbit families were not completed before the restart.

### `lq-p1-w22` — computer-assisted (exact arithmetic) (worker)
- Assignment: Independent exact verifier, witness audit, and Lovasz-field void statistics (audit role).
- Dir: `agents/lq-p1-w22/`; files=28 (runnable scripts=5, captured outputs=23)
- Evidence complete: True; submission_error: None
- Blocked/limit: Audit-only role; no record claim. Final independent scan: 6 Pod-1 witness files pass (4 unique SHA-256 digests), 0 fail; no blockers.
- Blocked/limit: Witness scan found 6 files including two byte-identical duplicate copies from w09; the lead removed those duplicates before the final shared-verifier run. The 4 canonical witness files (d5 M=367 baseline, d6 M=1119, d6 M=1120, d8 M=12143 baseline) all pass.

### `lq-p1-w23` — numerical (worker)
- Assignment: exp143/exp144 provenance audit + reconstruction of Lovasz-field variance machinery on d=5 and d=6 seeds.
- Dir: `agents/lq-p1-w23/`; files=24 (runnable scripts=7, captured outputs=17)
- Evidence complete: True; submission_error: None
- Blocked/limit: exp143/exp144 are absent from the checkout (prior ledger stops at exp133), so the Lovasz-field observable was reconstructed from definition; the search was local/bounded heuristic, so absence of improvement is exact only for tested neighborhoods, not an optimality proof.

## Pod-level blockers and limitations

- No Pod-1 member produced a 0-conflict discrete witness with M > (3.2588407547461085)^d for d=5..8; the certified lower bound is unchanged.
- Best new Pod-1 result: d=6 intermediate integer records M=1120 and M=1119 (lq-p1-w09 LNS from seed M=1118), exact-verified by the worker, the lead's three-method verifier, the Pod-6 shared verifier, and the independent Pod-1 audit. They are BELOW the certified-baseline threshold M>=1198 for d=6 and must not be reported as certified improvements.
- d=5 M=368 not found; d=7 M>=3687 not found; d=8 M>=12144 not found. All negative search statements are finite-neighborhood/heuristic, not global optimality or impossibility proofs.
- exp143/exp144 do not exist in this checkout (prior experiment ledger ends at exp133); the Lovasz-field observable was reconstructed from definition. With literal integer kernel K_1=1_{-1,0,1} the field is integer-valued so Phi<0.7 is exactly Phi=0 and every seed has zero insertable points; the c1-weighted kernel yields the nonzero deep-void counts reported by workers (e.g. d5 512, d6 18249, d7 170790, d8 1153426).
- The harness restart interrupted long-running searches; all 23 existing workers were re-engaged via messages (no new workers spawned, official roster 24 preserved) and finalized from durable on-disk checkpoints. lq-p1-w06's README/submission metadata was completed by the lead from its on-disk outputs and CORRECTION_NOTE after the worker stalled; its scientific results are its own.
- Pod-6 shared verifier final run passed all 4 canonical Pod-1 witness files (0 failed): 2 intermediate d6 witnesses (M=1120, M=1119) and 2 baseline-reference copies (d5 M=367, d8 M=12143). The independent Pod-1 audit (lq-p1-w22) had earlier verified 6 files including two byte-identical duplicate copies from w09; the lead removed those duplicates before the final shared-verifier run so its global.unique_id check passes.
- No Pod-1 search certifies global optimality of the seed sizes; all negative search statements are finite-neighborhood/run-specific (each agent README states its exact scope).
- The harness restart interrupted long-running searches; artifacts on disk are the durable checkpoints and exact outputs, and all 23 workers were re-engaged to finalize from disk without spawning replacements.

## Provenance: exp143 / exp144

Absent from this checkout (audited by lq-p1-w23; prior experiment ledger stops at exp133). The Lovasz-field observable Phi_I = 1_I * K_1^{otimes d} with K_1 = 1_{(-1,0,1)} was reconstructed from its definition; with integer K_1 the observable is integer-valued, so 'Phi_I < 0.7' is exactly 'Phi_I = 0'.

## Verification infrastructure

- Lead independent exact verifier: `agents/lead/verify_exact.py` -> `agents/lead/lead_verify_report.json` (all seeds and all `witness_*.json` pass).
- Shared Pod-6 verifier final run on the Pod-1 witnesses: `agents/lead/shared_verifier_report.json` / `.txt` (4/4 passed, 0 failed; accepted_as_certificate=4).
- No Pod-1 witness is an upper-bound claim; no Buckets 1-37 closed engine is revived.
