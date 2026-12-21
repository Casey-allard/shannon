# Pod 3 Round-1 report — world-record lower-bound push: d=10 and non-K5 high-d

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Timeline:** tree `tree-a7e8c2de89848c9d`; tasks `qd-pod3`; shared task `task-37`
- **Pod:** `pod3_lower_bound` (`runs/round1/pod3_lower_bound/`)
- **Headcount:** **24** = 1 lead (`qd-pod3`) + 23 direct workers (`qd-p3-w01..w23`), exactly as in `ROSTER.json`; no further agents spawned.
- **Seats:** d=10 (12) = lead `qd-pod3` + `qd-p3-w01..w11`; non-K5 high-d (12) = `qd-p3-w12..w23` (d7,d8,d9,d11,d12).
- **Baseline:** `B = 3.2588407547461085`; `M` in `Z7^d` beats `B` iff `M*10^(16d) > 32588407547461085^d` (exact integers).
- **True thresholds:** d7=3904, d8=12721, d9=41455, d10=135093, d11=440246, d12=1434689. (d8 12566 and d9 40948 are intermediate milestones only, below baseline.)
- **Machine-readable:** `ROSTER.json`, `POD_REPORT.json`; per-member artifacts in `agents/<name>/`.

## Executive summary

- Member artifacts at aggregation time: **24/24 submission.json**, **24/24 README.md**; 1196 files; 78 discrete_z7 witness JSONs catalogued.
- **Baseline-beating witnesses in Pod 3: 0.** No witness in this pod exceeds the certified lower bound; the certified corridor is unchanged.
- **Best d=10 materialized witnesses:** `M=134705` (seed, Gao binary product 367^2+16, sha256 c44357cc...) and **`M=134753`** (canonical Polak-Schrijver t=8 gadget Gao product 367^2+8^2; recovered independently by w02 and w03). **M=134753 is a recovery/equal of the prior campaign's BPZ d10 record, not a new world record.** Threshold for a baseline beat at d10 is 135093 (340 short).
- Both d10 best witnesses are **maximal** under single-point addition (0 addable points among all 7^10 cells; exact bitset over 16807 first-layer cosets x 16807 second-layer cells).
- Best verified d=7..12 witnesses are pure products / heterogeneous Gao lifts, all far below baseline thresholds (see best-per-dimension table). Non-K5 twisted-phase BP/domain-wall/Gibbs searches found no candidate beating the seeds or baseline.

### Retracted provisional claim (negative evidence)

- During recovery a provisional d10 witness `M=135002` was announced to workers. It was **invalid** and is quarantined in `agents/qd-pod3/rejected_artifacts/` (with pinned verifier rejection report: conflict pair [44744,134938]); root cause: a 2-D mask typo `forbidden[W-1] &= mask_last` indexing row 262 instead of the last bit-word column. Corrected computation gives 0 addable points for the 134753 witness. No M>134753 witness is claimed.

## Best materialized witnesses by dimension

| d | M | root | threshold | beats baseline | witness | agent |
|---:|---:|---|---:|:---:|---|---|
| 12 | 1352762 | 3.2429116452 | 1434689 | False | `qd-p3-w21-d12-product-M1352762-v1.json` | qd-p3-w21 |
| 11 | 411232 | 3.2387060797 | 440246 | False | `witness_gao_d56_d11_M411232.json` | qd-p3-w15 |
| 10 | 134753 | 3.2580207373 | 135093 | False | `witness_d10_M134753_canonicalPS.json` | qd-p3-w02 |
| 9 | 39652 | 3.2427864091 | 41455 | False | `witness_qd-p3-w20-hetero-Gao-d9-M39652-canonicalPS.json` | qd-p3-w20 |
| 8 | 12143 | 3.2399682128 | 12721 | False | `seed_d8_M12143.json` | qd-p3-w12 |
| 7 | 3686 | 3.2322720321 | 3904 | False | `witness_best_d7_M3686.json` | qd-p3-w14 |
| 6 | 1120 | 3.2225747786 |  | False | `factor_d6_M1120.json` | qd-p3-w16 |
| 5 | 367 | 3.2578659668 |  | False | `factor_d5_M367.json` | qd-p3-w16 |
| 4 | 108 | 3.2237097955 |  | False | `factor_d4_M108.json` | qd-p3-w16 |
| 3 | 33 | 3.2075343300 |  | False | `d3_M33_reference.json` | qd-p3-w14 |
| 2 | 10 | 3.1622776602 |  | False | `d2_M10_reference.json` | qd-p3-w14 |
| 1 | 3 | 3.0000000000 |  | False | `witness_d1_M3.json` | qd-p3-w22 |

## Member status

| agent | seat | files | README | submission | status | witnesses |
|---|---|---:|:---:|:---:|---|---:|
| qd-pod3 | d10 | 35 | yes | yes | completed_negative_with_retraction | 0 |
| qd-p3-w01 | d10 | 18 | yes | yes | complete (computer-assisted exact analysis; no new witness; no M>134705; no baseline-beating witness) | 0 |
| qd-p3-w02 | d10 | 26 | yes | yes | computer-assisted (exact arithmetic); no baseline-beating witness. Best d=10 witness M=134753 is a recovery/equal of the prior BPZ d=10 record, not a new world record; the canonical Gao d=10 code is maximal (0 single-point-addable vertices). | 1 |
| qd-p3-w03 | d10 | 42 | yes | yes | computer-assisted (exact arithmetic); no baseline beat; no new record | 1 |
| qd-p3-w04 | d10 | 46 | yes | yes | complete_no_new_record_exact_ceilings_and_verified_subthreshold_realizations | 2 |
| qd-p3-w05 | d10 | 50 | yes | yes | completed_no_improvement | 0 |
| qd-p3-w06 | d10 | 25 | yes | yes | completed_with_honest_negative_result | 0 |
| qd-p3-w07 | d10 | 32 | yes | yes | computer-assisted (exact bitset / MILP negative result; restricted MILPs exact, unrestricted per-coset MILP time-limited) | 0 |
| qd-p3-w08 | d10 | 33 | yes | yes | computer-assisted (exact arithmetic) for theta/Hoffman/Gao-profile bounds; numerical for float LP solves (LP floors match rigorously proved theta floors) | 0 |
| qd-p3-w09 | d10 | 50 | yes | yes | complete_exact_search_no_baseline_beat | 1 |
| qd-p3-w10 | d10 | 34 | yes | yes | completed_negative_exact_classification_no_new_witness | 1 |
| qd-p3-w11 | d10 | 56 | yes | yes | complete_honest_negative_with_independent_audit | 1 |
| qd-p3-w12 | nonK5 | 110 | yes | yes | complete_honest_negative_no_baseline_beat | 14 |
| qd-p3-w13 | nonK5 | 46 | yes | yes | explored_negative_no_improvement | 3 |
| qd-p3-w14 | nonK5 | 32 | yes | yes | completed_negative_no_new_record | 3 |
| qd-p3-w15 | nonK5 | 40 | yes | yes | complete at round1 wrap-up (exact enumeration + materialized intermediate d11 Gao witness M=411232; NO baseline-beating witness; NO M>=440246; pinned verifier still running/pending, honestly recorded) | 2 |
| qd-p3-w16 | nonK5 | 68 | yes | yes | completed_exact_negative_no_baseline_beat | 15 |
| qd-p3-w17 | nonK5 | 47 | yes | yes | computer-assisted (exact arithmetic); no baseline-beating witness; negative bounded search | 3 |
| qd-p3-w18 | nonK5 | 28 | yes | yes | computer-assisted (exact arithmetic); honest negative on baseline target; no baseline-beating witness; no corridor movement | 1 |
| qd-p3-w19 | nonK5 | 35 | yes | yes | partial_exact_no_baseline_beating_witness; target M>=3904 not reached; no corridor movement | 3 |
| qd-p3-w20 | nonK5 | 60 | yes | yes | computer-assisted exact arithmetic; below baseline target (no baseline beat, no corridor movement) | 2 |
| qd-p3-w21 | nonK5 | 72 | yes | yes | completed_with_verified_sub_baseline_product_witnesses; no baseline-beating witness; no local-search improvement found; d12 pinned verifier still running at wrap-up (own exact C verifier + block lemma passed) | 3 |
| qd-p3-w22 | nonK5 | 46 | yes | yes | completed_no_baseline_beat | 5 |
| qd-p3-w23 | nonK5 | 165 | yes | yes | complete_honest_negative_no_baseline_beat | 14 |

## Key mathematical findings

- **d10 seed structure (lead, w01, w05, w06, w07, w11):** M=134705 uses 738 first-layer cosets with fibre-size histogram {363:363, 4:367, 9:4, 358:4}; exact blocker census over all 7^10 cells shows 0 single-point addable cells; exhaustive exact k=2 swaps (151,919 blocker pairs) gain in {-1,0} and k=3 swaps (1,030,460 triples) gain in {-2,-1,0}: zero positive-gain swaps; all 371 small-coset refills (allowed <=13) have exact alpha equal to old fibre size; w06 further proves exact alpha=363 for the 336 large masks of size 15867 and the 27 masks of size 15401 (subset sandwich); only the 4 size-358 cosets with allowed 14566 remain open (358<=alpha<=392).
- **d10 canonical-PS recovery (w02, w03):** the canonical Polak-Schrijver 367-code has 8 private pairs (profile (367,8,367,322,26,19)); the Gao binary product is 134753 = 367^2+8^2 (root 3.2580207372932457, 340 short of 135093), maximal (0 addable). Both recovered independently; w03 gives exact length-2 non-binary outer-code ceilings over the public 7-symbol alphabet (q<=5 -> pure product 134689; q=6,7 -> 134753).
- **d10 Gao profile ceiling (w08):** for a=s=367 the binary Gao product is 367^2 + t1*t2, so a baseline beat needs t1*t2 >= 404 (e.g. t>=21 symmetric); with t<=20 max is 135089 < 135093. w09: exhaustive seed gadgets (1322 orientations x 16807 translates) best 134705; canonical PS 32 valid orientations; alternate prior d5 code gives verified d10 M=134714. Non-binary/profile arithmetic gives no lower ceiling (conditional alpha5<=367 ceiling 168178; alpha5<=401 ceiling 200801); missing object: d5 367-code with >=21 compatible private pairs.
- **d10 spectral/LP bounds (w04, w08):** theta(C7)^5 = 401.9426585... (integer ceiling alpha(C7^5)<=401); theta(C7)^10 = 161557.9007229...; Delsarte LP over 286 orbit types reproduces theta^10 = 161557.90072288...; exact Hoffman d10 floor 59,585,908; clique-coclique 275,854. Coset-partitioned blowups of period 7^k for k>=6 excluded arithmetically (no multiple of 7^k in [135093,161557]).
- **d10 twist/fibre/outer-code/MILP searches (w03,w04,w06,w07,w10,w11):** no construction exceeding 134753; w07 exact block-uniform DP (440 options) and all 738 radius-1 local MILPs prove optimum exactly 134705 for the seed support; w10 exact twist classification (only global translations / isometries preserve); w11 sparse drop-and-refill ILS best remains 134705. Unrestricted global MILP / giant cavity component remain unsolved (no global alpha(C7^10) claim).
- **Exact small-d values (w16, w22, w23):** M(1)=3, M(2)=10 (exact via HiGHS MILP + exhaustive DP), M(3)=33 (reference witness verified; exact optimum not proved: 33<=alpha<=36), M(4)=108, M(5)=367, M(6)=1120, M(7)=3686, M(8)=12143, M(9)>=39652 (w20 heterogeneous Gao d4xd5; +16 over prior 39636), M(10)<=134753, M(11)>=411232 (w15 heterogeneous d5xd6 Gao; pure product best 411040), M(12)>=1352762 (product 367 x 3686; threshold 1434689).
- **Non-K5 high-d twisted searches (w12..w23):** twisted-phase k0!=0 BP/WP decimation breaks k0=0 translation lock-in from iteration 0 (messages non-uniform, tilts give disjoint sets) but produces smaller codes than the structured seeds (w12 d8 best new 11553 < 12143; w13 d9 best own 31213 < 39652; w14 d7 best new 3566/3674 < 3686; w18 d11 BP returns optimum 411040 of c=1 shell). Exact constraint correction: the clique constraints are at-most-one in every 2^d box (3^d boxes are not cliques). Domain-wall/cyclic-layer stitching (w17: d8 M8631, d7 M3686), d4/d3 lifts (w19: d7 M3566; w22: d8 M11668, d9 M39644 both pinned verified), d9 slab/clique bounds (w20) and w21 Gibbs/exact repair did not reach baseline thresholds.
- **d11/d12 Gao upper bounds (w15,w16):** d11 splits 3+8 <=408183, 4+7 <=405630, 5+6 <=412678 (<440246); d12 binary Gao max <=1,367,882 (<1,434,689). All below baseline thresholds. w23 independent ledger: 332 JSON scanned, 64 discrete_z7 candidate files, 43 unique point sets, 0 baseline-beating; retracted w03 M=135002/135036 flagged invalid with explicit conflict pairs.

## Honest blockers / limitations

- No d10 construction reached the 340-point gap from 134753 to 135093; the two best codes are maximal and rigid under exact k<=2 (and k=3 on the seed) swaps and all single-coset refills except 4 open size-358 allowed sets.
- Large-coset refill alpha: w06 proves exact alpha=363 for 363 of the 367 large masks; only 4 size-358 cosets (allowed 14566) remain open with 358<=alpha<=392. Unrestricted global per-coset MILP and the giant c<=2 cavity component (158,690 candidates) are unsolved, so global alpha(C7^10) is NOT claimed.
- Non-K5 d7..d12 searches did not beat baseline thresholds; best new results are heterogeneous Gao/product witnesses: d9 39652 (w20, +16), d11 411232 (w15, +192), d12 1352762 (w21; verified by w16/w23 exact checkers and pinned for factors). w15 d11 M=411232 and w21 d12 pinned-verifier runs were still pending at wrap-up (structural exact checks / independent exact box-sum checks passed; recorded honestly as pending).
- d11 best 411232 and d12 best 1352762 are far below thresholds 440246 and 1434689 (deficits 29,014 and 81,927).
- Provisional M=135002 (lead) and M=135002/135036 (w03) were invalid mask-bug artifacts; both rejected/quarantined; w03 corrected to 0 addable. No valid witness above M=134753 exists in Pod 3.

