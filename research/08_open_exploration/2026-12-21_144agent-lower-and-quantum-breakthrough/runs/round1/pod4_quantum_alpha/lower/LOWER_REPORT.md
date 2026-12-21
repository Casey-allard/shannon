# Lower half of Pod 4 — LOWER REPORT (task-26, tree-cf3b9aaf4be9b9c1)

**Verdict:** No 11-message zero-error entanglement-assisted POVM code was constructed. Lower half provides: exact general beta/block-frame constraints and restricted no-gos (commuting m<=10; rank-tight vertex theorem; full-rank-effect bound theta(G[U])<=39/4; classical-support saturation; all-sites-active rigidity R2/R3); extensive numerical negative evidence for r=2..16 (K=1 frame ansatz), general PSD beta/block-frame K>1 at r=3..12, and SDP/spectral relaxations (theta=theta'=11.0069157, so theta does not exclude m=11). Independent audit of all 135 saved rho/beta/Y candidates found 0 feasible at 1e-12; the smallest near-feasible residual is 4.86e-5 (W05 general POVM r=5 complex, cross_product_fro_max), far above the 1e-12 witness threshold, so it is NOT a code or certificate. Bracket 10 <= alpha*(C7^2) <= 11 unchanged; no float-only claim recorded as exact.

- `alpha*(C7⊠²) in {10,11}` remains the verified bracket; **no m=11 POVM code** was constructed or found.
- Roster headcount: **12** (1 lead + 11 direct workers, no further spawning).
- Shared Pod-6 m=10 control: `ok=True`, status `checked_noncertificate`, summary `{'accepted_as_certificate': 0, 'checked': 1, 'failed': 0, 'passed': 1}`.

## Lead numerical results

| rank r | K=1 best Fo (rank-one-per-site, m=11) | K=r / K>1 general block best Fo |
|---:|---:|---:|
| 3 | 0.444714 | r3_K3: 0.785675, r3_K2: 0.881736 |
| 4 | 0.312552 | r4_K4: 0.596932, r4_K2: 0.641038 |
| 5 | 0.240308 | r5_K5: 0.498807 |
| 6 | 0.194684 | r6_K6: 0.386665 |
| 7 | 0.163663 | — |
| 8 | 0.1407 | — |
| 9 | 0.126291 | — |
| 10 | 0.114141 | — |
| 11 | 0.196121 | — |
| 12 | 0.208184 | — |
| 13 | 0.200418 | — |
| 14 | 0.178393 | — |
| 15 | 0.160071 | — |
| 16 | 0.148377 | — |

All m=10 calibrations for r=3..8 were feasible (`Fo=0`, all residuals 0).

## Independent audit of all saved rho/beta candidates

`lead_candidate_audit.py` scanned 241 `.npz` files, checked 135 rho+beta / Y-factor candidates with `common.verify_ensemble`, and found **0** feasible at 1e-12. Smallest residual metric: `4.86169659627599e-05` in `agents/lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz`.

| residual metric | file |
|---:|---|
| 4.861697e-05 | `agents/lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz` |
| 5.117574e-05 | `agents/lq-p4l-w05/outputs/candidates/povm_5_real_best.npz` |
| 6.452116e-05 | `agents/lq-p4l-w05/outputs/candidates/povm_4_real_best.npz` |
| 6.821387e-05 | `agents/lq-p4l-w05/outputs/candidates/povm_4_cplx_best.npz` |
| 9.618599e-05 | `agents/lq-p4l-w05/outputs/candidates/povm_3_cplx_best.npz` |
| 1.050009e-04 | `agents/lq-p4l-w05/outputs/candidates/povm_3_real_best.npz` |
| 1.144924e-04 | `agents/lq-p4l-w02/outputs/ap_dr/ap_r3_uniform_ztop1_s0_final.npz` |
| 1.144924e-04 | `agents/lq-p4l-w02/outputs/best_candidates/best_raw_residual/candidate.npz` |
| 1.472526e-04 | `agents/lq-p4l-w05/outputs/candidates/povm_2_cplx_best.npz` |
| 1.472527e-04 | `agents/lq-p4l-w05/outputs/candidates/povm_2_real_best.npz` |

These near-feasible general-PSD configurations are far above the 1e-12 witness threshold and are **not** codes or certificates.

## Members and artifacts

| seat | agent | role | status | files | scripts | outputs |
|---:|---|---|---|---:|---:|---:|
| 1 | `lq-pod4-lower` | lead | numerical | OK | 6 | 22 |
| 2 | `lq-p4l-w01` | worker | numerical | OK | 10 | 54 |
| 3 | `lq-p4l-w02` | worker | numerical | OK | 5 | 85 |
| 4 | `lq-p4l-w03` | worker | numerical | OK | 6 | 6 |
| 5 | `lq-p4l-w04` | worker | computer-assisted (exact arithmetic) | OK | 5 | 56 |
| 6 | `lq-p4l-w05` | worker | numerical | OK | 9 | 86 |
| 7 | `lq-p4l-w06` | worker | numerical | OK | 8 | 48 |
| 8 | `lq-p4l-w07` | worker | numerical | OK | 4 | 36 |
| 9 | `lq-p4l-w08` | worker | numerical | OK | 5 | 20 |
| 10 | `lq-p4l-w09` | worker | proved (written proof) for r=1, rank-tight theorem, full-rank-effect bound, R2/R3, single-vector strictness counterexample, r=2 two-vector subclass; numerical for r=2..4 one-vector-per-site landscape (no m=11 witness found, not an exclusion) | OK | 2 | 12 |
| 11 | `lq-p4l-w10` | worker | computer-assisted (exact arithmetic) | OK | 5 | 8 |
| 12 | `lq-p4l-w11` | worker | numerical | OK | 6 | 199 |

### Member status / claim (from submission.json)

- **lq-pod4-lower** (`numerical`): Lead lower-half search for an m=11 zero-error EA POVM code on C7 strong-square: no candidate found. Exact general-PSD block-frame reformulation (N=49K rows, K=r complete; K=1 baseline is a strict restriction); baseline m=10 calibration reproduced and verified by shared Pod-6 verifier; rank-one-per-site m=11 best Fo r=3
- **lq-p4l-w01** (`numerical`): W01 baseline replication + Riemannian/Adam rank-one-per-site frame sweep m=11, r=3..12 (complex): reproduced m=10 calibrations Fo=0 and prior r=3..6 best values; 148 runs, best Fo per r=3..12 = 0.44444444, 0.31250002, 0.24017718, 0.19444635, 0.16327772, 0.14073126, 0.12345834, 0.11000108, 0.10442015, 0.09768496 (overal
- **lq-p4l-w02** (`numerical`): Numerical negative evidence only: no 11-message zero-error entanglement-assisted POVM code on C7^2 was found by general-PSD beta searches (block-frame N=49K rows, K=1..r, K=r complete; r=3..12), soft alternating projections, Douglas-Rachford, projected gradient, or Sinkhorn/NNLS orthogonal-support balancing. Closest ge
- **lq-p4l-w03** (`numerical`): Formulated and solved two reduced SDP relaxations of the m-message entanglement-assisted zero-error problem on C7^2 and validated an efficient exact general block-frame engine (K rows per site, K=r = general PSD beta ensemble, MK=M kron ones(r,r)). (i) The noncommutative Hilbert-Schmidt Gram relaxation (Aut x S_m reduc
- **lq-p4l-w04** (`computer-assisted (exact arithmetic)`): W04 exactness/verification deliverable: standalone independent verifier (numeric beta/A/frame + exact Fraction/Q(i)/Q(sqrt2)/Q(rho)/Q(zeta7) with exact LDL^T PSD certificates and SHA-256 receipts) passed all baseline m=10 calibration witnesses exactly (beta/A r=1..6, rational frames r=2,3); evidence packager matches th
- **lq-p4l-w05** (`numerical`): Low-rank (r=2..5) general-PSD search on C7 strong-square found no 11-message zero-error entanglement-assisted POVM code: best numerical verify_ensemble residual_metric is 4.8617e-05 (r=5 complex, general exact-sum POVM L-BFGS-B), far above 1e-12, and block-frame best is 8.7062e-03 (r=5, K=4). We also prove with an exac
- **lq-p4l-w06** (`numerical`): No m=11 entanglement-assisted zero-error code was found in structured/symmetry-adapted one-vector-per-site frame ansaetze on C7^2 at ranks r=6..10: (A) full translation-covariant common-character Fourier frames (provably capped m<=r by exact lemma L2), (B) cyclic Z7-covariant frames with frame-exact Stiefel parametrisa
- **lq-p4l-w07** (`numerical`): High-Schmidt-rank r=9..16 search for an m=11 entanglement-assisted zero-error POVM code on C7^2: no witness found. Frame-exact rank-one-per-site multi-start Adam (64 runs) gives minimum Fo by r 9..16 = [0.1237708051, 0.1102622116, 0.1062437550, 0.1016445506, 0.0979516298, 0.0928006480, 0.0840782636, 0.0855726358] (over
- **lq-p4l-w08** (`numerical`): Construction-driven/designs W08: no exact 11-message zero-error entanglement-assisted POVM code on C7 strong-square was constructed (best rank-one frame residual Fo=0.2905104899 at r=8, no residual <1e-12); alpha(C7^2)=10 with exactly 980 maximum independent sets in 3 Aut-orbits (392,392,196), all dominating all 49 ver
- **lq-p4l-w09** (`proved (written proof) for r=1, rank-tight theorem, full-rank-effect bound, R2/R3, single-vector strictness counterexample, r=2 two-vector subclass; numerical for r=2..4 one-vector-per-site landscape (no m=11 witness found, not an exclusion)`): Restricted-subclass obstruction theory for m=11 EA zero-error codes on C7⊠²: (1) r=1 gives m<=alpha(C7⊠²)=10; (2) general rank-tight vertex theorem (all vertices tight => m=1) rules out full-support r=11 one-vector-per-site and exact-10-present r=10 one-vector-per-site patterns (lead R2/R3), and forces a slack vertex i
- **lq-p4l-w10** (`computer-assisted (exact arithmetic)`): Spectral/graph-theoretic analysis of alpha*(C7 strong-square). (i) theta(C7^2)=11.006915699018139=(7cos(pi/7)/(1+cos(pi/7)))^2, CLARABEL full-SDP value 11.006915724697796 status optimal; Schrijver theta' equals theta (11.006915701298640); optimal theta matrix entrywise nonnegative; so the theta relaxation gives only fl
- **lq-p4l-w11** (`numerical`): Direct nonconvex optimization of general PSD effects on C7 strong-square (exact general-K block-frame parametrisation with K=1..r and K=r complete for general PSD beta ensembles, plus smooth-penalty A-form and beta-form PSD parametrisations) finds no m=11 zero-error ensemble. 66 block-frame runs (r=3..8, K=1..r, random

## Deliverable checks

- `roster_headcount_is_12`: `True`
- `n_agent_dirs`: `12`
- `all_have_submission`: `True`
- `all_have_readme`: `True`
- `all_have_script`: `True`
- `all_have_outputs`: `True`
- `missing_submissions`: `[]`
- `missing_readmes`: `[]`

## Honesty / exactness

- No m=11 candidate exists in any lower-half output; no float-only claim is treated as exact.
- Negative results are numerical/restricted evidence, not proofs of impossibility.
- The only exact claims are the operator-equivalence derivations, R1–R3 restricted structural lemmas, the reproduced alpha=10 MILP fact, and the m=10 calibration; all are stated with their hypotheses in the per-agent READMEs.

Full per-member details are in `agents/<agent>/README.md`, `submission.json`, `scripts/`, `outputs/`.
