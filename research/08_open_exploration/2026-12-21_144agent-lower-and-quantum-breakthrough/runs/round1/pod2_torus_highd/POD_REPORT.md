# Pod 2 Round-1 report — high-d quotient codes and continuous-torus packings

- Pod: `pod2_torus_highd`; tree `tree-cf3b9aaf4be9b9c1`; shared task `task-23`
- Headcount: **24** (1 lead + 23 direct workers)
- Submissions present: 24/24; READMEs: 24/24; valid statuses: 24/24
- Witness files discovered: 48 (verified 40, failed 0)
- **New certified lower-bound records: 0**

## Best exactly verified packing per dimension

| d | best verified M | kind | M^(1/d) | beats 3.2588407547461085 | meets TARGETS threshold | witness |
|---:|---:|---|---:|:---:|:---:|---|
| 1 | 3 | continuous_torus | 3.000000000000 | no | no | `agents/lq-p2-w05/witnesses/block_d1_M3.json` |
| 2 | 10 | continuous_torus | 3.162277660168 | no | no | `agents/lq-p2-w05/witnesses/block_d2_M10.json` |
| 3 | 31 | continuous_torus | 3.141380652391 | no | no | `agents/lq-p2-w05/witnesses/block_d3_M31.json` |
| 4 | 108 | continuous_torus | 3.223709795471 | no | no | `agents/lq-p2-w06/work/test_expanded_d4.json` |
| 5 | 367 | continuous_torus | 3.257865966784 | no | no | `agents/lq-p2-w09/witnesses/torus_d5_M367_seed.json` |
| 6 | 1118 | continuous_torus | 3.221614964573 | no | no | `agents/lq-p2-w13/witness_w10_seed1118_best_d6_M1118.json` |
| 7 | 3686 | continuous_torus | 3.232272032089 | no | no | `agents/lq-p2-w11/witness_d7_M3686_control.json` |
| 8 | 12143 | continuous_torus | 3.239968212767 | no | no | `agents/lq-p2-w12/witness_d8_baseline_M12143.json` |
| 9 | 39636 | continuous_torus | 3.242640994280 | no | no | `agents/lq-p2-w15/outputs/witnesses/pod2-w15-product-d9-M39636-v1.json` |
| 10 | 79233 | discrete_z7 | 3.089517147545 | no | no | `agents/lq-p2-w17/witness_d10_H4_M79233.json` |

## Records beating the certified baseline

None. No exactly verified witness in this pod reaches M > (3.2588407547461085)^d in any dimension d=5..16. Numerical relaxation results and compressed/partial candidates are reported honestly in member dirs and in `WITNESS_LEDGER.json`.

## Member ledger

| agent | role | status | README | files | claim |
|---|---|---|---|---:|---|
| lq-pod2 | lead | proved (written proof) | yes | 15 | Half-grid rounding lemma: R(2x)=floor(2x+1/2) mod 7 maps every valid continuous-torus packing in (R/(7/2)Z)^d to a zero-conflict Z_7^d code of the same size M, and x->x/2 embeds an |
| lq-p2-w01 | worker | computer-assisted (exact arithmetic) | yes | 37 | Exact exhaustive HNF lattice searches give d=2 max feasible M=10 and d=3 max feasible M=31 (M=32..43 infeasible); in d=5 no lattice packing with M in [368,525] was found (best exac |
| lq-p2-w02 | worker | numerical | yes | 18 | Heuristic d=6 continuous-torus lattice searches (cyclic rank-1 SA, balanced HNF sampling, F_11-scaled M=1331 subspaces, HNF simulated annealing) found no valid lattice packing with |
| lq-p2-w03 | worker | killed | yes | 17 | Exhaustive-formulation search for d=7 continuous-torus lattice packings with M>=3904 (integer B, /det B/=M, exact criterion 7*max_i min(r_i,M-r_i)>=2M for all nonzero r in R=image( |
| lq-p2-w04 | worker | computer-assisted (exact arithmetic) | yes | 13 | Exact verified d=8 lattice packing B8=blockdiag([[10,0],[3,1]] x4): M=10000, min_cyc=3000, 7*3000=21000 >= 2*10000, root=3.1622776601683795. No lattice packing with M >= 12721 was  |
| lq-p2-w05 | worker | computer-assisted (exact arithmetic) | yes | 36 | Exhaustive exact enumeration of rational-subgroup (continuous-torus lattice) packings: d=3 max M=31 (0 packings for M=32..42, 31030 HNF sublattices checked), d=4 max M=105 (0 packi |
| lq-p2-w06 | worker | computer-assisted (exact arithmetic) | yes | 32 | Best exact direct-product continuous-torus packings obtainable from all currently verified lower-d blocks: d11 M=410306 (5+6: 367*1118), d12 M=1352762 (5+7: 367*3686), d13 M=445648 |
| lq-p2-w07 | worker | computer-assisted (exact arithmetic) | yes | 40 | Exact search of structured Bragg lattices (circulant, reverse-circulant, negacyclic, banded Toeplitz with diag in {2,3,4}, wider integer bands) in d=5,6,7 and half-window sublattic |
| lq-p2-w08 | worker | computer-assisted (exact arithmetic) | yes | 47 | Periodic k-point/coset (Bragg-basis) packings on the continuous torus (R/(7/2)Z)^d for d=5..8: best exactly verified H-invariant coset codes are d5 M=343, d6 M=1029, d7 M=3430, d8  |
| lq-p2-w09 | worker | computer-assisted (exact arithmetic) | yes | 34 | Exact rational continuous-torus witness in (R/(7/2)Z)^5 with M=367 points mapped from the discrete d5 seed (x -> x/2), min cyclic L_inf = 1 exactly, verified by tools/pod2_exact.py |
| lq-p2-w10 | worker | numerical | yes | 42 | Negative result: no exact continuous-torus packing with M>1118 was found. Gradual soft-cube compression in d=6 reaches only exact-float min-sep 0.70000 at M=1198 (jam at mu=0.725;  |
| lq-p2-w11 | worker | numerical | yes | 68 | Continuous-torus non-lattice packing search in d=7 (soft-cube relaxation + exact rational lattice and snapping); no new record found. Best exact verified object is a control torus  |
| lq-p2-w12 | worker | numerical | yes | 11 | Continuous-torus (R/(7/2)Z)^8 non-lattice packing search via soft-cube relaxation (squared hinge on cyclic L_inf, FIRE/L-BFGS) and soft-min maximin, with exact rational snapping/ve |
| lq-p2-w13 | worker | proved (written proof) | yes | 29 | Half-grid rounding lemma: R(x)_k = floor(2*x_k + 1/2) mod 7 maps every valid continuous-torus packing X in (R/(7/2)Z)^d with cyclic L_inf >= 1 to a zero-conflict Z7^d code of the s |
| lq-p2-w14 | worker | computer-assisted (exact arithmetic) | yes | 22 | Explicit algebraic constructions (rank-1 cyclic subgroups of (R/(7/2)Z)^d). Exact maximum cyclic order is 31 in d=3 and 105 in d=4; best-found exact verified cyclic packings are d= |
| lq-p2-w15 | worker | computer-assisted (exact arithmetic) | yes | 68 | Exact product/asymptotic-lift engine over all 25 unique verified Pod-2 continuous-torus/discrete blocks harvested from seeds and same-pod worker witnesses: exact integer DP best pr |
| lq-p2-w16 | worker | computer-assisted (exact arithmetic) | yes | 24 | Subgroup-quotient discrete codes Z_7^d/H in d=9: best exact verified witness is M=28126 (82 cosets of a k=3 subspace H, /H/=343, /F/=3969, degree 3968, root 3.1213705626), below th |
| lq-p2-w17 | worker | computer-assisted (exact arithmetic) | yes | 22 | Subgroup-quotient discrete codes Z_7^10/H (k=4, /H/=2401): constructed an exact verified H-invariant zero-conflict Z_7^10 code of M=79233 points (33 cosets of H; rate 3.0895171475) |
| lq-p2-w18 | worker | computer-assisted (exact arithmetic) | yes | 39 | SUBGROUP-QUOTIENT DISCRETE CODES Z_7^11/H: no record-beating code. Best exact verified quotient code M=235,298 = 2*7^6 (k=6, rate 3.07843) < 440,246 threshold and < 3.2588407547461 |
| lq-p2-w19 | worker | computer-assisted (exact arithmetic) | yes | 22 | Subgroup-quotient discrete codes Z_7^12/H: no code beating M=1,434,689 found. Best exact verified nontrivial quotient code M=1,275,015 (rate 3.2269552376, 88.87% of threshold) via  |
| lq-p2-w20 | worker | numerical | yes | 21 | Subgroup-quotient codes Z_7^13/H (d=13, target M>=4,675,422): exact search found no record-beating coset union. Constructed an exact valid 7-dim H with H intersect B={0} (enumerate |
| lq-p2-w21 | worker | computer-assisted (exact arithmetic) | yes | 18 | d=14 subgroup-quotient audit: exact expected bad-vector counts, exact k=7 valid-H search (170 valid H among 3000 trials; sampled quotient alpha 3-4), explicit compressed dim-8 two- |
| lq-p2-w22 | worker | computer-assisted (exact arithmetic) | yes | 27 | Existence/rate limits of linear subgroup-quotient discrete codes Z_7^d/H for d=15,16 (comparison d=9..16). Exact: D(1)=2, D(2)=5 (exhaustive); k(d)=max dim H<=F7^d with H cap {-1,0 |
| lq-p2-w23 | worker | computer-assisted (exact arithmetic) | yes | 10 | Exact quotient-code toolkit (RREF/canonical coset projection, exact H cap B={0} via MITM and enumeration cross-check, exact F=pi(B)\{0}, exact coset-index independence test, exact  |

## Verification tools

- `tools/pod2_exact.py`: exact Fraction torus verifier, exact Z7 zero-conflict verifier (periodic KD-tree, direct pair, bitset dilation), `check_bound` exact rational comparison.
- Pod 6 shared verifier: `campaign-root/checks/verify_lower_and_quantum.py --witness <path>` (run on all explicit candidate witness JSONs; captured in `shared_verifier_logs/` when present).
- `WITNESS_LEDGER.json`: per-witness sha256, size, exact verification result.

## Blockers / honest limitations

- No certified record improved the corridor lower bound in this pod's Round-1 run; see member submissions for exact partial results and structural obstructions.
- Rational-subgroup (lattice) torus packings are structurally much weaker than arbitrary torus packings: exhaustive d=3 HNF enumeration (w05/w01) has max lattice M=31 while the mapped Z7^3 code gives 33; d=2 lattice max is 10.
- High-dimensional explicit discrete witnesses (d>=11, M>=440k) are too large for cheap JSON materialization; compressed coset certificates and exact algebraic checks are reported where relevant.

## Best worker-certified compressed candidates (not independently re-run by lead)

The exact explicit-witness table above has verified entries for d=1..10. For
d=11..16 the best candidates are compressed coset certificates, all **below**
the certified baseline and TARGETS thresholds:

- **d=11** (`w18`): explicit 235,298-point `Z_7^11` quotient code (k=6, two
  cosets of `|H|=117,649`); worker exact algebraic checks passed (`H∩B={0}`,
  reps avoid `F`, `α=2` by clique check); lead KD-tree re-run exceeded the
  hard-sync window. Rate 3.07843 < 3.25884.
- **d=12** (`w19`): compressed coset certificate M=1,275,015 (`|I|=182,145`
  cosets of a dim-1 H, `|C|=|I|·7`), exact checks in
  `agents/lq-p2-w19/results/final_verification.json`; below threshold
  1,434,689 (rate 3.226955).
- **d=13** (`w20`): k=7 quotient has `|F|=117,649=G`, so `α=1`,
  `M≤7^7=823,543`; k=8 reduces to an unresolved 13-column dissociated set in
  `F_7^5`.
- **d=14** (`w21`): compressed two-coset construction M=11,529,602 (rate
  3.194591) from a valid dim-8 H; below threshold 15,236,456.
- **d=15** (`w22`): exact valid `H=H5⊕H5⊕H5` (k=9), quotient α=1, pure-linear
  M=7^9=40,353,607 < 49,653,182.
- **d=16** (`w22`): exact `H=H5⊕H5⊕H5⊕{0}` (k=9), exact α=3,
  M=3·7^9=121,060,821 < 161,811,813.

## Major structural result

**Half-grid rounding lemma (`w13`, independently proved/checked by lead):
`M_torus(d) = α(C7^⊠d)` for every d.** Coordinatewise
`R(2x)=floor(2x+1/2) mod 7` sends every valid continuous-torus packing to a
zero-conflict `Z_7^d` code of the same size, and `x→x/2` embeds any `Z_7^d`
code. Therefore continuous-torus packings provide no finite-d advantage over
discrete codes (the continuous-torus threshold route is equivalent to the
discrete one), and rational-subgroup lattice packings are strictly weaker
(exhaustive d=3 max 31 < α(C7^3)=33; d=4 lattice max 105 < discrete seed 108).
Proof: pod-root `ROUNDING_LEMMA.md`; checks:
`agents/lq-pod2/rounding_lemma_check.py` + `rounding_lemma_verification.json`.
