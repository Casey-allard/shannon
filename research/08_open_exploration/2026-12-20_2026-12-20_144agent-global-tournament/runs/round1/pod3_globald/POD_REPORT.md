# Pod 3 — Global-in-d Optimal-Face Dichotomy (Species 1)

**Lead:** `pod3-globald` · **tree** `c5f2cc0dd3e255de` · **shared task** `task-3`  
**Generated (UTC):** 2026-12-20T23:49:38.649877+00:00  
**Official roster:** 24 = lead + 23 descendants `p3-w01..p3-w23` (official artifacts in `workers_lead/`, `candidates_lead/`).

> Every value below is **finite-level (d = 4..7)** on the staged record codes. Passing the frozen 60 s Species-1 gate makes a candidate *eligible for adversarial verification*; it is **not** an all-d certificate and is never a Θ(C₇) bound.

## 1. Roster and worker artifacts

| worker | subteam | status | candidate | files (script/output/README/submission) |
|---|---|---|---|---|
| p3-w01 | provenance | computer-assisted (exact arithmetic) | - | Y/Y/Y/Y |
| p3-w02 | spectral_bohr | numerical | - | Y/Y/Y/Y |
| p3-w03 | prior_art | numerical | - | Y/Y/Y/Y |
| p3-w04 | global_in_d_optimal_face_dichotomy | numerical | - | Y/Y/Y/Y |
| p3-w05 | global_l4_additive_energy | numerical | P3-L4-ENERGY | Y/Y/Y/Y |
| p3-w06 | global_in_d_optimal_face | killed | P3-B1-SURPLUS | Y/Y/Y/Y |
| p3-w07 | entropy_method_full_grid_spectral_flatness | numerical | P3-SPEC-ENTROPY | Y/Y/Y/Y |
| p3-w08 | clique_fourier_balance | killed | - | Y/Y/Y/Y |
| p3-w09 | global_l6_spectral_concentration | numerical | P3-SIXTH-MOMENT | Y/Y/Y/Y |
| p3-w10 | bohr_rank_certificate | numerical | P3-BOHR-RANK | Y/Y/Y/Y |
| p3-w11 | global_fourier_slab_structure | numerical | - | Y/Y/Y/Y |
| p3-w12 | scaling_analysis | numerical | - | Y/Y/Y/Y |
| p3-w13 | size_entropy | numerical | P3-SIZE-ENTROPY | Y/Y/Y/Y |
| p3-w14 | global_in_d_optimal_face | killed | P3-LOCAL-DECAY-KILL | Y/Y/Y/Y |
| p3-w15 | global_in_d_phase_coherence_diagnostic | killed | P3-PHASE-KILL | Y/Y/Y/Y |
| p3-w16 | global_in_d_optimal_face | numerical | P3-B0-LEAK | Y/Y/Y/Y |
| p3-w17 | global-in-d spectral concentration / L1-L2 uncertainty | numerical | P3-FOURIER-L1L2 | Y/Y/Y/Y |
| p3-w18 | global_in_d_optimal_face_dichotomy | killed | P3-PAIRMI-KILL | Y/Y/Y/Y |
| p3-w19 | globald_optimal_face | numerical | P3-HEAVY-MASS | Y/Y/Y/Y |
| p3-w20 | adversarial_audit | computer-assisted (exact arithmetic) | - | Y/Y/Y/Y |
| p3-w21 | global_in_d_scaling_and_regression | numerical | P3-IPR | Y/Y/Y/Y |
| p3-w22 | global_in_d_collision_energy | numerical | P3-COLLISION | Y/Y/Y/Y |
| p3-w23 | artifact_validation | computer-assisted (exact arithmetic) | - | Y/Y/Y/Y |

Workers complete: **23/23**; incomplete: []

## 2. Gate results (frozen `checks/verify_candidate.py`)

- Candidate directories: **17**; gate passed: **13**; gate failed: **4**; incomplete: []
- Passed IDs: `P3-B0-LEAK`, `P3-BOHR-LINF`, `P3-BOHR-RANK`, `P3-COLLISION`, `P3-FOURIER-L1L2`, `P3-HEAVY-MASS`, `P3-IPR`, `P3-L4-ENERGY`, `P3-PHASE-KILL`, `P3-SIXTH-MOMENT`, `P3-SIZE-ENTROPY`, `P3-SLAB3`, `P3-SPEC-ENTROPY`
- Failed IDs: `P3-B1-SURPLUS`, `P3-CLIQUE-BALANCE`, `P3-LOCAL-DECAY-KILL`, `P3-PAIRMI-KILL`

## 3. d = 4..7 scaling table

Baseline local-conditioning decay `(3/7)^d`: d4 = 0.033735943, d5 = 0.014458261, d6 = 0.0061963978, d7 = 0.002655599

| candidate | metric | gate | d4 | d5 | d6 | d7 | d5/d4 ratio to baseline | d6 ratio | d7 ratio |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `P3-B0-LEAK` | nonprincipal_b0_leakage_fraction | True | 0.0692863 | 0.0599291 | 0.0386888 | 0.0175091 | 4.14 | 6.24 | 6.59 |
| `P3-B1-SURPLUS` | b1_bohr_mass_surplus_over_flat | False | 0.217573 | 0.163759 | 0.0346156 | -0.0651271 | 11.3 | 5.59 | -24.5 |
| `P3-BOHR-LINF` | bohr_linf_bias_margin | True | 0.684613 | 0.674063 | 0.679184 | 0.692482 | 46.6 | 110 | 261 |
| `P3-BOHR-RANK` | heavy_b1_mode_f7_rank_fraction | True | 1 | 1 | 1 | 1 | 69.2 | 161 | 377 |
| `P3-CLIQUE-BALANCE` | normalized_clique_fourier_balance_defect | False | 0.0244767 | 0.0117335 | 0.00529468 | 0.00238312 | 0.812 | 0.854 | 0.897 |
| `P3-COLLISION` | normalized_additive_collision_energy | True | 0.198442 | 0.135022 | 0.0404064 | 0.0373687 | 9.34 | 6.52 | 14.1 |
| `P3-FOURIER-L1L2` | fourier_l1_l2_concentration_per_coord | True | 2.35101 | 2.36959 | 2.4546 | 2.32697 | 164 | 396 | 876 |
| `P3-HEAVY-MASS` | heavy_b1_nonprincipal_mass_fraction | True | 0.412204 | 0.290686 | 0.0792004 | 0.0556978 | 20.1 | 12.8 | 21 |
| `P3-IPR` | spectral_ipr_per_coord | True | 0.294952 | 0.303689 | 0.25839 | 0.283873 | 21 | 41.7 | 107 |
| `P3-L4-ENERGY` | nonprincipal_l4_additive_energy_ratio | True | 3.41166 | 5.18343 | 3.28654 | 7.34909 | 359 | 530 | 2.77e+03 |
| `P3-LOCAL-DECAY-KILL` | local_vertex_conditioning_decay | False | 0.0337359 | 0.0144583 | 0.0061964 | 0.0026556 | 1 | 1 | 1 |
| `P3-PAIRMI-KILL` | mean_pairwise_coordinate_mutual_information | False | 0.0512266 | 0.00547644 | 0.00734623 | 0.0658375 | 0.379 | 1.19 | 24.8 |
| `P3-PHASE-KILL` | phase_coherence_eff | True | 0.351807 | 0.240658 | 0.110718 | 0.0947139 | 16.6 | 17.9 | 35.7 |
| `P3-SIXTH-MOMENT` | nonprincipal_sixth_fourier_moment | True | 1.11991 | 1.47852 | 0.485434 | 1.22647 | 102 | 78.3 | 462 |
| `P3-SIZE-ENTROPY` | volume_entropy_deficit_per_coord | True | 0.775377 | 0.764838 | 0.777374 | 0.772725 | 52.9 | 125 | 291 |
| `P3-SLAB3` | max_3_consecutive_coset_mass_fraction | True | 0.461712 | 0.440066 | 0.474049 | 0.459231 | 30.4 | 76.5 | 173 |
| `P3-SPEC-ENTROPY` | spectral_entropy_flatness_deficit_per_coord | True | 0.469375 | 0.471649 | 0.324917 | 0.391922 | 32.6 | 52.4 | 148 |

## 4. Survivors (gate passed, finite-level only)

- **`P3-B0-LEAK`** — worker status `numerical`; Finite-level Fourier diagnostic: for d=4,5,6,7 the minimum over the staged record independent sets at d of the non-principal B_0-leakage fraction is d4=0.0692863381 (M=108), d5=0.0599291179 (M=367), d6=0.0386888173 (M=1109), d7=0.0175091046 (M=3670, minimum of M=3670 and M=3686); these values exceed (3/7)^d at every d=4..7, but the margin is a finite-level B_0-leakage diagnostic adjacent to Bucket  
  dir `candidates_lead/P3-B0-LEAK`; values {'d4': 0.06928633812335198, 'd5': 0.05992911788323715, 'd6': 0.03868881731864768, 'd7': 0.01750910457513196}; failed checks none.
- **`P3-BOHR-LINF`** — worker status `numerical`; For the staged C7 strong-power record codes, the dimension-wise minimum of the global non-principal Fourier L-infinity bias max_{chi != 0} |xhat(chi)|/M of the 0/1 indicator on all 7^d vertices is 0.6846130347527161 (d=4, M=108), 0.6740633834483571 (d=5, M=367), 0.6791843032152293 (d=6, M=1109), and 0.6924822313683227 (d=7, min over M=3670 and M=3686); each exceeds the local-conditioning decay (3/  
  dir `candidates_lead/P3-BOHR-LINF`; values {'d4': 0.6846130347527161, 'd5': 0.6740633834483571, 'd6': 0.6791843032152293, 'd7': 0.6924822313683227}; failed checks none.
- **`P3-BOHR-RANK`** — worker status `numerical`; For every d=4,5,6,7 the minimum across staged record codes at that d (d4 M=108; d5 M=367; d6 M=1109; d7 M=3670 and M=3686) of rank_{F_7}(heavy b=1 Fourier modes)/d equals 1.0 exactly; the heavy b=1 modes span all d coordinate directions and block any codim-1 Bohr-restriction reduction on these record codes. This is a finite-level numerical diagnostic, not a Theta(C_7) bound.  
  dir `candidates_lead/P3-BOHR-RANK`; values {'d4': 1.0, 'd5': 1.0, 'd6': 1.0, 'd7': 1.0}; failed checks none.
- **`P3-COLLISION`** — worker status `numerical`; Finite-level global additive-collision margin on the staged C7^{boxtimes d} record codes: for every d=4,5,6,7 the minimum over staged records at d of the normalized additive energy E_add(I)/M^3=(1/7^d) sum_{chi in Z_7^d}|xhat(chi)|^4/M^3 is finite and strictly exceeds the local-conditioning baseline (3/7)^d (d=4: 0.198442183610222; d=5: 0.13502226331755526; d=6: 0.040406405443806276; d=7: 0.037368  
  dir `candidates_lead/P3-COLLISION`; values {'d4': 0.198442183610222, 'd5': 0.13502226331755526, 'd6': 0.040406405443806276, 'd7': 0.03736870869050153}; failed checks none.
- **`P3-FOURIER-L1L2`** — worker status `numerical`; Finite-level numerical margin (not a Theta(C7) bound): for each d=4,5,6,7 the minimum over the staged d-dimensional record independent-set codes of the per-coordinate non-principal Fourier L1/L2 concentration ratio (sum_{chi != 0}|xhat(chi)| / sqrt(sum_{chi != 0}|xhat(chi)|^2))^(1/d) is 2.35100852 (d4), 2.36958871 (d5), 2.45460218 (d6), 2.32697496 (d7), each far above the local-conditioning baseli  
  dir `candidates_lead/P3-FOURIER-L1L2`; values {'d4': 2.3510085214950642, 'd5': 2.369588713571517, 'd6': 2.454602179697849, 'd7': 2.3269749562075788}; failed checks none.
- **`P3-HEAVY-MASS`** — worker status `numerical`; On the five canonical staged record codes (d=4 M=108; d=5 M=367; d=6 M=1109; d=7 M=3670 and M=3686), the minimum non-principal Fourier mass fraction carried by heavy b=1 modes (b(chi)=1 and |xhat(chi)|/M >= 0.25) is 0.4122042201072591 at d=4, 0.2906857944219929 at d=5, 0.07920044438257706 at d=6, and 0.05569775461061505 at d=7 (min over M=3670: 0.07836539076818216 and M=3686: 0.05569775461061505).  
  dir `candidates_lead/P3-HEAVY-MASS`; values {'d4': 0.4122042201072591, 'd5': 0.2906857944219929, 'd6': 0.07920044438257706, 'd7': 0.05569775461061505}; failed checks none.
- **`P3-IPR`** — worker status `numerical`; Finite-level numerical Species-1 spectral-sparsity diagnostic: for the staged independent-set record codes of C7^{\boxtimes d}, the minimum over codes at each d of the per-coordinate geometric root m_d = IPR^{1/d} of the non-principal Fourier inverse participation ratio is 0.2949520404976929 (d=4, M=108), 0.3036890722882482 (d=5, M=367), 0.2583897833697210 (d=6, M=1109), and 0.2838729328341203 (d=  
  dir `candidates_lead/P3-IPR`; values {'d4': 0.29495204049769286, 'd5': 0.3036890722882482, 'd6': 0.25838978336972096, 'd7': 0.2838729328341203}; failed checks none.
- **`P3-L4-ENERGY`** — worker status `numerical`; Finite-level numerical candidate: for d=4,5,6,7 the minimum over the staged record codes at that d of the full-grid non-principal L4 additive-energy ratio sum_{chi != 0} |xhat(chi)|^4 / M^4 equals 3.411663730075399 (d4, M108), 5.183431007024936 (d5, M367), 3.286540301224855 (d6, M1109), and 7.349088025258194 (d7, minimum of M3670 and M3686); the d=5,6,7 finite numerical margins strictly exceed the  
  dir `candidates_lead/P3-L4-ENERGY`; values {'d4': 3.4116637300753987, 'd5': 5.183431007024935, 'd6': 3.2865403012248553, 'd7': 7.349088025258195}; failed checks none.
- **`P3-PHASE-KILL`** — worker status `killed`; Finite-level reproduction of the raw 3-point phase-coherence diagnostic (closed Bucket 22) on the five staged record codes: phase_coherence_eff = min over staged codes at d gives d4=0.351807, d5=0.240658, d6=0.110718, d7=0.094714 (M=3686; M=3670 gives 0.167129). The values numerically satisfy eff > (3/7)^d at d=5,6,7, but the mechanism is KILLED as a duplicate of closed Bucket 22: S3 = 7^{2d} M is  
  dir `candidates_lead/P3-PHASE-KILL`; values {'d4': 0.3518071696834841, 'd5': 0.24065781012713738, 'd6': 0.11071800516210155, 'd7': 0.0947138843020493}; failed checks none.
- **`P3-SIXTH-MOMENT`** — worker status `numerical`; Finite-level global L6 spectral-concentration diagnostic: for each d=4,5,6,7 the minimum over the staged record codes of S6(I)=sum_{chi!=0}|xhat(chi)|^6/M^6 (unnormalised DFT of the indicator) equals approximately 1.1199146214 (d=4, M=108), 1.4785179483 (d=5, M=367), 0.4854340989 (d=6, M=1109), and 1.2264699764 (d=7, min of M=3670 and M=3686); all are strictly above the local-conditioning decay (3  
  dir `candidates_lead/P3-SIXTH-MOMENT`; values {'d4': 1.1199146214055384, 'd5': 1.478517948332436, 'd6': 0.48543409892922684, 'd7': 1.2264699763712044}; failed checks none.
- **`P3-SIZE-ENTROPY`** — worker status `numerical`; Finite-level, lower-bound-side entropy diagnostic: for d=4,5,6,7 the minimum per-coordinate volume/entropy deficit (1/d) log(7^d/M) (natural logs) over the staged record codes is 0.7753773422742584, 0.7648377794443992, 0.7773744844969188 and 0.7727248435939178 respectively; these positive values depend only on the verified record sizes M and are NOT an upper bound on Theta(C7) nor an obstruction c  
  dir `candidates_lead/P3-SIZE-ENTROPY`; values {'d4': 0.7753773422742584, 'd5': 0.7648377794443992, 'd6': 0.7773744844969188, 'd7': 0.7727248435939178}; failed checks none.
- **`P3-SLAB3`** — worker status `numerical`; Finite-level global Fourier structure diagnostic only (not a Theta(C7) bound): on the canonical staged independent-set record codes, the per-dimension minimum over codes of the maximum over coordinates j=1..d and cyclic length-3 residue windows W_a={a,a+1,a+2} mod 7 (a=0..6) of the non-principal Fourier mass fraction sum_{chi!=0, chi_j in W_a} |xhat(chi)|^2 / sum_{chi!=0} |xhat(chi)|^2 equals 0.46  
  dir `candidates_lead/P3-SLAB3`; values {'d4': 0.4617117274179291, 'd5': 0.4400663969837783, 'd6': 0.47404936703272404, 'd7': 0.45923088675594653}; failed checks none.
- **`P3-SPEC-ENTROPY`** — worker status `numerical`; For every dimension d=4,5,6,7 the full-grid non-principal spectral entropy deficit per coordinate, D_d(I)=(log(7^d-1)-H(p))/d with p(chi)=|xhat(chi)|^2/sum_{chi'!=0}|xhat(chi')|^2 over all 7^d-1 non-principal characters of Z_7^d, is strictly positive on the staged record codes and its minimum over codes at d beats the local-conditioning decay (3/7)^d; numerically D_4=0.46937543622901234, D_5=0.471  
  dir `candidates_lead/P3-SPEC-ENTROPY`; values {'d4': 0.46937543622901234, 'd5': 0.4716492770112136, 'd6': 0.32491677326234897, 'd7': 0.391922002719816}; failed checks none.

## 5. Kills (gate failed, exact witness)

- **`P3-B1-SURPLUS`** — worker status `killed`; failed checks: ['species1.beats_local_decay.d7']  
  witness: [{"id": "species1.beats_local_decay.d7", "observed": {"baseline_(3/7)^d": 0.0026555990397587, "excess": -0.06778266140722344, "margin": -0.06512706236746474}, "required": "> (3/7)^7 = 0.0026555990397587"}]  
  dir `candidates_lead/P3-B1-SURPLUS`
- **`P3-CLIQUE-BALANCE`** — worker status `killed`; failed checks: ['species1.beats_local_decay.d5', 'species1.beats_local_decay.d6', 'species1.beats_local_decay.d7']  
  witness: [{"id": "species1.beats_local_decay.d5", "observed": {"baseline_(3/7)^d": 0.014458261438686257, "excess": -0.0027247956403269706, "margin": 0.011733465798359287}, "required": "> (3/7)^5 = 0.01445826143868626"}, {"id": "species1.beats_local_decay.d6", "observed": {"baseline_(3/7)^d": 0.0061963977594369675, "excess": -0.0009017132551848491, "margin": 0.005294684504252118}, "required": "> (3/7)^6 = 0.006196397759436967"}, {"id": "species1.beats_local_decay.d7", "observed": {"baseline_(3/7)^d": 0.0026555990397587, "excess": -0.00027247956403269637, "margin": 0.0023831194757260037}, "required": "> (3/7)^7 = 0.0026555990397587"}]  
  dir `candidates_lead/P3-CLIQUE-BALANCE`
- **`P3-LOCAL-DECAY-KILL`** — worker status `killed`; failed checks: ['species1.beats_local_decay.d5', 'species1.beats_local_decay.d6', 'species1.beats_local_decay.d7']  
  witness: [{"id": "species1.beats_local_decay.d5", "observed": {"baseline_(3/7)^d": 0.014458261438686257, "excess": 0.0, "margin": 0.014458261438686257}, "required": "> (3/7)^5 = 0.01445826143868626"}, {"id": "species1.beats_local_decay.d6", "observed": {"baseline_(3/7)^d": 0.0061963977594369675, "excess": 0.0, "margin": 0.0061963977594369675}, "required": "> (3/7)^6 = 0.006196397759436967"}, {"id": "species1.beats_local_decay.d7", "observed": {"baseline_(3/7)^d": 0.0026555990397587, "excess": 0.0, "margin": 0.0026555990397587}, "required": "> (3/7)^7 = 0.0026555990397587"}]  
  dir `candidates_lead/P3-LOCAL-DECAY-KILL`
- **`P3-PAIRMI-KILL`** — worker status `killed`; failed checks: ['species1.beats_local_decay.d5']  
  witness: [{"id": "species1.beats_local_decay.d5", "observed": {"baseline_(3/7)^d": 0.014458261438686257, "excess": -0.008981825373691974, "margin": 0.005476436064994284}, "required": "> (3/7)^5 = 0.01445826143868626"}]  
  dir `candidates_lead/P3-PAIRMI-KILL`

## 6. Canonical record-code statistics (recomputed from stored coordinates)

| code | d | M | M^(1/d) | M/θ^d | max_{χ≠0}\|x̂\|/M | b=1 non-princ. mass | L4 non-princ. | heavy b=1 F7 rank |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 3.2237 | 0.8914 | 0.68461 | 63.42% | 4.412 | 4/4 |
| M367_d5 | 5 | 367 | 3.2579 | 0.9131 | 0.67406 | 53.56% | 6.183 | 5/5 |
| M1109_d6 | 6 | 1109 | 3.2173 | 0.8316 | 0.67918 | 35.34% | 4.287 | 6/6 |
| M3670_d7 | 7 | 3670 | 3.2303 | 0.8295 | 0.74058 | 20.05% | 14.289 | 7/7 |
| M3686_d7 | 7 | 3686 | 3.2323 | 0.8332 | 0.69248 | 24.19% | 8.349 | 7/7 |

## 7. Caveats / blockers

- All Species-1 margins are finite-level (d=4..7) diagnostics on the staged record codes; none is an all-d certificate or a Theta(C7) bound.
- Passing the frozen 60 s gate only makes a candidate eligible for adversarial verification (Pod 6).
- Root-spawned backup workers and pre-redirect partial files are quarantined and excluded from the official 24 roster; only workers_lead/ and candidates_lead/ count.
- All 17 candidate gate_result.json files were regenerated with the frozen verifier version recorded per candidate (gate_version field); the split is 13 gate-passed / 4 gate-failed, and 17/17 agree with the independent validator p3-w23 (workers_complete=23/23, zero errors).
- Canonical recomputation reproduces exp111: b=1 non-principal mass 63.42% (d4) -> 24.19% (d7 M3686; 20.05% for M3670), heavy b=1 F7 rank d/d (counts 34/52/70/72/70), max non-principal |xhat|/M = 0.68461/0.67406/0.67918/0.74058/0.69248. The map's literal '88-93% mass in 3 consecutive cosets' is NOT reproduced by a single-coordinate length-3 slab (44.0-47.4%); b=1..3 Hamming shells do reach 89.4-92.8% (p3-w02).
- Prior-art/duplicate audit (p3-w03, 28 archive queries, 16 ledger entries) found no gate-passing margin breaks a fresh closed-bucket assumption: most are finite-level diagnostics adjacent to Buckets 12/18/21/22; open-adjacent only: spectral entropy deficit, sixth Fourier moment, log-volume entropy deficit. 'Passed' means numerically above (3/7)^d on five fixed codes only.
- Independent zero-shared-code audit (p3-w20) reproduces all per-code Fourier biases and matches canonical_stats.json to <=1.11e-16. Negative results: b=1 mass surplus turns negative at d=7 (-0.0651 for M3670); the exact clique-Fourier balance margin equals (3/7)^d - 1/M and fails at d=5,6,7; mean pairwise mutual information fails at d=5 (0.005476 < 0.014458); P3-LOCAL-DECAY-KILL ties (3/7)^d exactly; S3/S3_abs passes the weak gate but is killed as Bucket-22 duplicate.
- Root-spawned backup workers that wrote `p3_wNN/` and pre-redirect partial dirs are quarantined and not counted.
- The shared Species-1 gate only checks finiteness and strict `margin > (3/7)^d` at d=5,6,7; it cannot distinguish a genuine non-tautological global obstruction from a finite-level diagnostic. Pod 6 adversarial audit is still required.
