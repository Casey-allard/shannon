# SYNC_01 — Round 1 hard-sync audit (Pod 6 red-team)

## 1. Surviving candidates (proof-verified)

**Zero proof-verified survivors.** Gate v6 (`sha256 d09b9a48…`, selftest 16/16) was rerun fresh on all 135 candidate manifests across Pods 1–3 (Pod 4/5 submitted no candidates). All 135 fresh runs were deterministic, the independent Pod-6 v6 checker agreed with the shared verifier on all 135, and all shipped older `gate_result.json` records were treated as stale. **34 candidates pass the formal numeric gate v6, and all 34 are gate-only — none has a proved global definition plus closure and an all-d certificate. No candidate is admitted to the survivor pool.**

Pod counts: Pod1 24 audited → 3 formal passes (all gate-only/refuted); Pod2 94 → 18 formal passes (2 open-proof provisional + 16 refuted/invalid/control); Pod3 17 → 13 formal passes (all finite-level diagnostics, not all-d certificates); Pod4 0 candidates (witness lab); Pod5 0 candidates (Lean staging).

### Gate-only passers (NOT survivors)

#### Pod 1 — 3 formal v6 passes (all excluded from survivors)

| candidate_id | species | exact reported numbers | classification |
|---|---|---|---|
| `P1A-W2-AP-RADIAL-01` | species2 | C7=3.2601318201, Cbar7=2.1695330049, C5=2.3763106923, C7_sq=10.1548277428, C7xCbar7=7.0000000000 | refuted_gate_only |
| `P1A-W3-SPECIES1-THREE-AP-SURPLUS` | species1 | d4=1.3004238589, d5=1.4121984118, d6=1.4601108415, d7=1.6673106433 | gate_only_finite_diagnostic |
| `POD1C-FINITE-POSET-ANSATZ` | species2 | C7=3.2589212971, Cbar7=2.1479500000, C5=2.2360679775, C7_sq=10.6205680204, C7xCbar7=7.0000000000 | gate_only_finite_poset_unproved_global_closure |

Evidence paths: `runs/round1/pod1_transplant/subteams/additive_combinatorics/agents/p1a-w2/candidates/ap_density_radial/manifest.json`, `…/p1a-w3/candidates/three_ap_surplus/manifest.json`, `runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w3/candidates/finite_poset_ansatz/manifest.json`. The only open proof questions are POD1C's global definition/closure (PO-1b) and the finite diagnostic is not an upper bound.

#### Pod 2 — 18 formal v6 passes = 2 gate-only provisional + 16 refuted/invalid/control

**Two provisional gate-only tables (unproved global closure; NOT survivors):**

| candidate_id | C7 | Cbar7 | C5 | C7_sq | C7xCbar7 | proof obligation |
|---|---|---|---|---|---|---|
| `P2-W04-CLOSEDWALK-FCC` | 3.2786022621 | 2.4062548822 | 2.5516105846 | 10.7492327931 | 7.8891527000 | Prove global tensor closure of the STAB(G)^circ-intersected closed-walk-weighted QSTAB(G)^circ corner C(G)=D_{w(G)}QSTAB(G)^circ cap STAB(G)^circ (and Vrana axioms P1-P4 on all finite graphs). |
| `P2-W22-MS-QUAD-47` | 3.2950819672 | 2.2950819672 | 2.3333333333 | 10.7034277198 | 7.3859910581 | Prove or refute global strong-product submultiplicativity phi(G boxtimes H) <= phi(G)phi(H) for phi(G)=1/min_{x in Delta} x^T(I+(4/7)A_G)x (valid phi>=alpha proved); finite tests alone are not a proof. |

Paths: `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/` and `runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/` (manifest.json, evaluate.py, output.json). Both pass all 14-key v6 inequalities; finite checks do not prove the missing closure/submultiplicativity.

**16 gate-passing scientific kills (refuted/invalid/control; NOT survivors):**

| candidate_id | category | decisive obstruction (from Pod2 proof-level audit) |
|---|---|---|
| `P2-W01-BUDGETRAY` | refuted | Uniform-ray corner control only: violates Vrana P3 disjoint-union entropy on C5 sqcup K1 at p=5/6 (mismatch 0.4561059663 bits); passes the 14-key numeric gate but is not a functorial/spectral point. |
| `P2-W01-DIAGTWIST` | refuted | Positive clique-weighted diagonal twist on window rational rays is non-associative (C7^3 coordinate (0,0,2): left factor rho=9/5, right factor 1) and the generated C7^2 corner is not Aut(C7^2)-invariant, so C4 fails; refuted as spectral point. |
| `P2-W02-POSET-CLOSURE-01` | control | Finite partial functional (311-value LP feasibility certificate on the <=13-vertex closure; C7=33/10, Cbar7=9/4): passes the 14-key numeric gate but is not a full graph functional/spectral point and no all-graph extension is proved. |
| `P2-W03-CLIQUE-OH-CUTS` | refuted | v6 gate pass, killed by Vrana C3/P4 co-hom contravariance on K2 <= Cbar7 (hom bar(K2)=empty2 -> bar(Cbar7)=C7 constant): e_0 in C(Cbar7) pulls back to (1,1) on K2, sum 2 > 2/phi(K2)=1.972465. C5^2 tensor closure holds (62-vertex exact check). |
| `P2-W03-THETA-GEOM-CAP` | refuted | v6 gate pass at lambda=0.0395267644; killed by C3/P4 on K2 <= Cbar7 (uniform sum 2 > 1.945948) and by C2 tensor closure on C5 x C5 (v=(3-sqrt5,3-sqrt5,sqrt5-2,sqrt5-2,sqrt5-2) in C(C5) but v tensor v has weight 10-4*sqrt5=1.055728>1 on an independent 5-set). |
| `P2-W06-LOOPED-HOM-MONOMIAL-V6-04` | invalid | v6 gate pass (C7=3.3074708207 margin 0.0101964; submultiplicativity equalities hold; looped-hom-density monomial is strong-product multiplicative) but globally INVALID: phi(C6)=2.834974989140985 < 3 = alpha(C6) (exact rational 37837139753802046252294586250/13346551521171244873049750417). |
| `P2-W09-GATE-MIRAGE-ALPHAOMEGA` | refuted | v6 gate pass (C7=3.2908720335, Cbar7=2.1270957755) but scalar-gate mirage F=F_theta+0.02*log2(omega/alpha)*1_{theta>alpha}: fails P2 on C7 x C7 (residual +0.0030400619 bits), P3 on C7 sqcup K1 at p=1/2 (signed residual -0.0141503750 bits), P4 at C5 <= C7 (residual +0.0116992500 bits). |
| `P2-W10-004` | invalid | v6 gate pass (omega-power odd-hole LP with alpha/n floor: C7=3.27, Cbar7=2.333333) but globally INVALID off-gate: on K4 sqcup C5 (n=9, omega=4, alpha=3), phi=2.855249745158 < 3 = alpha (deficit 0.144750255); also K3 sqcup C7 gives 3.8 < 4. |
| `P2-W15-CHIBARF-RATIO-T016` | invalid | v6 gate pass (C7=3.280148026) but globally falsified upper bound: phi(C9)=4.027612819 < sqrt(alpha(C9^2))=sqrt(18)=4.242640687 <= Theta(C9). |
| `P2-W15-THETA-RATIO-T004` | invalid | v6 gate pass (C7=3.264293271, Cbar7=2.144415167) but globally falsified upper bound: phi(C9)=4.240862703 < sqrt(18)=4.242640687 <= Theta(C9) (deficit 0.001778). |
| `P2-W15-THETA-REFLECT-T097` | invalid | v6 gate pass (C7=3.272923031, Cbar7=2.138760959) but globally falsified upper bound: phi(C13)=6.187187676 < sqrt(39)=6.244997998 <= Theta(C13). |
| `P2-W17-BULGE-THRESH` | refuted | v6 gate pass (C7=125/38=3.2894736842, Cbar7=266/125=2.128) but tensor closure C2 fails on C7 (x) C7 -> C7^2 (fiber coordinate r=0.304 > max(1/theta7,r^2)=0.3014166) and on C7 (x) Cbar7 -> C7 boxtimes Cbar7 ((r1)(x)e0 column restricts to r*1_7 not in TH(Cbar7)). |
| `P2-W17-RAW-UNION` | refuted | v6 gate pass same values as BULGE-THRESH; raw non-convex union killed by convexification gap F_union-H_conv=0.0021603249 nats at P_tilt and H-F_union concavity violation 0.0021787741 nats; C2 fails. |
| `P2-W18-POSET-FEAS-01` | control | Explicit finite poset-consistency feasibility witness for the target window (C7=3.29, Cbar7=2.15, 38/38 v6 checks); explicitly NOT a construction of a spectral point (no all-graph functional or tensor closure). |
| `P2-W19-WINDOW-POINT` | control | 14-number finite value-system feasibility witness (C7=3.30, Cbar7=7/3.30=2.1212121); explicitly only a feasibility reference, not a constructed cone/functional/spectral point. |
| `P2-W21-ENTROPY-MIXTURE-T0081` | refuted | v6 gate pass (C7=3.308907409, Cbar7=2.134666151) but fails P1 concavity at K2: F_t(uniform)=-0.081 < (F_t(delta_1)+F_t(delta_2))/2=0; not spectral. |

#### Pod 3 — 13 formal v6 passes = finite-level d=4..7 diagnostics (NOT survivors, no all-d certificate)

| candidate_id | metric | d4 | d5 | d6 | d7 |
|---|---|---|---|---|---|
| `P3-B0-LEAK` | nonprincipal_b0_leakage_fraction | 0.069286338 | 0.059929118 | 0.038688817 | 0.017509105 |
| `P3-BOHR-LINF` | bohr_linf_bias_margin | 0.68461303 | 0.67406338 | 0.6791843 | 0.69248223 |
| `P3-BOHR-RANK` | heavy_b1_mode_f7_rank_fraction | 1 | 1 | 1 | 1 |
| `P3-COLLISION` | normalized_additive_collision_energy | 0.19844218 | 0.13502226 | 0.040406405 | 0.037368709 |
| `P3-FOURIER-L1L2` | fourier_l1_l2_concentration_per_coord | 2.3510085 | 2.3695887 | 2.4546022 | 2.326975 |
| `P3-HEAVY-MASS` | heavy_b1_nonprincipal_mass_fraction | 0.41220422 | 0.29068579 | 0.079200444 | 0.055697755 |
| `P3-IPR` | spectral_ipr_per_coord | 0.29495204 | 0.30368907 | 0.25838978 | 0.28387293 |
| `P3-L4-ENERGY` | nonprincipal_l4_additive_energy_ratio | 3.4116637 | 5.183431 | 3.2865403 | 7.349088 |
| `P3-PHASE-KILL` | phase_coherence_eff | 0.35180717 | 0.24065781 | 0.11071801 | 0.094713884 |
| `P3-SIXTH-MOMENT` | nonprincipal_sixth_fourier_moment | 1.1199146 | 1.4785179 | 0.4854341 | 1.22647 |
| `P3-SIZE-ENTROPY` | volume_entropy_deficit_per_coord | 0.77537734 | 0.76483778 | 0.77737448 | 0.77272484 |
| `P3-SLAB3` | max_3_consecutive_coset_mass_fraction | 0.46171173 | 0.4400664 | 0.47404937 | 0.45923089 |
| `P3-SPEC-ENTROPY` | spectral_entropy_flatness_deficit_per_coord | 0.46937544 | 0.47164928 | 0.32491677 | 0.391922 |

Every Pod3 claim explicitly states it is a finite-level diagnostic on the five fixed record codes, not a Theta(C7) bound; `P3-PHASE-KILL` is a known Bucket-22 diagnostic. Paths: `runs/round1/pod3_globald/candidates_lead/<id>/`.

Exact machine-readable values, margins, hashes and per-candidate verdicts are in `SYNC_01.json` (full audit: `runs/round1/pod6_redteam/sync_audit_results.json`; snapshot: `sync_snapshot.json`).

## 2. Newly compiled Lean lemmas

Pod 5 compiled **25 scratch Lean 4 files** in its staging tree, all `exit_code=0`; Pod 6 statically verified all 25 sources and logs: **262 `#print axioms` checks**, all axioms in `{propext, choice/Classical.choice, Quot.sound}`, no `sorryAx`, and 0 occurrences of `sorry`, `admit`, `axiom`, `unsafe`, `native_decide` in comment/string-stripped sources. These are scratch-library lemmas, **not new Θ(C₇) bounds**; several modules re-prove/package existing `ShannonC7/` results (p5-w11, w13, w15, w19, w20, w21, w22, w23 per Pod5 report).

Module paths below are relative to `runs/round1/pod5_lean/`.

| worker | module file | thm+lemma decls | all decls | axiom checks |
|---|---|---|---:|---:|
| p5-lead | `workers/p5-lead/LeadAggregate.lean` | 3 | 3 | 3 |
| p5-lead | `workers/p5-lead/LeadRepoAxiomAudit.lean` | 0 | 0 | 16 |
| p5-w01 | `workers/p5-w01/DefsSmoke.lean` | 7 | 7 | 7 |
| p5-w02 | `workers/p5-w02/UpperArithmetic.lean` | 11 | 12 | 11 |
| p5-w03 | `workers/p5-w03/StructuralScratch.lean` | 6 | 6 | 4 |
| p5-w04 | `workers/p5-w04/FinitePowerArithmetic.lean` | 46 | 46 | 6 |
| p5-w05 | `workers/p5-w05/LowerHierarchyArithmetic.lean` | 33 | 81 | 5 |
| p5-w06 | `workers/p5-w06/SchurProduct2x2.lean` | 10 | 11 | 10 |
| p5-w07 | `workers/p5-w07/RecordArithmetic.lean` | 34 | 34 | 18 |
| p5-w08 | `workers/p5-w08/SandwichArithmetic.lean` | 15 | 15 | 15 |
| p5-w09 | `workers/p5-w09/StrongProductAlgebra.lean` | 9 | 14 | 14 |
| p5-w10 | `workers/p5-w10/StrongPowPiBasic.lean` | 7 | 11 | 11 |
| p5-w11 | `workers/p5-w11/IndependenceMonotonicity.lean` | 7 | 7 | 7 |
| p5-w12 | `workers/p5-w12/SubmultCapacityUpper.lean` | 4 | 9 | 4 |
| p5-w13 | `workers/p5-w13/ComplementDualityAbstract.lean` | 10 | 11 | 10 |
| p5-w14 | `workers/p5-w14/AntiblockingBodyAxioms.lean` | 9 | 14 | 9 |
| p5-w15 | `workers/p5-w15/PowerLowerBound.lean` | 5 | 5 | 5 |
| p5-w16 | `workers/p5-w16/GateThresholdArithmetic.lean` | 48 | 48 | 48 |
| p5-w17 | `workers/p5-w17/SchurProduct2x2.lean` | 12 | 14 | 11 |
| p5-w18 | `workers/p5-w18/GibbsKL.lean` | 13 | 17 | 10 |
| p5-w19 | `workers/p5-w19/OrthonormalRepBound.lean` | 6 | 7 | 6 |
| p5-w20 | `workers/p5-w20/HaemersFiniteBound.lean` | 10 | 12 | 7 |
| p5-w21 | `workers/p5-w21/FractionalCliqueCover.lean` | 5 | 7 | 5 |
| p5-w22 | `workers/p5-w22/OddCycleIndependence.lean` | 8 | 8 | 8 |
| p5-w23 | `workers/p5-w23/GraphComplementBasics.lean` | 11 | 12 | 12 |

Totals: 329 theorem+lemma declarations (411 all declarations). Inventory: `runs/round1/pod5_lean/LEAN_INVENTORY.json`; report: `runs/round1/pod5_lean/ROUND1_REPORT.md`; full theorem names and hashes: `SYNC_01.json` and `runs/round1/pod6_redteam/sync_witness_lean_results.json`.

## 3. Newly proved impossibility theorems proposed for the master map

Only independently reviewed entries are listed; full text and evidence are in `MASTER_OBSTRUCTION_MAP_APPEND_01.md` (proposed append, master map not edited).

- **E1 (erratum) — Master map Bucket 27 (line 46) parenthetical:** Map prints (1-(3/7)^d)*vartheta(C7)^d 'giving 9.985, 34.643, 118.065 at d=2,3,4'. The displayed formula evaluates to 8.985237, 33.642745, 117.065010; each stated number is exactly +1.000000 larger. The asymptotic ratio-to-1 conclusion is unchanged; correct the three numbers or restore the missing +1 term.
- **E2 (erratum) — Master map §5 Target (a) (line 97) Fourier description of records:** The literal phrase '88–93% mass in 3 consecutive cosets' is NOT reproduced with a single-coordinate length-3 slab: the slab max shares of non-principal mass are 46.17%, 44.01%, 47.40%, 47.38%, 45.92% for (d,M)=(4,108),(5,367),(6,1109),(7,3670),(7,3686). The b=1..3 Hamming-shell reading gives 92.78%, 91.61%, 90.25%, 89.73%, 89.37%. Canonical b=1 non-principal shares: 63.4240%, 53.5650%, 35.3363%, 20.0494% (M3670), 24.1865% (M3686); max_{chi!=0}|xhat|/M = 0.684613, 0.674063, 0.679184, 0.740581, 0.692482; heavy b=1 counts 34,52,70,72,70 with exact F7 ranks 4/4,5/5,6/6,7/7,7/7.
- **E3 (benchmark_correction) — Master map §5 Target (a) record-code list (line 97) and Bucket 18 record table:** d=6 record is M=1118, not M=1109: two distinct zero-conflict independent sets in C7^boxtimes6 of size 1118 exist (intersection 718, union 1518, rate 3.2216149645731527). d=8 verified records: M=12143 (rate 3.2399682127669966), M=12119 (3.2391670664444128), M=12111 (3.2388997091597522), all 0-conflict; d8 periodic M=10633 has translation stabilizer order 49 (rank 2) and 217 cosets. The d8 M=12127 claim has no explicit coordinates and is not accepted. All are lower-bound benchmarks, not upper bounds. Exact rational floor(vartheta(C7)^d) for d=1..7 = [3,11,36,121,401,1333,4424].
- **R1 (refutation) — Master map §5 Target (a) / Bucket 18 high-d Fourier structure claims:** REFUTED as universal: 'every large independent set has heavy b=1 modes of full F7-rank d/d'. Exact zero-conflict counterexamples: F7-linear subspace codes d=5 M=343 (93.46% of record 367, rank 2/5), d=7 M=2401 (65.14% of record 3686, rank 3/7), d=8 M=2401 (rank 4/8); d=8 periodic M=10633 (translation stabilizer order 49 rank 2 -> Fourier support rank <=6/8); d=8 periodic M=10976 rank <=6/8. The claim remains true for the listed record codes at the reported thresholds.
- **R2 (refutation) — Master map §5 Target (a) Bucket 18/§5 'heavy-peak / Bohr structure' reading (P8/P11 open):** Flat-spectrum large independent sets exist and refute any universal heavy-peak bound at record-like densities: exact zero-conflict sets d4 M=103 (95.4% of record 108), d5 M=314 (85.6%), d6 M=942 (84.9%), d7 M=2746 (74.5%) with max_{chi!=0}|xhat(chi)|/M = 0.34790, 0.27199, 0.15184, 0.14908 and zero non-principal modes above 0.5M (float64 DFT). This does not refute the open inverse-theorem statement for all larger sets.
- **R3 (refutation) — Master map §5 Target (a) 'balanced/positive 1D slices' structural reading:** Universal 1D-slice positivity/balance is false: embedding the verified d7 M=3686 record as {(0,v)} into d8 gives a zero-conflict 3686-set with six empty 1D slices; embedding the verified d6 M=1109 record at coordinate 0 first value 5 into d7 gives a zero-conflict 1109-set with six empty 1D slices. Larger records remain slice-positive (d8 12143 max/min 1.4877; d6 1109 record has max/min 44.875).
- **R4 (reviewed candidate kills):** 16 Pod2 gate-passing tables and 2 Pod1 gate-passing tables are refuted/control by explicit proof-level witnesses (Vrana axioms, tensor closure, validity failures); ledger in the append and `SYNC_01.json`. Candidate-specific kills, not general theorems.

No new all-d Θ(C₇) upper bound, corridor move, or general impossibility theorem beyond these reviewed corrections/refutations was established.

## 4. Reallocation orders for dead sub-teams

All upper-bound sub-teams are dead as proof-producing programs (zero proof-verified survivors). Only Pod2's two gate-only provisional tables create proof obligations PO-1 (P2-W04 global tensor closure), PO-1b (POD1C finite-poset global definition/closure) and PO-2 (P2-W22 global submultiplicativity). Pod4 witness lab and Pod5 Lean staging are retained (not dead).

| order | dead team | agents | reallocation |
|---|---|---|---|
| ORD-1 | pod1/additive_combinatorics | 4 (`p1a-addcomb`,`p1a-w1`,`p1a-w2`,`p1a-w3`) | 2 → PO-2 (p1a-w1,w2); 2 → PO-1 (p1a-addcomb,w3) |
| ORD-2 | pod1/algebraic_geometry | 4 (`pod1-alggeom`,`p1b-w1..w3`) | 4 → fresh Pod-1 transplant T-1 (new auxiliary-polynomial/slice-rank operation at rate <ϑ) |
| ORD-3 | pod1/operator_spaces | 4 (`pod1-opspace`,`p1c-w1..w3`) | 3 → PO-1b (extend POD1C globally); 1 (p1c-w2) → PO-2 |
| ORD-4 | pod1/quantum_information | 4 (`pod1-qinfo`,`p1e-w1..w3`) | 4 → fresh Pod-1 transplant T-2 (new quantum/non-signaling global functional) |
| ORD-5 | pod1/spectral_limits | 4 (`pod1-limits`,`p1f-w1..w3`) | 2 → PO-1 (pod1-limits,p1f-w2); 2 → PO-2 (p1f-w1,p1f-w3) |
| ORD-6 | pod1/statistical_mechanics | 4 (`pod1-statmech`,`p1d-w1..w3`) | 4 → fresh Pod-1 transplant T-3 (new all-d statistical-mechanics/entropy mechanism) |
| ORD-7 | Pod2 killed-mechanism workers | 17 (`p2-w01,w03,w05,w06,w07,w08,w09,w10,w11,w12,w13,w14,w15,w16,w17,w20,w21`) | 9 → PO-1 under p2-w04; 8 → PO-2 under p2-w22; p2-w23 audit and p2-w02/w18/w19 feasibility support retained |
| ORD-8 | Pod3 all workers (finite-diagnostic program) | 23 (`p3-w01..p3-w23`) | 8 → PO-1; 8 → PO-2; 7 → fresh Pod-1 transplant T-4 (all-d global-in-d obstruction) |
| ORD-9 | Pod4 witness lab / Pod5 Lean | 24 + 24 | retained, not dead; Pod4 verifies witnesses for PO-1/PO-2; Pod5 formalizes only independently surviving claims |

Agent-level splits for ORD-7/ORD-8 and exact task statements are in `SYNC_01.json` `reallocation_orders`.

