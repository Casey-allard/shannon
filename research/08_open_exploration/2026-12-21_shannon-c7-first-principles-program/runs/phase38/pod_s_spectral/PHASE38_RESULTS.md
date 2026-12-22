# Pod S — PHASE 38 RESULTS (task-183, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase38/pod_s_spectral/`. **Status:** Phase-38 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** sample/optimize convex combinations of many n9 crystals (all known
plus random), multi-weight; evaluate R2/Rphi; seek drop/counterexample.

**VERDICT: NO drop below the n9 vertex minima and NO R2≤0/Rphi≤0 in any tested
multi-crystal mixture.** Every evaluated multi-weight mixture (m=3–100, known
C0..C4 subsets, common-base 49-shear family, same-K many-cosets, random
crystals) is far ABOVE both relevant endpoints; the smallest values remain
the pure vertices C0 R2=.006290758767 and C1 Rphi=.429682791149. Best tested
actual mixture values: w4 common-base m3 random Dirichlet R2=.308651380 (near
pure s=(4,2)), Rphi=.555618999; w1 m3 C0,C4,C1 Dirichlet R2=.562297536/Rphi
1.015232057; w1 m3 C0,C4,R23 Dirichlet R2=.952996600/Rphi1.344662844; w2
common-base m5 best R2=.790997841/Rphi1.095802356. Same-K many-cosets k10/20/
50 huge (R2 2.36–4.34); w2 random k100 R2 4.4037. Full five-crystal C0..C4
mixture was NOT evaluated: their K span fills F7^9 so common stabilizer H={0},
reps=117649, prep infeasible (>2min, lead killed); w1 evaluated two m3 known
subsets instead. No counterexample. w3 corrects Phase37 theory draft:
P9 has m=p^TWp=θ^-9 constant (not variable), c_ab=θ^-9 always; target is
quadratic in weights; row kernels P(Y|X)=θ^9 p_yW_xy=Σw_aK_a(x,y). All float64;
no exact/interval cert; no all-n proof. w5 semi-audit final pass:true,audit_complete:true (early false superseded; no full independent mixture recompute). Corridor unchanged.

---

## 1. Baseline crystals C0..C4 (w1,w2,w4,w5 verified)
C0 n9bestR2 [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
R2=.006290758767,Rphi=.516431574789,RJ=−.020822570100,Rfull=.003175784869,D39.
C1 n9bestRphi [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]:
R2=.261451487651,Rphi=.429682791149,RJ=.202629573138,Rfull=−.047144442521,D41.
C2 orbit6 split .271504684115/.481310713513/D39.
C3 orbit5 split .111998319064/.480685241426/D33.
C4 phase31 bestgap .125286163881/.483797849567/D33.
All K343/342 nonzero hitting0 bad, |K⊥|=117649,P9 exact.

## 2. w1 general m-crystal evaluator and families
`m_mixture_lib.py`: H=∩H_a^0, reps=union/H-cosets, full D9 syndrome maps,
p_y=Σ_{a:y∈H_a}w_a/117649; q row conditional; target E_a ln1/u; EC per level.
Validated singles and Phase37 pairs (`01_validate_pairs.json`).
**Family A known subsets m=3 (`04_family_A.json`)**:
- m3 C0,C4,C1: prep Hdim3/Hsize343/reps967; equal weights R2=1.204212982,
  Rphi=1.536752179,RJ=1.023054165,Rfull=1.077763306,Ea3.459065736,target2.036914463,
  8.91s; dirichlet weights [.75586183,.213730467,.030407702] R2=.562297536,
  Rphi=1.015232057,RJ=.450502916,Rfull=.377325788,Ea3.115222199,target
  1.834437861,7.45s.
- m3 C0,C4,R23: prep Hdim4/Hsize2401/reps139; equal R2=1.209456655,Rphi
  1.553870562,RJ=1.032183708,Rfull=1.073969793; dirichlet [.501627206,
  .371428449,.126944345] R2=.952996600,Rphi=1.344662844,RJ=.795886666,
  Rfull=.790625649.
Full C0..C4 not completed: K rows span rank9 ⇒ H={0} size1, reps117649; lead
attempt prep >2min killed; no full5 numeric.
**Family B common-base shears m5/m10 (`02_family_B.json`)**: first6 base
v1=(4,5,0,2,5,1),v2=(5,3,4,5,5,6); 49 s∈F7², ph0 etc; all hitting0 bad; D
sizes33–43.
- m5 s_list [[1,0],[0,1],[5,0],[3,3],[2,4]], prep Hdim4/Hsize2401/reps229:
  equal weights R2=1.790483102,Rphi=2.143669242,RJ=1.603400469,Rfull=
  1.568097144,Ea3.641931429,target2.144597231,5.15s; dirichlet1 weights
  [.054469661,.188427176,.021067308,.144902114,.591133741] R2=1.202495027,
  Rphi=1.569835990,RJ=1.043612750,Rfull=.783999487,3.87s.
- m10 s_list [[1,0],[0,1],[1,3],[1,4],[5,1],[6,5],[0,6],[0,2],[4,5],[0,0]],
  prep Hdim4/Hsize2401/reps427: equal R2=2.390588520,Rphi=2.739829636,RJ=
  2.173856690,Rfull=1.965035941,Ea3.764945520,target2.217035630,11.62s;
  dirichlet1 weights [.034458864,.004397554,.131176105,.005462105,.086268917,
  .250052819,.276635052,4.616e−5,.113245755,.098256667] R2=1.879774823,Rphi
  2.263092462,RJ=1.680433377,Rfull=1.574254344,11.4s.
**Family C same-K C0 cosets k=10,20,50 (`03_family_C.json`)**: reps=k; all
far above:
- k10: equal R2=2.702581577,Rphi=3.024486426,RJ=2.553046263,Rfull=2.556502807,
  Ea4.504884229,target2.652757866; dirichlet1 R2=2.362019041,Rphi2.739439244,
  RJ2.234475953,Rfull1.960434543.
- k20: equal R2=3.423000215,Rphi=3.738395866,RJ=3.269683115,Rfull=3.357768857,
  Ea4.61634,target2.71839; dirichlet1 R2=2.731516532,Rphi3.122729161,RJ2.569930416,
  Rfull2.055504460.
- k50: equal R2=4.340794288,Rphi=4.677372674,RJ=4.170925534,Rfull=4.361331115,
  Ea4.70348,target2.7697; dirichlet1 R2=3.642770342,Rphi4.049386591,RJ3.508847772,
  Rfull3.292916763.
w1 README/submission now present; outputs complete incl summary.json. Extra: m20 equal R2=2.979581765,Rphi=3.331969465,RJ=2.749251825,Rfull=2.328999310,prep4.26s/eval44.76s,reps799; console-only m3 C0,C2,C3 equal Hdim2/reps7057,prep1.45s/eval64.17s,R2=1.307789992,Rphi=1.644195279; full5 infeasible Hdim0/reps117649. w5 semi-audit verified Family A/B/C values incl m20.

## 3. w2 multiweight optimization (same 49 common-base shears + many cosets)
All49 singles: C0=s(1,6) exact R2=.006290758767103055,Rphi=.5164315747914949,
RJ−.020822570099732207,Rfull.003175784868794107,D39; C4=s(0,0) exact
.125286163881/.483797849572,D33; s=(1,0) is NOT C0: R2=.309521189,Rphi=
.503656873,D43. Best single R2=C0 s(1,6); best single Rphi=s(1,2)
.477095115040 (above n9 global .429682791149); best RJ s(6,1)−.02082257.
w4 independently same pure table: min R2 .006290758767 at s(1,6),(6,1); min
Rphi .477095115039 at s(1,2),(6,5).
**Family B m5 subset pairs [(1,6),(1,2),(0,0),(4,4),(1,0)]; prep reps31:**
equal weights R2=1.671382072099,Rphi=2.025296815766,RJ=1.479184893267,Rfull=
1.037234400193,15.5s; best of20 random Dirichlet weights
[.0158174364,.8161761252,.0168123736,.0714729205,.0797211442] R2=.790997840843,
Rphi=1.095802355530 (25.4s total). Coordinate descent stopped at wrap; m10/m20
not run w2. `02_familyB_mixtures_partial.json`.
**Family A same-K many-cosets diagnostic random Dirichlet q (exact coset
evaluator; C0 vertex validated):** k10 R2=2.349806939,Rphi=2.752177940 (0.02s);
k20 R2=2.914040724,Rphi=3.311302878 (0.06s); k50 R2=3.836580507,Rphi4.246339906
(0.34s); k100 R2=4.403698198,Rphi4.820243612 (1.03s). All far above vertex;
no systematic optimization/uniform343 completed (`03_manycoset_diagnostic.json`).
No R2/Rphi≤0/no drop below .006290758767.

## 4. w4 independent common-base/random-many search
`02_multi_search.json`: 70 new evals (49 pure+16 common-base mixtures+5
many-coset), wall25.6s. All49 pure s both orientations min R2 baseline
.006290758767 at (1,6),(6,1); min Rphi .477095115039 at (1,2),(6,5).
Common-base mixtures random Dirichlet:
- m3 10 samples: best R2=.308651380494,Rphi=.555618999402,weights
  [.000218251,.999308310,.000473439] on s[(1,6),(4,2),(4,0)], support133,
  near pure s=(4,2); RJ.245245407,Rfull−.046298889,Ea2.902535911. No dip.
- m5 5 samples: best R2=.591009827087,Rphi=.899525093412.
- m10 1 sample: R2=1.544622369874,Rphi=1.904050637067.
- K0 coset q m10 3 samples: best R2=2.004341148093,Rphi=2.422020104303; m20
  2 samples: best R2=2.845660851353,Rphi=3.227312275131.
All far worse; no R2 below .006290758767/no Rphi below .429682791/no≤0.
m20 common-base omitted due cost (support~817, slow); mixtures across different
n6-base families not covered. README/submission present.

## 5. w3 theory and Phase37 correction
`01_many_theory.json`: **Correction to Phase37 draft:** for every P9 point
m=p^TWp=θ^-9 is CONSTANT (Wp=θ^-9 1); for any P9 p_a,p_b, p_a^TWp_b=θ^-9;
c_ab=θ^-9 always; m does not vary with weights. Phase37 w3 formula with
variable m/c_ab was wrong. Target remains quadratic:
target=(ln1/u1)/m Σ_{a,b}w_aw_b p_a^T(W∘A)p_b, m=θ^-9; diagonal=endpoint
targets, cross τ_ab vary. Row kernels P(Y=y|X=x)=θ^9 p_yW_xy=Σ_a w_a K_a(x,y),
K_a(x,y)=θ^9 p_a(y)W_xy stochastic for every x. p_mix=Σw_a p_a; R2=Σ E_{p_mix}
[−ln C_i]−target; Rphi=ΣEφ(C_i)−target. p_mix linear,target quadratic; collision
functionals nonlinear in kernel. Quotient H=∩H_a^0; K_a⊂H⊥; p_mix H-periodic;
generic pair Hdim4 size2401→|Q|=16807 reps97; C0/C4 share base Hdim5 size16807→
|Q|=2401 reps13. More distinct crystals shrink H; no fixed small quotient.
Support types four centered s1,s2_d1,s2_d2,s3 remain; probabilities/C_i change.
No convexity/concavity theorem: pair humps do not prove all many-weight mixtures
non-dipping; more components spread cross mass (likely larger humps), overlaps
can concentrate; nearly identical crystals (large H) give smaller humps (C0/C4
max R2 .655 vs generic .94–.97); many small vs few untested; interior KKT
requires equal partial derivatives/Hessian PSD, not solved. C0 is strict local
min along all342 same-K directions and all4 pair directions, no proof for
untested directions. Candidate families: all C0..C4 triples/quads/5-way (full5
infeasible H0); fixed-base shears49 (C0,C4 among); cosets; products/shears.
No all-n/uniform bound; KKT/finite-state barriers; no overclaim.

## 6. Audit/status
w5 semi-audit final: **pass:true,audit_complete:true** (early false superseded; explicitly semi-audit: no full independent mixture support/weights re-evaluation). Verified C0..C4 singles/hitting/P9; w1 Family C k10/k20/k50 values, Family B m5/m10/m20 all far above baseline, Family A m3 values; w2 49 singles/m5 best random R2 .790998/Rphi1.095802/Family A diagnostic k10–100; w4 21 random m3 mixtures best R2 .308651380494/Rphi.555618999402; no_lower true; w3 correction constant m=pWp=θ^-9 and Phase37 variable-m theory draft wrong; target quadratic via cross p_a^T(W∘A)p_b; evaluator numerical curves not shown inconsistent. w1 outputs/docs complete now; w2/w3/w4 complete; w4 not exhaustive; w2 descent/m10/m20 incomplete. pycache none.
All numeric float64; no exact/interval cert; no all-n proof; no R2/Rphi≤0;
no drop below n9 .006290758767. Phase37 correction: constant m; Phase37
numeric pair curves remain as evaluated by w1 (evaluator error check by w5
pending), theory draft variable-m superseded.

## 7. Status/gaps
**Established:** every tested multiweight mixture far above vertices; full5
C0..C4 infeasible (H={0},117649 reps); best actual mixtures w4 .308651/.555619,
w1 .562298/1.015232, w2 .790998/1.095802; w1/w2/w4 no drop/negative. **Open:**
no global multiweight optimization (limited random Dirichlet/local searches;
m≥20 common-base sparse; full5/different-base all-known mix absent); dense
same-K q not optimized; w5 semi-audit pending; numeric only; no all-n proof;
no finite-only Θ claim; corridor unchanged.

## 8. Files
`PHASE38_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_many_eval/` (complete outputs+
fallback docs), `w2_multiweight_opt/`, `w3_many_theory/`, `w4_random_many/`,
`w5_phase38_audit/` (early audit).
