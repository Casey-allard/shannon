# Pod S — PHASE 22 RESULTS (task-135, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase22/pod_s_spectral/`. **Status:** Phase-22 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..21 inputs read-only.

**Task:** broader global/multistart search for Q_{C0*}<0 or R_full≤0 on P3/P6;
targeted extreme points/faces beyond previous samples; any counterexample
must be exact/internal-certified or labeled numeric.

**Verdict:** **NO Q_{C0*}<0 point, NO R_full≤0 point, and NO value below
H baseline found** in broader multistart/extreme-point/hyperplane/P6-product/
mixture searches. Best normalized Q remains **H n3**:
**.002224737470** at C0*=.404881748688 (w4/w1/w2; p_outer .002224811229,
H×H .150591726) or **.002224761133** at C0*=.404881769889 (w3; H/p_outer
tie). All 8 allowed P6 hyperplane-minimizer orbits positive (min p_outer
L=.002224811229; next .0174585; product line .45537); coset weight sums
Z=12.6035613368, counts81–105. P3 134 LP vertices min at H/support49; 100
mixtures min H; 60 H→vertex ray scans min .002429727>H; valid SLSQP starts
all ≥H (invalid diverged negative-mass runs filtered); 40 random LP
vertices/support125 min Q=.40565; 200 low-coset mixtures min .05630>H; all
780 P3×P3 products positive (lowest L=.03989162 uniform×uniform, R_full>0).
H×H→p_outer ray positive; second-K mixtures positive. w5 re-audit pass true,
audit_complete true; discrepancies only invalid negative-mass SLSQP artifacts
and resolved w4 support note. **Numeric only; no proof Q≥0/R_full≥0; no
counterexample.** No finite-only Θ claim.

---

## 1. Normalized target and base values

C0* choices: w4/w1/w2 .404881748688 (H min .002224737470, p_outer
.002224811229); w3 .404881769889 (H/p_outer tie .002224761133). Normalized
Q_{C0*}=1−lnC0*−C_full/C0*−target; R_full=−lnC_full−target; identity
target=E_q[a]ln(1/u1). Known: H n3 C=.587847182779,T=.450037047006,
R_full=.081251211089; p_outer n6 C=.017538288828,T=1.858618357316,
R_full=2.184750497754; H×H C=.345564310301,T=.900074094011,
R_full=.162502422178,L=.150591726; p1³ L=.607570691; p1⊗p2 L=.463269211;
uniform3 L=.856718363.

## 2. P3 broader search (w1,w3,w4)

- w1 LP vertices **134**: min L=.002224737470 (H, support49, gradient
  objective); max .556905828; smallest support seen49; sparse/dense others
  support124–125. 100 random mixtures min L=.002224737470 (H vertex).
  60 H→vertex ray scans (12 dirs×5 ε): min .002429727 at ε=1e−4, all >H.
- w1 SLSQP 20 starts: **valid/converged** uniform .856718; H_eps
  .001/.01/.05/.2 → L .00222473744–.00222473746 returning H-type boundary
  (p_min~−1e−13 numerical); valid random-vertex starts L .25848,.25973,
  .27855,.29272,.30192; valid mixture starts H-type or uniform. **Invalid
  diverged runs** status4/8 with huge negative L (~−1e26 etc) and negative
  mass p_min (e.g. −1e8, −4.7e9) excluded, NOT candidates. Best valid near-H
  .002224737436 with p_min −1.12e−13, sum1, |Aeq p−b|=8.7e−16,
  |W3p−m1|=2.1e−17, support49, R_full=.081251211070; stricter feasible
  vertices L≥.002224737470.
- w3 40 random LP vertices with varied objectives: all support125, min
  Q=.405652633 (R_full=.407263385). Reweighted-L1 sparsification 5 starts×4
  eps: all support125, min Q=.380595123. No support<125 vertex found (known
  special H49,p1⊗p2 105,p1³125).
- w3 200 random Dirichlet mixtures of 56 low-Q coset vectors: min
  Q=.05629744,max .78762, all strictly above H .002224761.
- w4 P3 extremes: H .002224737; p1⊗p2 .463269207; p1³ .607570697; uniform3
  .856718410; H×H .150591726. No product below H.
- Phase20/21 local: H first-order min ∇Q·d=+2.5146266578>0, d_H ray
  increases; Phase21 full586 Handelman LP numerically infeasible (rank137,
  Farkas) — no certificate; Q≥0 unproved.

## 3. P6 hyperplane minimizers and mixtures (w2,w4,w3,lead)

- Condition for p_K=uniform on K^⊥ (size16807) ∈P6: every nonzero multiple
  of K hits {±3}; for a line equivalent to coordinates containing all three
  magnitude classes {±1},{±2},{±3}. 19,608 projective lines → **29
  signed-permutation orbits → 8 allowed**. Coset weight sums Z=12.6035613368;
  |D6∩K⊥| counts81–105.
- **All 8 patterns positive; min at p_outer-like rep (1,1,2,2,3,3)**:
  C_full .017538288828,T1.858618357316,R_full2.184750497754,L .002224811229.
  Other allowed L: .017458537 (rep low), .037324736, .043340982, .087658387,
  .118173304, .174523201, .455370065 (product K=(1,2,3,0,0,0)); all R_full>0
  (range2.110386811–2.192049443). w4 table:
  (0,1,1,4) .087658387; (0,1,2,3) .017458537; (0,1,3,2) .037324736;
  (0,2,2,2)=p_outer .002224811; (1,1,1,3) .118173304; (1,1,2,2) .043340982;
  (2,1,1,2) .174523201; (3,1,1,1) .455370065.
- **H×H→p_outer ray** (w2/lead) L: t=.001 .15068741;.01 .15149154;.1
  .15423935;.5 .08844823;1 .002224811; H×H .150591726 — all positive, min
  endpoint p_outer. **Second-K** K=(1,1,1,2,3,3): pK L=.01745854,
  R_full=2.17633124; mixtures H×H t=.1 L=.174166,R_full=.256053; t=.5
  L=.131528,R_full=1.136133 — positive (t=.5 below H×H L but far above
  p_outer).
- **P3×P3 products**: 780 pairs from Phase19 candidates, all R_full>0 and
  L>0; lowest L=.03989162 at uniform×uniform; H×H L=.15059173. R_full
  additive, C_full multiplicative; L_C0* not additive.
- w3: low-Q hyperplane family 8 directions×7 coset translates=56 supports
  size49 all Q=.002224761133 (w3 C0*); n6 8×8 hyperplane products all
  Q=.150591718695. w4 notes dangerous mixture directions among H,p_outer,
  pattern(0,1,2,3),H×H; all known L>0; no counterexample.
- General nonproduct P6 C_full for arbitrary mixtures not computed (gap);
  tested rays/K mixtures/products positive.

## 4. Audit (w5)

Re-audit **pass:true, audit_complete:true**; discrepancies: (i) w1 SLSQP
outputs include invalid negative-mass diverged points (e.g. reported min
−7.09e31) — infeasible numerical artifacts, excluded; best SLSQP H_eps
L=.002224737436 has p_min−1.12e−13 numerical zero, support49; valid vertex
minimum H .002224737470; no genuine below baseline. (ii) w4 p1xp2_note
"support21*5? check" resolved actual support105. Base H/p_outer verified;
w2 8 hyperplane orbits min .002224811229 above H baseline; w3 no negative;
w4 table consistent. All values numeric, no exact certificate; no
counterexample Q<0/R_full≤0.

## 5. Status / gaps

**Established numerically:** no Q<0/R_full≤0; no value below H baseline in
P3 vertices/mixtures/rays/valid SLSQP, P6 hyperplane-minimizer 8 orbits,
products, rays, second-K mixtures; best H (w4 C0*) / H-p_outer tie (w3 C0*);
H×H best R_full .162502422; 56 low coset supports; all 780 products positive.
**Open/nonexhaustive:** no global proof Q_C0*≥0 or R_full≥0; no exhaustive
minimum-support/vertex enumeration; no all-n; general nonproduct P6
mixtures C_full untested; numeric only. No finite-only Θ claim; corridor
unchanged.

## 6. Files

`PHASE22_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_p3_multistart/`,
`w2_p6_search/`, `w3_extreme_faces/`, `w4_theory_structured/`,
`w5_phase22_audit/`.
