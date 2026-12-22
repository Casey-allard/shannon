# c7-v-w1 — Phase-45 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 45 (goal round 44), shared
task-205, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase45/pod_v_verify/c7-v-w1/`; phase0–44 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase44_baseline.md`, `submission_phase44_baseline.md`; phase44 hash
baseline `outputs/phase44_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no drop below n9 minima
R2 .006290758767 / R_phi .429682791149.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954` unchanged;
**α(C7⁴)=108 NEVER upper** (authority108–112,Lean114).

**Phase44 correction:** at our Phase44 snapshot the late non-product D149
witness had not arrived; our then-statement “no non-product violation” is
superseded. Own independent enumeration now verifies it: rank4/all2400
nonzero hit/bad0/D149,R2 **.04042893361482669** < 2a .043910864450841025
(semigroup lower bound refuted). **Phase45 new best n12 R2
.0132830642852957 (own; Pod S w2 .013283064285307233; lead
.013283064285295243; PTC w5 .013283064285295687)** from swap(3,4) then
FOURTH-row edit col6=5. This drops below prior n12 .040428933615, below
n6 a .021955432225, and below 2a .04391, **but is still ~2.112× n9
R2 .006290758767 and far above n9; Rphi .638258822395 >> n9
.429682791149.** Best order-only swap R2 .019390791170124544; best Rphi
order hillclimb .59701095627877 (prior n12 Rphi record .573899143626 NOT
beaten). No R2/Rphi≤0; RJ/Rfull negative allowed relaxation only. Searches
nonexhaustive over 12!/shears; no global order/all-n proof; no Θ
counterexample/bound.

Own independent code/receipt: `outputs/n12_own_audit.json`; audit
`scripts/audit_n12_witnesses_phase45.py` →
`outputs/n12_witnesses_phase45_audit.json`.

## 1. Exact verified witnesses

All tests: row code K rank over F7; 7^4=2401 coefficients, every nonzero
codeword must contain a coordinate in {3,4} mod7 (hitting); D={d∈{−1,0,1}^12:
K d^T=0 mod7}; weights wt(d); Z=Σu^wt, Ea=Σ wt u^wt/Z, target=Ea ln(1/u),
normalized collision probabilities; own recursion for conditional C_i and
phi; R2=ΣE[−lnC_i]−target, Rphi=ΣEφ(C_i)−target, RJ=Σ−lnE[C_i]−target,
Rfull=−ln(ΣP(d)^2)−target. u=1/(2cos(π/7)), correct D1=u*Adj factor is
already reflected in sequential channel weights.

### A. Phase44 base D149 witness
K=[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]].
Own: rank4,hitting_nonzero2400,bad0,D149,hist {0:1,3:4,4:2,5:6,6:10,
7:12,8:30,9:38,10:30,11:14,12:2},Z3.241831803464919,
Ea3.843092805524689,target2.263053643645232,Cfull.1110230222668016;
**R2 .04042893361482669,Rphi .6619989804046238,RJ−.003234735523698795,
Rfull−.06503595227842629**. Matches lead/witness ~e−14. R2<2a by
.003481930836; not Θ counterexample.

### B. Phase45 NEW BEST R2 D171 witness
Exact K:[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]].
**Exact edit is FOURTH row (0-based row3) col6=5**, after swap(3,4);
w2 narrative “row3” off by one—lead notes third-row version has bad4,D397;
actual JSON is fourth row. Own: rank4,hitting_nonzero2400,bad0,**D171**,
hist {0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12},
Z3.241831803464918,Ea4.128111492897206,target2.430890490582186,
Cfull.10750839906863441; **R2 .013283064285295687,Rphi .6382588223950365,
RJ−.05982171105843648,Rfull−.20070418698672698**. Pod S w2 reports
R2 .013283064285307233,Rphi .638258822403627,RJ−.059821711058423155,
Rfull−.20070418698672698,D171,hitting True,bad0; lead
R2 .013283064285295243,Rphi .6382588223950312,RJ−.05982171105844403,
Rfull−.20070418698672698; PTC w5 R2 .013283064285295687,
Rphi .6382588223950365,RJ−.05982171105843648,Rfull−.20070418698672698.
Agreement ~1e−14. R2 positive; Rphi positive; negative RJ/Rfull allowed
relaxation, **not** R2/Rphi counterexample. R2 is ~2.112× n9 b and far
above n9; below n6 a and n12 2a but above n9.

## 2. All66 swaps / greedy / edit Rphi

- **Best R2 single swap:** swap(3,4),perm [0,1,2,4,3,5,6,7,8,9,10,11]:
  D149 unchanged; **R2 .019390791170124544,Rphi .6470151951342253,
  RJ−.02093093216668951,Rfull−.06503595227842762** (own matches E w2;
  E w4/Pod S .019390791170133).
- **Best Rphi single swap:** swap(3,6),perm [0,1,2,6,4,5,3,7,8,9,10,11]:
  Rphi **.6133814474277286**,R2 .10849890012093,RJ .06929442961965,
  Rfull−.06503595227842762.
- Greedy hillclimb R2 reaches same swap in1 step. **Rphi hillclimb** perm
  [0,1,2,5,6,4,3,7,8,9,10,11]: **Rphi .59701095627877**,
  R2 .1644953087873553,RJ .111944386256,Rfull−.06503595227842762,D149
  (E w4 .59701094705 slight interpolation; E w2/w4 exact R2).
- **Best edit Rphi D149:** K [[4,5,0,5,1,1,2,3,4,4,0,0],
  [5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,1,0,0,2,3,2,0,0],
  [0,0,0,0,0,0,0,0,0,1,2,3]]: own R2 .0890074995425,Rphi
  **.602250733682**,RJ .0365746577358,Rfull−.0650359522784,D149.
- Prior n12 Rphi record **.573899143626 NOT beaten** (best new .597010956
  > .573899; edit .602250734 >; D171 Rphi .638259 >); Pod S w2
  `below_n12_Rphi_record:False`. All candidates far above n9 Rphi
  .429682791149. No new Rphi record.

## 3. Search coverage / artifacts

- E w2:2200 permutations ~18s: all66 swaps,greedy R2/Rphi,2 SA×120,3
  random restarts×2; D149 all; `any_R2_le_0:False`, `any_Rphi_le_0:False`,
  `below_n9_R2:False`, `below_n9_Rphi:False`; SA weak best R2 .263144,
  Rphi .607361; random restarts Rphi .6039–.6116. Nonexhaustive over12!.
- E w4: all66 swaps+greedy; 24 restarts+6000-step SA killed at deadline;
  no additional minima beyond swaps/hillclimb; no global proof.
- Pod S w2:66 swaps,288 single-entry edits original(99 hitting evaluated),
  66 further swaps from best swapped,99 hitting edits on refined swapped;
  D171 found as one single-entry edit. Extra K9 bases/shears NOT scanned;
  coverage gap. No exhaustive12!/global order proof.
- Pod S w4 local search only baseline .0404289 and earlier swaps; no
  D171; lower_Phi_global False; no new record.
- E w1 `outputs/n12_order_opt.json` truncated/invalid JSON at deadline; E
  root flags w1 partial/invalid/docs missing; tail matches swap/hill but
  not a valid receipt. E root PHASE45_RESULTS headline only best R2
  .0193907911701241/bestRphi .597010947055, predates Superseding D171
  .0132830642852957; root `missing` notes nonexhaustive/no global order/
  all-n proof/no counterexample/corridor unchanged.
- E w5 PTC PASS: checks n12.witness.rank_hitting_D149,
  n12.permutation_search, audit.phase45_inventory; PTC D171 refine matches
  own.
- E w3 theory: coordinate permutation acts on columns; box/weights
  invariant ⇒ |D|,Z,weight hist,Ea,target,Cfull,Rfull,H−L,rank,hitting
  invariant; R2/Rphi/RJ order-dependent through prefix conditionals; no
  rearrangement/global order optimality proof delivered.

## 4. Verdict / carried

Own independent enumeration verifies base D149 and new D171 witnesses
exactly; new best n12 R2 **.0132830642852957** below prior .040428933615
and semigroup2a, but above n9 R2 .006290758767 (ratio~2.112) and Rphi
.638258822395 far above n9 .429682791149; Rphi candidates .597010956279/
.602250733682 above prior n12 Rphi record .573899143626 (not beaten).
R2/Rphi positive throughout; no R2/Rphi≤0; RJ/Rfull negative allowed.
Search nonexhaustive over12!/shears; no global order or all-n proof; no Θ
counterexample/bound; corridor unchanged.

Carried: n9 global R2+.006290758767,Rphi+.429682791149; n15 bestR2 product
a+b .028246190992524234,bestRphi non-product .726389806580; n12 prior
bestR2 .040428933615 (now superseded .0132830642852957 D171),bestRphi
.573899143626 (unchanged); n18 product R2 min .012581517534 (non-product
Rphi .909595504277 lower than product); n21 product R2 min
.0502016232179465 (non-product Rphi1.011856245252); n18 exact P18,n21
exact P21 own-verified values carried; no R2≤0/Rphi≤0 counterexample; n6
K*/lead/exhaustive no R2/Rphi≤0; Phase44 semigroup products R2 matched
(2a,.a+b,2b,2a+b) but new n12 non-product refutes as lower bound; n9 b
indecomposable/sheared; no KKT/block proof. Phase43 P5 structural min
H×p2 R2 .392719957157/Rphi .584176013899; invalid w1 product_vertex/npy
discarded; no P5 LP vertex. Phase42 P4 corrected saved gaussian/sparse R2
.948095/.904328,Rphi1.160974/1.118162; E w4 raw .215/.412 falsified
missing u. Phase41 no P6 LP vertex; known n6 values corrected. Phase40
general n21 improvements vs seed only. Phase39 covering expected
uncovered703.0674689. Phase38 mixtures positive/far above n9. Phase33
late G3 interval cert n9 baseline R2≥.006262318627345616>0 local only;
Phase32–26 findings carried; α(C7⁴)=108 never upper; no new Θ bound.

## Receipts

`outputs/selftest_phase45.json`, `outputs/phase45_claim_audit.json`,
`outputs/n12_witnesses_phase45_audit.json`, `outputs/n12_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
