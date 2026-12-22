# Pod S — PHASE 27 RESULTS (task-150, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase27/pod_s_spectral/`. **Status:** Phase-27 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase26 lead synthesis correction accepted (Pod S Phase26 negative-D
witnesses used missing q row-marginal weight and must not be cited; arbitrary-p
refutation stands independently via Pod E/Pod V normalized evaluator).

**Task:** enumerate/search 2D hitting planes K≤F7^6 and n9 analogues;
independently compute R_full/R_J/R2/R_phi at uniform K⊥; start from pairs
(1,5),(1,3),(2,2),(4,1),(6,5),(4,6); seek further failures; certify orbit
counts.

**VERDICT:** Lead hitting-plane crystal **verified independently**: K basis
v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6), |K|=49, all 48 nonzero hit {3,4},
K∩{0,±1,±2}^6={0}, K∩D6={0}, K⊂A6; p=uniform on K⊥ (|K⊥|=2401) satisfies
W6p=θ^-6 1 residual6.5e−19, exact P6 u1 minimizer. At this valid P6 point:
E[a]=2.012287188989,target=1.184960677649,C_full=.326405868418,
**R_full=−.065347000818 (NEGATIVE)**, R_J=.105648766900,R2=.190253473026,
R_phi=.328820050559 all positive; **actual H−L=ln2401−6lnθ=.588069270741
(positive). Lead brief's H−L≈4.47989 is an arithmetic typo—correct .58806927**.
Hierarchy R_full<R_J<R2<R_phi<H−L; only R_full loses positivity; R_full is
still a valid lower bound (negative<trivial) and this refutes R_full
positivity, not H−L/R_J/R2/R_phi/TRMI/collision floors. **n6 enumeration
(w2):** 25 row types,593,775 multisets, **4,228 hitting multisets, 7 GL2
orbits** sizes [28,1008,336,1008,336,1008,504]; R_full one negative orbit
(lead K, size504) −.065347, others .048171 or .162502; min/max E_adj
1.5284959/2.0122872. R_J/R2/R_phi are NOT coordinate-permutation invariant; **full 5040
coordinate-order scan finds R_J NEGATIVE at orbit5**: rows ordered
[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]] → basis v1=(0,2,3,1,1,0),
v2=(1,5,3,2,0,2), |K⊥|2401, K⊥∩D6 size11, hitting verified, exact P6;
**R_J=−.020398119960**, R2=.030747107975>0, R_phi=.328194578473>0,
R_full=.048171111079>0; w1 independently confirmed R_J=−.0203981199593579,
R2=.0307471079749773,Rphi=.3281945784727502,Rfull=.0481711110785470.
Overall minima over all 5040 orders: **R_J=−.0203981199597 (orbit5)**,
R2=+.0219554322254 (orbit5), R_phi=+.2968474043465 (orbit1); R2/R_phi
positive in all 5040 orderings; no R2/Rphi≤0. Lead orbit6 min over orders
R_J=+.0221317786,R2=+.0597250655,Rphi=+.3273272189 (all positive); lead
original ordering R_J=.10564877 etc. Thus R_J positivity also fails at a
genuine P6 hitting-plane crystal; R2/R_phi survive there. **n9
(w4):** K9=K6⊕<1,2,3> gives R_full=.01590421027 (additive −.065347+.081251),
R_J=.186899978,R2=.271504684,R_phi=.481310714 all positive; three-line direct
sum all positive .2437536; 69 random K6⊕K3 min values positive (R_J
.06085309,R2 .10320664,R_phi .44933807,R_full .01590421); general random 3×9
0/3000 hitting; no n9 failure found. w3 notes n12 K6⊕K6 Rfull=−.130694
persists but RJ/R2/Rphi positive (.2112975/.3805069/.6576401). w5 final audit
pass true,audit_complete true; only discrepancy lead H−L typo. No further
negative R_full beyond orbit6/n12; no RJ/R2/Rphi≤0 found. No finite-only Θ.

---

## 1. Lead K verification (w1,w3,w5; values agree)

K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6); K size49, nonzero48, 0 bad on
{3,4}; K∩B6={0} (B={0,±1,±2}); K∩D6={0}; K⊂A6; |K⊥|=2401; K⊥∩D6 size13
(0+12 nonzero), weight counts {0:1,4:4,5:8}; Z=1.8005087624=2401θ^-6.
Hitting K⊂A6 zero-mode Fourier support ⇒ every nonzero Fourier mode product
zero, only zero frequency survives ⇒ W^{⊗6}p=θ^-6 1; R6 PSD and energy
pᵀWp=θ^-6 ⇒ p∈P6 exact minimizer. Residual6.505e−19.
Values: E[a]=2.012287188989356; target=Ea ln(1/u1)=1.1849606776491175;
C_full=E_q[∏q_j]=.3264058684183343; **R_full=−lnC_full−target=
−.065347000818146**; R_J=.105648766900101; R2=.190253473026162;
R_phi=.328820050559253; H=ln2401=7.783640596221253; L6=6lnθ=
7.195571325480348; **H−L=.5880692707409052**.
EC levels [.494144235971,.826584903129,.728297466967,.924794924653,1,1];
EH sum1.773029948; Eneg sum1.375213884; Ephi sum1.513780729.
Lead comparison: lead Ea/Cfull/Rfull/RJ/R2/Rphi match; **lead H−L 4.47989
INCORRECT → .5880692707** (w1/w3/w5 all flag).

## 2. Theory: which relaxation fails (w3)

R_full=−ln C_full−target uses full-row collision C_full; −ln C_full=
1.119613677 < target=1.184960678, so R_full=−.065347. It loses prefix
correlation; R_full≤H−L trivially remains true (negative<positive). Hierarchy
at this point: R_full(−.06535)<R_J(.10565)<R2(.19025)<R_phi(.32882)<H−L
(.58807). Actual gap EH−target=.588069271. Hitting condition K∩B6={0} ⇔
K⊂A6; uniform K⊥ exact P6 minimizer via Fourier zero modes + R6 positivity.
Uniform K⊥ values determined by D6∩K⊥ weight counts N_a:
Z=ΣN_a u1^a, E=ΣaN_a u1^a/Z, Cfull=θ^12ΣN_a u1^{2a}/2401². Sequential
R_J/R2/R_phi also depend on coordinate-prefix patterns/order, not only weight
enumerator. Coset translates same. Hitting linear K rate≤1/3 (Alon–Füredi;
n6 dim2 tight). No all-n positivity proof; rate≤1/3 cannot reach ρ*.

## 3. n6 hitting-plane enumeration and order scan (w2,w1,w5)

Enumerated row types (v1_i,v2_i)∈F7² up to GL2/scaling? 25 row types;
multisets C(30,6)? 593,775; hitting multisets **4,228**; classify under signed
coordinate permutations → **GL2 orbits 7** sizes [28,1008,336,1008,336,1008,
504] sum4228. R_full/Eadj/C/target orbit-invariant; values:
- orbit0 Rfull .1625024222, Eadj1.5284959262,C.3455643103,target.9000740940;
- orbit1 .0481711111,E1.7703915576,C.3359850894,target1.0425173858;
- orbit2 .1625024222 (same invariants orbit0);
- orbit3 .0481711111 (invariants orbit1);
- orbit4 .0481711111 (invariants orbit1);
- orbit5 .0481711111 (invariants orbit1);
- orbit6 **−.065347000818**,E2.012287189,C.3264058684,target1.1849606776
  (lead K orbit,size504).
Only one R_full-negative orbit. min_Rfull−.065347; max .162502; min Eadj
1.528495926; max Eadj2.012287189.
**Order dependence:** R_full invariant under signed coordinate perms; R_J/R2/
R_phi not. Canonical rep values differ from lead ordering: e.g. orbit6 rep
R_J=.162355828,R2=.282184690,Rphi=.463100916; lead original ordering
R_J=.105648767,R2=.190253473,Rphi=.328820051 (w1/w2 03_lead_ordered agree).
w2 **full 5040 coordinate-permutation scan per orbit** (exhaustive prefix DP,
validated direct): overall minima **R_J=−.020398119960 (orbit5)**,
**R2=+.0219554322254 (orbit5)**, **R_phi=+.2968474043465 (orbit1)**;
R2/R_phi positive in all 5040 orderings; **only orbit5 has R_J negative**.
Explicit R_J-failing P6 crystal rows order
[[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]]; w1 independently confirmed
R_J=−.0203981199593579,R2=.0307471079749773,Rphi=.3281945784727502,
Rfull=.0481711110785470,H−L=.5880692707409052, EC levels
[.7346970641,.7376848874,.9582643319,.6928428331,1,1]. This refutes R_J
positivity at a P6 crystal; R2/R_phi remain positive there. Lead orbit6
min over orders R_J=.0221317786,R2=.0597250655,Rphi=.3273272189 positive.
R_full orbit count certified (4228 multisets/sum orbits).

## 4. n9 analogues (w4,w3)

D9 size19683; n9 face gap H−L=6ln7−9lnθ=.882103906111.
- K9=K6lead⊕<(1,2,3)> dim3 hitting; A size39; Z=2.4159773526;
  C_full=.191876770192; E=2.776535152101; target=1.634997724655;
  **R_full=.015904210271** (=−.065347000818+.081251211089 additive),
  R_J=.186899977988,R2=.271504684115,R_phi=.481310713513 all positive.
- Direct sum of three m3 lines (1,2,3): A27,Z2.4159773526,C.2031390063,
  R_full=R_J=R2=.2437536333,R_phi=.4574719889 positive.
- Random hitting K6 (2×6) + fixed K3: 69/5000 trials hit; min values
  R_full=.01590421027,R_J=.06085309,R2=.10320664,R_phi=.44933807; 0 negative
  R_full, 0 nonpositive RJ/R2/Rphi.
- General random 3×9 K: 0/3000 passed hitting; no sample analyzed.
- No n9 R_full<0 or R_J/R2/R_phi≤0 found. Not complete n9 classification;
  coverage/cost reported.
- w3 product note: n12 K6⊕K6 gives R_full=−.130694002 (negativity persists
  under products) while R_J=.211297534,R2=.380506946,R_phi=.657640101 all
  positive; n9 K6⊕H3 R_full+.0159042. Rate≤1/3 cannot reach ρ*; no all-n
  positivity proof.

## 5. Audit (w5 final)

pass:true, audit_complete:true; only discrepancy lead brief H−L typo
4.47989 vs correct .588069270741. Independently verified K hitting/K∩D6/
K⊂A6/P6 residual6.51e−19, lead K values, hierarchy; R_full negative valid
lower bound; w2 orbit counts 7/4228 and R_full values; **NEW R_J failure independently
confirmed:** orbit5 order rows [[0,1],[2,5],[3,3],[1,2],[1,0],[0,2]] has
R_J=−.02039811996,R2=.030747107975,Rphi=.328194578473,Rfull=.048171111079
(w1 recompute matches; w5 updated discrepancy); R2/Rphi positive all5040;
w4 n9 values/random; w3 theory. No R2/Rphi≤0, no n9 negative; no
finite-only Θ claim.

## 6. Status / gaps

**Established:** lead K crystal verified; R_full=−.065347 at valid P6 point
while R_J,R2,R_phi positive there and H−L=.588069 positive; n6 enumeration
4228 hitting multisets/7 GL2 orbits, one R_full-negative orbit; **full5040
order scan finds R_J=−.02039812 negative at orbit5 ordered P6 crystal
(R2=.030747,Rphi=.328195,Rfull=.048171 positive)**; R2/Rphi positive all
orderings; n9 constructions/random no failure; n12 product R_full persists
negative. **Open:** no n9 negative found/complete n9 classification; R_full
and R_J positivity routes fail at P6 crystals; R2/Rphi no failure found;
no all-n proof; no finite-only Θ claim.
Corridor unchanged.

## 7. Files

`PHASE27_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_lead_K_verify/`,
`w2_scan_n6_planes/`, `w3_plane_theory/`, `w4_n9_planes/`,
`w5_phase27_audit/`.
