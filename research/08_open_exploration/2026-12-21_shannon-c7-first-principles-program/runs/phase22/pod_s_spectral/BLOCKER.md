# Pod S — Phase 22 BLOCKER (task-135, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: broader global/multistart search Q_C0*<0 or R_full≤0 on
P3/P6; targeted extreme points/faces; numeric only. No finite-only Θ claim.

## VERIFIED/NUMERIC in Phase 22

1. Base: C0*=.404881748688 (w4/w1/w2) gives H min .002224737470,p_outer
   .002224811229,H×H .150591726; w3 C0*=.404881769889 gives H/p_outer tie
   .002224761133. Known R_full: H .081251211089,p_outer2.184750497754,
   H×H .162502422178; all positive. Identity target=Ea ln verified.
2. w1 P3: 134 LP vertices min L .002224737470 at H/support49,max .556905828,
   min support49; 100 random mixtures min H; 60 H→vertex ray scans min
   .002429727(ε1e−4)>H. SLSQP valid: uniform .856718; H_eps
   .00222473744–.00222473746 H-type; valid random vertex starts
   .25848,.25973,.27855,.29272,.30192; valid mixture starts H/uniform.
   Invalid diverged status4/8 runs with huge negative L and negative mass
   p_min (~−1e8/−4.7e9) excluded, not candidates. Best valid near-H
   .002224737436,p_min−1.12e−13,sum1,|Aeqp−b|8.7e−16,|W3p−m1|2.1e−17,
   support49,R_full.081251211070; stricter feasible vertices L≥.002224737470.
3. w3/w4 P3: 40 random LP vertices all support125, min Q=.405652633
   (R_full .407263385); reweighted5 all support125 min .380595123; 200
   Dirichlet mixtures 56 low cosets min Q=.05629744,max.78762 all>H;
   56 coset supports size49 all baseline; known p1⊗p2 L.463269207,p1³
   .607570697,uniform3 .856718410,H×H .150591726; no product below H.
4. P6 hyperplanes (w2,w4,w3): condition every nonzero multiple K hits ±3
   (line equivalent all three magnitude classes {±1},{±2},{±3}). 19,608
   projective lines→29 signed-perm orbits→8 allowed. Z=12.6035613368,
   |D6∩K⊥| counts81–105. All8 positive; min p_outer rep(1,1,2,2,3,3):
   C .017538288828,T1.858618357316,R_full2.184750497754,L .002224811229.
   Other L: .017458537,.037324736,.043340982,.087658387,.118173304,
   .174523201,.455370065(product K=(1,2,3,0,0,0)). All R_full>0 range
   2.110386811–2.192049443.
   H×H→p_outer ray L positive:.001 .15068741,.01 .15149154,.1 .15423935,
   .5 .08844823,1 .002224811; H×H .150591726. Second K=(1,1,1,2,3,3)
   pK L .01745854,Rfull2.17633124; mixtures H×H t.1 .174166/.256053,
   t.5 .131528/1.136133 positive. Products780 all R_full>0,L>0; lowest
   L.03989162 uniform×uniform; H×H .15059173.
5. w4 P3 extremes table matches; dangerous mixture directions among
   H,p_outer,pattern(0,1,2,3),H×H all known L>0; no counterexample.
   General nonproduct P6 mixtures C_full untested (gap).
6. w5 re-audit pass true,audit_complete true; discrepancies: invalid
   negative-mass SLSQP artifacts excluded (reported min−7.09e31; H_eps best
   p_min−1.12e−13 numerical zero); w4 p1xp2 support note resolved105.
   Base verified; w2 8 orbits min .002224811229 above H baseline; w3 no
   negative; w4 consistent; all numeric, no exact cert.

## REMAINING BLOCKERS

### B1. No Q_C0*<0 or R_full≤0 counterexample
All broader P3/P6 searches negative for negativity: best H .002224737
(w4 C0*) / H-p_outer tie .002224761 (w3); H×H best R_full .162502422.
No counterexample/no point below baseline.

### B2. No global proof/certificate
Q≥0/R_full≥0 on P3/P6 unproved; Phase21 full586 Handelman LP numerically
infeasible (rank137/Farkas); no SOS/SDP certificate; no global lower bound
c n; no finite-only Θ claim.

### B3. Search nonexhaustive
No exhaustive minimum-support/vertex enumeration (valid vertices mostly
support124–125; H49; not proven minimal); no exhaustive all-face global
optimization; general nonproduct P6 mixtures C_full not computed; numerical
only, local optima/diverged runs filtered.

### B4. SLSQP artifacts/w4 note
w1 invalid diverged runs with negative mass/huge negative L must be ignored;
only valid feasible points count. w4 p1xp2 note resolved support105.

### B5. No Θ claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only
Θ claim.

## Single most important blocker to carry forward

> **Broader search still finds no negativity: best Q_C0* remains H
> .002224737–.002224761 and best R_full H×H .162502422; 8 P6 hyperplane
> minimizer orbits all positive (min p_outer .002224811; others≥.01746);
> 134 P3 vertices/H-rays/valid SLSQP/780 products/rays all positive. No
> counterexample; global Q≥0/R_full≥0 proof/certificate still open; numeric
> only, nonexhaustive.**
