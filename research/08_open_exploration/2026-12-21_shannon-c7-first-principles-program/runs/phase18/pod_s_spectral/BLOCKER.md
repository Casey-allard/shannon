# Pod S — Phase 18 BLOCKER (task-124, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: optimize R_J/R_full over P_n at u1 and n6 face; seek
below-H point or R≤0; sample limits only. No finite-only Θ claim.

## VERIFIED in Phase 18

1. Definitions/values (w1,w3,w4,w5): u1=.5549581320873712,θ=3.3176672073940954.
   R_J=Σ_i−ln(E C_i)−target (valid≤R2); C_full=Σ_x p_x C_x,C_x=Σ_yK_x(y)²,
   R_full=−lnC_full−target (valid≤H−L; =m^-2Σp_xp_y²W_xy²); target=nΛln(1/u1).
   **H n3 R_J=R_full=R2=.081251211088655**, EC=[.587847,1,1],
   C_full=.587847183,target.450037047. **H×H n6 R_J=.162502422177277,
   R_full=.162502422177383,R2=.162502422177325**, target.900074094011408,
   C_full=.345564310301350,EC=[.587847,1,1,.587847,1,1]. p1 .2049999034 both;
   p2 R_J=.234696531457,R_full=.260914675613(R_full>R_J),R2=.311468746;
   p1³ .614999710200 both; p1⊗p2 R_J=.439696434857,R_full=.465914579012;
   uniform n3 2.110798232355 both; p1^⊗6 1.229999420400 both=6×p1.
   R_J≤R2≤Rφ,R_full≤H−L checked; all positive. R_full vs R_J/R2 not ordered
   (R_full>R_J at p2/p1⊗p2; R_full<R_J along H→uniform/p_outer).
2. w1 P3 face dim218 analytic gradients validated (~1e-10). SLSQP: R_J from
   .99H+.01uniform nit2=.081251211036 (p_min−2.0e-13 negative; tolerance,
   NOT genuine below-H; w5 flag), .999/.001 nit6=.081251211107; R_full
   .99H nit2=.08125121108865; .999 nonconverged status4=.082438649>H. All
   feasible converged return H. Random vertices w1 min R_J=.484900591,
   R_full=.412435036; w3 12 vertices R_J .509210571–.608126853,R_full
   .474282726–.560821784; w3 60 mixtures min R_J=.575799583,R_full=.498980157;
   7 coset lines min H; n2 local above p2. H→uniform slopes R_J≈+2.191171,
   R_full≈+1.186316; H→12 vertices min slopes R_J+1.640668,R_full+1.044715.
   w4: t=.001 R_J=.083442717,R_full=.082438649; .01 .103199994/.093238000;
   .1 .304254584/.212640057; 1 2.110798232 both; slopes finite positive no
   φ barrier. H×H product-ray slopes double R_J4.38234,R_full2.37263.
3. w2 n6 exact extended sparse evaluator: H×H0.93s,p_outer16807 7.4s.
   p_outer=uniform H6=ker(1,2,3,1,2,3): **R_J=2.2391122639650147,
   R_full=2.184750497753595**, R2=2.3019114894320998,
   target1.8586183573165378; R_full<R_J<R2; w4 independently R_full
   2.1847504978. p_t ray:
   t.001 R_J .164654229105,R_full .162946222290,R2 .165283111919;
   .01 .184075811498/.167109211164/.190331379579;
   .1 .383778032867/.225844022783/.442205463152;
   .5 1.364235944651/.911102471482/1.511383334563;
   1 2.239112263965/2.184750497754/2.301911489432.
   All above H×H; secant slopes R_J2.1518,2.1573,2.2128; R_full
   .4438,.4607,.6334 positive; no dip. w3 saved Phase17 t=.5 mixes R_J
   .944454,.944454,.748136 above; R_full nonproduct n6 not computed by w3.
4. w5 audit pass true discrepancies empty: independent definitions/evaluator;
   H/H×H/p1/p2/p1³/p1⊗p2/uniform values match; hierarchy/order checked;
   no genuine below-H/≤0; SLSQP tiny below flagged tolerance;p_outer heavy
   R_full not independently recomputed by w5 but w2/w4 agree. No counterexample.

## REMAINING BLOCKERS

### B1. No below-H/R≤0 point found
H n3 R_J=R_full=.081251211089 remains best; H×H=.162502422177 doubles.
All sampled P3/n2 vertices/mixtures/lines, n6 products/p_t/mixes positive and
at/above H/H×H. No R_J≤0 or R_full≤0.

### B2. Global positivity/minimality unproved
No proof R_J≥c n or R_full≥c n uniformly; no proof H global over P3 or H×H
over P6; sample limits only. n6 only p_t/products/mixes; no full P6 dim102024
optimization; no exhaustive mixture optimization.

### B3. R_full vs R_J/R2 ordering / most dangerous target
R_full can be below R_J/R2 along mixtures (H→uniform ray; p_outer
R_full2.18475<R_J2.23911<R2 2.30191), while R_full>R_J at p2/p1⊗p2. R_full
is the more dangerous scalar target along tested rays; still rises from H.
Need sign/global analysis of C_full.

### B4. Finite slopes/no φ barrier
At H/R_J/R_full have finite positive first slopes (R_J2.19117,R_full1.18632),
unlike Rφ's +∞ barrier; no negative first-order direction found, but
finite-t dips/other nonproduct directions not ruled out. No uniform lower
bound or proof; R_full≤H−L valid but not ordered with R2/R_J.

### B5. No Θ claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; if uniform
R_J≥c n (or R_full≥c n), then via R_J≤R2≤H−L or R_full≤H−L gives weak TRMI
with β=c/lnθ and conditional Θ(C7)<θ; all open/unproved. No finite-only Θ.

## Single most important blocker to carry forward

> **No below-H or R≤0 point for R_J/R_full: H n3 .081251211089 is best,
> H×H .162502422177 doubles; p_outer R_J2.239112/R_full2.184750 and p_t ray
> increases from H×H (positive finite slopes, no barrier/dip); all mixtures
> above. R_full can be lower than R_J/R2 along rays (more dangerous) but
> positive. No global lower bound/proof; sample limits only.**
