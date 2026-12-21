# Pod S — Phase 17 BLOCKER (task-121, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: optimize Rφ/R2 over n=6 non-product u1 face, especially
perturbations of H×H and mixtures; seek Rφ≤0 or below H×H; exact sparse
evaluator; sample bounds if not exhaustive. No finite-only Θ claim.

## VERIFIED in Phase 17

1. n=6 face/tangent (w4): N117649; rank W^⊗6=15625; affine/tangent dim
   102024; support H×H=2401; outside115248; H×H vertex; tangent cone {z∈ker
   W6: z_x≥0 outside H×H}; product tangent dim436; nonproduct complement
   101588.
2. Explicit nonproduct P6 point p_outer=uniform on H6=ker(1,2,3,1,2,3),
   support16807; D6 coset weight sums12.6035613368, counts[105,104×6];
   W6 p_outer=θ^-6=.0007498995262 all cosets verified. H×H⊂H6 so
   z=p_outer−p0 feasible t∈[0,1].
3. p_t=(1−t)H×H+t p_outer: t=0 Rφ=.3049813259077,R2=.1625024221773;
   .001 .312993094038/.165283111919; .01 .365359608761/.190331379579;
   .1 .710509695857/.442205463152; .5 1.776281817718/1.511383334563;
   1 p_outer Rφ=2.460887309353969,R2=2.3019114894321 (lead sparse 110.9s;
   w1 coset evaluator; w2,w3 independently match). m=θ^-6=.0007498995262;
   target at p_outer1.8586183573165376, Eφ4.31950566667,Eneg4.16052984675,
   EH4.39259777711. Monotone increase; slopes at0 Rφ≈+8.011768,R2≈+2.78069.
4. First variation at H×H (w4): levels i=1,2,4,5 deterministic C=1; near C=1
   φ(1−ε)≈(ε/2)(1+ln(2/ε)), derivative→−∞ wrt C. Generic feasible
   nonproduct directions make deterministic levels nondeterministic
   (1−C_i=a_i t+O(t²),a_i>0) ⇒ Rφ right derivative +∞ positive barrier; no
   first-order negative Rφ; Rφ not differentiable/C² at H×H, no finite
   Hessian. Product uniform-ray slopes ~19.616 Rφ/~5.122 R2 positive.
   R2 at deterministic levels d/dt[−ln C_i]=−C_i'(0)≥0; nondeterministic
   levels i=0,3 may either sign; full directional derivative not computed by
   w4 but p_t slope positive +2.78069 and monotone.
5. Mixtures/tangent searched all >H×H: w1 hyperplane-product mixtures support
   4753: 0.5P11+0.5P22 Rφ1.086573181/R2.916789898, 0.1P11+0.9P22
   Rφ.622491034; cross same; w1 n3 tangent v=H2−H1,d=v⊗H1 or H1⊗v ε1e-4
   Rφ=.305841168/R2=.162693945, slopes+8.598418/+1.915229. w2 H×H+Q×H:
   t=.1 .570841594/.353864347,c=.095140266; t=.5 .955649959/.781305696,
   c=.159274993; Q×Q t=.5 1.086573181/.916789898,c=.181095530. w5
   H×H+coset mixture t=.001/.01/.1 Rφ .312798/.360107/.624305,R2
   .165203/.189534/.427541. w3 scan baseline+p_outer; no below.
6. w5 audit pass true discrepancies empty: own sequential evaluator; H×H
   support2401 q pairs21609 Rφ=.3049813259074,R2=.1625024221775 chain
   residual2.2e-13; p1^⊗6 support15625 q pairs1771561 Rφ=1.967741593173,
   R2=1.583778157244=6×p1, W residual6.5e-19; 5 small n3 sparse-vs-dense
   diff≤1.4e-16. w5 did not independently re-evaluate heavy p_outer but
   w1/lead/w2/w3 agree and audit other checks pass.
7. Best H×H Rφ=.304981325907,R2=.162502422177; per-coordinate
   c=.0508302209846,c2=.02708373702955. No nonproduct tested below; no
   Rφ≤0/R2≤0.

## REMAINING BLOCKERS

### B1. No counterexample/below-H×H point found
Every tested non-product/mixture/tangent p positive and above H×H; p_t ray
monotone increase; Rφ generic first variation +∞ barrier; R2 sampled slopes
positive. H×H best known. Sample search not exhaustive; no point Rφ≤0.

### B2. Global positivity/minimality unproved
No proof Rφ≥.304981325907 or R2≥.162502422177 on P6, nor Rφ≥c n>0; full P6
dim102024 not optimized; only structured rays/mixtures/scan. Need global
inequality or exhaustive/rigorous branch.

### B3. R2 nondeterministic-level sign
At H×H levels0,3 nondeterministic may in principle have either sign; w4 did
not compute full n6 R2 directional derivative along p_outer−p0. Finite p_t
shows positive slope/monotone; no general sign proof. Rφ nondifferentiable at
H×H (φ not C² at C=1); needs stratified tangent-cone analysis.

### B4. Untested non-product directions/finite-t
Other non-product H6/kernel points, full mixture weight optimization, far
from ray, random P6 points with large support; finite-t dips in R2/Rφ along
some direction not ruled out. Sample bounds only.

### B5. Sequential bound/Θ status
No p with Rφ≤0; no proof Rφ≥c n>0; if uniform positive c then H−L≥c n, weak
TRMI with β=c/lnθ, conditional Θ(C7)<θ; all open/unproved. Corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only Θ claim.

## Single most important blocker to carry forward

> **Non-product n=6 search remains negative: H×H=.30498133/.16250242 best;
> explicit p_outer∈P6 gives 2.460887/2.301911 and p_t ray rises monotonically
> (slopes+8.0118/+2.7807); all mixtures/tangents tested above H×H; generic
> nonproduct Rφ first variation +∞ barrier. No counterexample and no global
> minimality proof; R2 nondeterministic-level sign and finite-t dips open;
> sample bounds only.**
