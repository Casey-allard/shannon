# Pod S — Phase 31 (`c7-pod-s`, task-162, tree-6be26c8968d658d3)

Focus: per-coordinate Y_i=−ln C_i distributions/cumulants at n9 R2 shear;
sharp bounded envelope G(mu,var); test sum G≥−RJ+cn; flattening perturbations.
No finite-only Θ claim.

Read: PHASE31_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> lead/, w1_Yidist/ (INVALID warning),
w2_envelope/, w3_envelope_theory/, w4_flattening/, w5_phase31_audit/.

Headline: **sharp mean+variance Jensen-gap envelope FAILS to certify R2.**
Baseline K9 [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]:
R2=.006290758767,R_J=−.020822570100,R_phi=.516431574789,gaps sum=.027113328867.
Correct per-level μ=E[Y]=[.430449407,.201015804,.510114941,.200706920,0,
.313551502,0,0,0], variances [0,.004798711,.029922283,.001457489,0,
.012613254,0,0,0], κ3 [0,.000480695,−.012927570,.0000123135,0,−.002744899,0,
0,0], κ4 [0,7.11797e−5,.006827278,2.41116e−6,0,.001013902,0,0,0], EC
[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1], g
[0,.002319437,.017281464,.000726528,0,.006785900,0,0,0]. w1_Yidist output
INVALID (EC>1, negative means; uncorrected; not used). G(μ,v)=ln[(d²e^{v/d}
+v e^{−d})/(d²+v)], d=ln7−μ, extremizer {a=μ−v/d,L}; G=[0,.001449770685,
.009806298213,.000440203380,0,.003922265174,0,0,0]; ΣG=.015618537452 <
−R_J=.020822570100 (margin −.00520403, FAIL c=0) and <−R_J+c0n=
.027113328868 (margin −.01149479, FAIL c0=R2/9); c_env=−.00057823<0.
Actual gaps exceed envelope by42.4%; interior atoms no C=1/7; G not jointly
convex. Flattening w4 14,042 evals: best R2 baseline, no R2 lowering/negative;
best gap .017078442202 at shear φ[[1,5],[3,3],[4,1]] but R2 .125286164 worse,
R_J+.108207722. w5 final audit pass true with w1 invalid and own earlier
G-L error (.5888626) retracted; float64 finite sums; no exact cert;
corridor unchanged.
