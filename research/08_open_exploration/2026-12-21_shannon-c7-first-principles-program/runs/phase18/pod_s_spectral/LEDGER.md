# Pod S — Phase 18 LEDGER (task-124, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN. All writes under
`runs/phase18/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AE1 | Definitions/base values | VERIFIED (w1,w3,w4,w5) | R_J=Σ_i−ln(E C_i)−target≤R2; R_full=−ln C_full−target≤H−L; C_full=Σ_x p_x C_x=m^-2Σp_xp_y²W_xy². H n3 R_J=R_full=R2=.081251211088655,EC[.587847,1,1],C_full.587847183,target.450037047. H×H R_J=.162502422177277,R_full=.162502422177383,R2=.162502422177325,target.900074094011408,C_full.345564310301350,EC[.587847,1,1,.587847,1,1]. p1 .2049999034 both;p2 R_J.234696531457,R_full.260914675613,R2.311468746;p1³.614999710200 both;p1⊗p2 R_J.439696434857,R_full.465914579012;uniform2.110798232355 both;p1^⊗6 1.229999420400 both=6×p1. Hierarchy/order checked; R_full>R_J p2/p1⊗p2, R_full<R_J ray/p_outer; all positive. |
| AE2 | n3 optimization | VERIFIED NEGATIVE | w1 face dim218, analytic gradients validated~1e-10. SLSQP R_J .99H nit2=.081251211036 p_min−2.0e-13 negative (tolerance, not genuine), .999 nit6=.081251211107; R_full .99H=.08125121108865, .999 nonconverged .082438649>H. Random vertices w1 min R_J.484900591,R_full.412435036; w3 12 vertices min R_J.509210571,R_full.474282726; 60 mixtures min R_J.575799583,R_full.498980157; 7 coset lines min H; n2 local above p2. Slopes H→uniform R_J+2.191171,R_full+1.186316; H→12 vertices min R_J+1.640668,R_full+1.044715. w4 ray t.001 .083442717/.082438649;.01 .103199994/.093238000;.1 .304254584/.212640057;1 2.110798232 both; finite positive no φ barrier. H×H product-ray slopes double R_J4.38234,R_full2.37263. |
| AE3 | n6 p_outer/p_t ray/mixes | VERIFIED NEGATIVE | w2 extended sparse evaluator H×H0.93s,p_outer7.4s. p_outer=uniform H6=ker(1,2,3,1,2,3),support16807: R_J=2.2391122639650147,R_full=2.184750497753595,R2=2.3019114894320998,target1.8586183573165378; w4 R_full matches2.1847504978. p_t: t.001 .164654229105/.162946222290/.165283111919;.01 .184075811498/.167109211164/.190331379579;.1 .383778032867/.225844022783/.442205463152;.5 1.364235944651/.911102471482/1.511383334563;1 2.239112263965/2.184750497754/2.301911489432. All above H×H; secant slopes at.001/.01/.1 R_J2.1518,2.1573,2.2128;R_full.4438,.4607,.6334 positive,no dip. w3 t=.5 mixes R_J.944454,.944454,.748136 above; R_full nonproduct n6 not computed by w3. |
| AE4 | w5 audit | PASS | Pass true discrepancies empty; independent definitions/evaluator; H/H×H/p1/p2/p1³/p1⊗p2/uniform values match; hierarchy/order; no genuine below-H/≤0; SLSQP tiny below flagged tolerance;p_outer heavy R_full not independently recomputed by w5 but w2/w4 agree. |
| AE5 | **No below-H/R≤0** | VERIFIED sampled | H n3 R_J=R_full=.081251211089 best; H×H .162502422177 doubles. All P3/n2/n6 samples positive and at/above H/H×H; no R_J≤0 or R_full≤0. |
| AE6 | Global positivity/minimality | OPEN | No proof R_J≥c n or R_full≥c n; no global H/P3 or H×H/P6 proof; sample limits only; n6 only p_t/products/mixes; full P6 dim102024 not optimized. |
| AE7 | R_full vs R_J/R2 ordering | VERIFIED non-ordered | R_full<R_J/R2 along H→uniform ray and p_outer; R_full>R_J at p2/p1⊗p2; R_full is more dangerous scalar target along rays but still rises from H. Need global sign analysis C_full. |
| AE8 | Finite slopes/no φ barrier | VERIFIED sampled | At H R_J/R_full first slopes finite positive (2.19117,1.18632); no negative first-order direction found; finite-t dips/other directions not ruled out. |
| AE9 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; if uniform R_J≥c n or R_full≥c n then weak TRMI with β=c/lnθ and conditional Θ(C7)<θ; all open/unproved. |

## One-line Phase-18 outcome
No below-H/R≤0 found for R_J/R_full: H n3 .081251211089 best, H×H
.162502422177 doubles; p_outer R_J2.239112/R_full2.184750 and p_t ray
increases monotonically (finite positive slopes, no barrier/dip); all tested
vertices/mixtures above. R_full can be <R_J/R2 along rays but positive. No
global proof; sample limits only; corridor unchanged.
