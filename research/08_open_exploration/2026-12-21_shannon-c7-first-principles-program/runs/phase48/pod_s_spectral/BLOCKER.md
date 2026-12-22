# Pod S — Phase 48 BLOCKER/VERDICT (task-213, tree-6be26c8968d658d3)

**NO genuine Rphi below n9 .429682791149 and NO Rphi≤0 counterexample.**
Best Rphi remains C1 n9bestRphi vertex q=δ0: R2.261451487651,Rphi
**.429682791149**,RJ.202629573138,Rfull−.047144442521. No interior coset-
simplex q improved any tested plane below its vertex.

**Floating artifacts flagged (NOT drops):** w4 C1 best q≈δ231 weights
[.9999999999999943,5.68638588554e−15],Rphi .4296827911491268 vs base
.429682791149131 diff−4e−15 ⇒ its `below_n9_Rphi:true` is pure rounding at
near-pure vertex; w2 C1 .429682791139 ~1e−11 below baseline floating noise.
Neither genuine drop.

**w1 dense evaluator/directions:** all342 single-coset rays from vertex
(eps1e−5) increase both metrics: C0 min dRphi5.552(c193,Rphi.516487096770),
max11.908; all dR2>0 min2.026(c154,R2.006311023178). C1 min dRphi8.9645
(c11,Rphi.429772436173),max10.9799; all dR2>0 min1.947(c125,R2.261470959102).
104 multi_perturb evals none below vertex (C0 bestRphi.5169270756,any_below_
vertex_Rphi false,any_Rphi_le0 false,any_R2_le0 false). Sparse SLSQP softmax on R_phi supports k=3,5,8: C0 best .516431576674; C1 best .429689492894 (above vertex~6.7e−6); near-vertex sparse k≤20 C1 best .430301723918/R2.261602524051. Full dense343-dim nonconvex optimization not run due per-eval cost; allowed sparse fallback done. w1 docs present.

**w2 nine planes (~3180 evals~15s):** per plane347–359 evals:14 random pair
differences continuous t;random sparse Dirichlet k=2,3,5,10,20,50;local coset
swaps;k=6 perturbations;SLSQP fixed k=5 (finite-diff,maxiter8,ftol1e−8,nit2–5)
all at/above vertex. Vertex Rphi/R2: C1 .429682791139/.261451487651;common
s[1,2]/.s[6,5] .477095115040/.194811174010;C3 .480685241416/.111998319064;
C2 .481310713521/.271504684115;s[2,5]/[5,2] .482648522204/.134593782962;C4
.483797849572/.125286163881;C0 .516431574791/.006290758767. No plane lower
than C1; no Rphi≤0. docs present.

**w4 six planes×528=3168 evals wall~37.9s:** C1,C0,shear1_2,2_5,0_0,1_3.
All342 nonidentity coset rays at δ0 strictly positive Rphi slope every plane:
C1 min8.906348695,max10.979939928,mean10.146497790,neg0;C0 min4.8549;shear1_2
7.2004;shear2_5 5.1344;shear0_0 4.9819;shear1_3 6.2638. Random sparse k≤8×30
Dirichlet + Nelder-Mead k=2,3,4 never lowered Rphi. Best C1 as flagged
.4296827911491268 numerical; C0 .5164315747889983;shears .47709511503913804,
.48264852220376375,.48379784956689953,.49843818026610776. Rphi_le0 false;
R2≤0 false; no genuine below-n9. docs present.

**w3 structural/KKT:** all vertices translation-equivalent for fixed K; near-
vertex slopes positive (all342 w1/w4); nonconvex q↦R2/Rphi with interior humps
(C0 pair midpoints bestR2.6056,bestRphi1.0765;C1 .8625/1.1452;uniform q=1/343
R2 6.332394697,Rphi6.659396020); no interior dip below vertex in prior
2825+5730 scans nor Phase48; nonconvex multi-direction interior minima not
excluded; full343-simplex SLSQP not completed/global proof absent. **Rigorous
φ(C)≥−lnC⇒Rphi≥R2 always; equality iff every conditional uniform on support
(C∈{1,1/2,…,1/7}) a.s.** Vertex gaps C0 .510140816,C1 .168231303. Support
s≤3 chords numerical; no uniform positive lower bound overΔ343 proved; no n9
q with R2≤0 found; no all-n proof. docs present.

**w5 semi-audit final pass:true,audit_complete:true:** audited w1 dense
directions,w2,w4,w3; flagged w4 below_n9:true and w2 1e−11 as floating
artifacts, not genuine; no interior improvement/no Rphi≤0; semi-audit only
(values/directions from summaries; no full independent recompute). w1/w2/w3/w4 docs present.

**Open:** no genuine Rphi below n9/no Rphi≤0; w1 dense full343 optimization not run (sparse fallback all above vertex); w2/w4 sparse/SLSQP searches vertex-limited; global Δ343
proof absent; nonconvex interior dips not excluded in principle; float64 only;
no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor
unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.
