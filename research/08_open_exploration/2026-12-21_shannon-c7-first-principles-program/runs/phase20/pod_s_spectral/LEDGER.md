# Pod S — Phase 20 LEDGER (task-130, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN, NOT RUN. All writes
under `runs/phase20/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AG1 | Normalized Q_C0*/correction | VERIFIED (w1,w3,w4,w5) | Q_C0/m²=1−lnC0−C_full/C0−target; C0*=.404881769889(w3)/.404881748688(w4). w3 C0* values H .002224761133,p_outer .002224761133 tie,H×H .150591718695,uniform3 .856718363490,p1 .013350214758,p2 .161684483225,p1³ .607570691353,p1⊗p2 .463269210799; w4 C0* H .002224737484(min),p_outer .002224811201,H×H .150591726362,uniform3 .856718409642,uniform6 .039891620638,p1³ .607570697476,p1xp2 .463269206900. At C_H H .081251211089,H×H .043366981304,p_outer−.357164874894; C0=1 H−.03788423,H×H−.2456384,p_outer−.87615665. w1 correction: C0* makes known five positive (H min,p_outer near active); earlier no-C0 claim at C_H/Cstar wrong. Lead p_t L positive .001 .1506874,.01 .1514915,.1 .1542393,.5 .0884482,1 .002224808. |
| AG2 | H first-order tangent LP | VERIFIED (w3) | Analytic gradient at H; feasible tangent cone {d∈kerA:d_out≥0},sum outside=1; min∇Q(H)·d=+2.514626657775>0 HiGHS optimal,max|Ad|7.3e-13; H first-order optimal all feasible P3 directions. Along d_H saved (res≤3.6e-14): t1e-4 Q .00247618/Rfull .08138961;.001 .00473492/.08263568;.003 .00972845/.08540803;.01 .02692572/.09514436;.02 .05074341/.10912875;.03 .07368885/.12317768;.05 .11700703/.15135701 increasing. w4 H→uniform L .00224629(t1e-5),.00244026(1e-4),.00437839(.001),.02360440(.01),.200738(.1),.856718(1). |
| AG3 | P3 search at C0* | VERIFIED NEGATIVE | w1 SLSQP: uniform .8567184096; .99H+.01uniform .002224737469 at H status4 boundary; random starts .23220255,.24845841,.27072820;30 random vertices L∈[.4456905733,.5542702565]; one infeasible ignored. w2 39 candidates at .40488175 all positive; min H .00222473893476; uniform .856718406810;p1³ .607570697100. w3 Phase19 samples all positive; no SLSQP/multistart/Hessian at C0*, no B&B, no separating direction; n6 nonproduct C_full not recomputed (lead p_t positive from stored C,T). No Q<0 or R_full≤0. |
| AG4 | Prospective Handelman LP (w1) | FORMULATED; NOT ASSEMBLED/SOLVED | p=pH+Bz,z∈R218; g_i=p_i≥0; degree3 ansatz Q(z)=Σ_{|α|≤3}c_αg(z)^α,c≥0; G=F7³⋊(sign flips×S3) order16464; Burnside monomial orbits degree0..3[1,1,20,564], cumulative586 nonnegative orbit vars vs~6.8M nonsym. Not done: orbit sums in invariant z basis/match Q; no LP/SDP run; no objective/status/gap/dual. |
| AG5 | Sparse Gram/SDP obstruction (w2) | NOT RUN | P3 dim218,rank125,343 ineq; Q cubic→quartic homogenize; degree2 monomials343 vars59,340; dense Gram symmetric entries1,760,647,470; translation F7³:174 monomial orbits=1 trivial+173 regular ⇒ invariant Gram342 blocks173+1 block174=5,162,667 quadratic vars; hyperoctahedral blocks not built; no sparse SDP run. Handelman degree3 LP monomials C(346,3)=6,843,880 not attempted;p_i≥0 multipliers not built. primal/dual None,gap None,no PSD/rational cert,no infeasibility proof. |
| AG6 | Symmetry counts/local Q (w4) | VERIFIED | G=F7³⋊(C2³⋊S3) order16464; Burnside13 cycle types; ambient monomial orbits d0..6=1,1,20,564,38276,2,501,992,143,834,916; cumulative≤4=38,862 (before affine ideal reduction; smaller not computed); symmetry alone insufficient; no invariant SOS/Handelman SDP built; narrow H/p_outer margins force affine ideal/face/KKT reduction. |
| AG7 | w5 audit | PASS | pass true discrepancies empty with SOS/p_t gaps flagged; no w1/w2 certificate outputs at audit time; no w3/w4 counterexample at audit time; known values verified; no proof claim. |
| AG8 | **Certificate/dual/counterexample** | NONE FOUND/OPEN | No assembled/solved Handelman LP or sparse Gram SDP; no PSD/rational cert; no rigorous dual gap; no explicit separating direction; no Q<0 counterexample; H first-order min +2.5146; known/random/p_t positive min +.00222476 H/p_outer. |
| AG9 | Global/second-order/n6 gaps | OPEN/NOT DONE | No full Hessian/SLSQP multistart at C0* on P3; no interval B&B global bound; no n6 nonproduct C_full/target mixtures; near-tight margins. |
| AG10 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no global Q≥0/R_full≥0 proof; no finite-only Θ claim. |

## One-line Phase-20 outcome
No actual SOS/Handelman certificate/dual gap/separating counterexample found:
Q_C0* positive at known/random samples, min +.00222476 at H/p_outer tie; H
first-order optimal over P3 tangent cone (min derivative +2.5146); 586-orbit
degree3 Handelman LP formulated but not assembled/solved; sparse Gram size
obstruction 5,162,667 invariant vars; no Q<0 or R_full≤0; sample/local only;
corridor unchanged.
