# Pod S — Phase 16 LEDGER (task-118, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, NEGATIVE, OPEN. All writes under
`runs/phase16/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AC1 | Definitions/base values | VERIFIED (w1,w3,w4,w5) | u1=.5549581320873712,θ=3.3176672073940954. H n3 EH=.744071682376,target .450037047006,Rφ=.152490662954,R2=.081251211089,H−L=.294034635370, chain residual−1.7e-16; levels i0 Eφ=.602527710,i1,2 C=1. H×H Rφ=.304981325907,R2=.162502422177=2×,target .900074094011; levels0,3 carry all. p1 .327956932/.263963026,p2 .431685351/.311468746,p1³ .983870797/.791889079,p1⊗p2 .759642283/.575431772,uniform 2.219798673/2.110798232; match Pod E Phase14. |
| AC2 | P3 face/gradient | VERIFIED (w1) | rank125,dim218,p=pH+Bz,p≥0; exact vectorized Rφ/R2 analytic gradients validated at uniform vs central FD random dirs ~1e-10 rel; boundary H algebraic R2 gradient misses one-sided zero-support terms, FD used. |
| AC3 | n3 random vertices/mixtures | VERIFIED NEGATIVE (w1,w3) | w1 25 vertices Rφ .777173–.888235,R2 min.604210; w3 12 Rφ .811632–.914588,R2 .629399–.751601; w3 100-mixture min .73935/.53939; 60 mixtures min .886960/.703348; w1 H+random min Rφ .316116,R2 .171093. All positive >H. |
| AC4 | SLSQP/local rays | VERIFIED local min sampled | w1 SLSQP from interior starts converge H: R2 .081251211102/.0812512110875 etc,Rφ .152490662956/.152490663083; p_min~−1e-13,p_max1/49. Slopes toward uniform +12.66/+2.56; toward25 random vertices min Rφ+7.976757,R2+1.785427; w3 H→12 vertices min ≥8.88687/1.99741; w4 p_t slopes~9.808/2.561, t=.001 .160325/.083812,t=.01 .211106/.106894,t=1 2.219799/2.110798. Coset lines endpoints H, interior barrier .2–.98. No decreasing direction found. |
| AC5 | Boundary singularity/Hessian | VERIFIED (w4) | H boundary vertex; feasible tangent cone {z∈kerW:z_x≥0 x∉H}; φ not C² at C=1 (φ(1−ε)≈ε|logε|, derivative diverges) ⇒ ordinary Hessian at H does not exist. Interior pδ=.99H+.01uniform Rφ=.211105846,R2=.106893914 >H; central-diff Hessian full218 tangent via25 blocks,3897 evals,h2e-4: Rφ all218 negative [−54638.9,−3261.34]; R2 217 negative one positive +98.61 [−54619.8,98.61]. Strong nonconvexity; not counterexample, not Hessian at H; rules out naive positive-Hessian/convexity proof. |
| AC6 | n6 H×H/product/P3/P2 | VERIFIED NEGATIVE (w2,w3,w5) | H×H additive .304981325907/.162502422177; product p⊗q best p=q=H; P3 80 vertices min .79845/.62288;134 mixtures .43222/.26762; all8 hyperplane dirs equal H; mixtures uniform1.67957/best random1.17779/.99267; P2 120 best Rφ=.47951(c=.23976),best R2=.367963; w3 n2 p2 .431685/.311469, random Rφ≥.505886 lines above; tensor v⊗H Rφ≥.964123>2H. Exact sparse n6 evaluator validated H×H within1e-13; non-product n6 mixture sweep NOT completed. |
| AC7 | No counterexample | VERIFIED on tested points | No p with Rφ≤0 or R2≤0; no tested point below H n3 or H×H n6; all positive. Sequential bound unrefuted. |
| AC8 | Global positivity/minimality | OPEN | No proof global over P3/P6; no uniform lower bound Rφ≥c n,R2≥c n,Λ_n≥Λ0; no all-n proof. Known caps c≤.0508302209845985,c2≤.0270837370295508. |
| AC9 | Hessian at H/global convexity | OPEN/IMPOSSIBLE naive | Ordinary Hessian doesn't exist (singular boundary); interior Hessian strongly indefinite; need stratified tangent-cone or global inequality. |
| AC10 | Untested | NOT DONE | non-product n6 mixtures away from H×H; full global P6 dim102024; far-start global P3; n≥7. |
| AC11 | w5 audit | PASS | verify_phase16_audit.json pass true, discrepancies empty: base values/additivity/local perturbations; raw zero-mode d at H invalid flagged; no counterexample. |
| AC12 | No Θ claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; if uniform positive Rφ bound then weak TRMI with β=c/lnθ and conditional Θ(C7)<θ, but no all-n proof; no finite-only Θ claim. |

## One-line Phase-16 outcome
No p with Rφ≤0/R2≤0 found; H n3 Rφ=.152490662954,R2=.081251211089 best,
H×H n6=.304981325907/.162502422177; all random vertices/mixtures/SLSQP/local
rays positive above H; H local min sampled but singular boundary (φ not C² at
C=1), ordinary Hessian nonexistent; interior Hessian strongly indefinite;
non-product n6/global P6 untested; global positivity/minimality OPEN, no
finite-only Θ claim, corridor unchanged.
