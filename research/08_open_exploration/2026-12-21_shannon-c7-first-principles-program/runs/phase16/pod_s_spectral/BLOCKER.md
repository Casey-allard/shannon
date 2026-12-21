# Pod S — Phase 16 BLOCKER (task-118, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: optimize Rφ and R2 over P_n=kerR_n∩Δ at u1 starting H
n3, H×H n6; any p with Rφ≤0 refutes sequential bound; else local/global
evidence. No finite-only Θ claim.

## VERIFIED in Phase 16

1. Base values (w5 audit, w1,w3,w4 agree): u1=.5549581320873712,
   θ=3.3176672073940954. H n3 uniform on H={x0+2x1+3x2=0}: EH=.744071682376,
   target nΛln(1/u1)=.450037047006, **Rφ=.152490662954, R2=.081251211089**,
   H−L=.294034635370; chain residual−1.7e-16. Per-level i=0 Eφ=.602527710;
   i=1,2 deterministic C=1,φ=0. H×H n6: **Rφ=.304981325907, R2=.162502422177**
   =2×H additive; target=.900074094011; levels0,3 carry all, others C=1.
   p1 n1 .327956932/.263963026; p2 n2 .431685351/.311468746; p1³ .983870797/
   .791889079; p1⊗p2 .759642283/.575431772; uniform n3 2.219798673/2.110798232.
   All match Pod E Phase14.
2. P3 face dim218 (rank125), p=pH+Bz, p≥0; exact vectorized Rφ/R2 with
   analytic gradients validated at uniform (FD ~1e-10 rel); boundary H
   algebraic R2 gradient misses one-sided zero-support terms, FD used.
3. Random P3 vertices: w1 25 Rφ .777173–.888235,R2 min.604210; w3 12 Rφ
   .811632–.914588,R2 .629399–.751601; earlier w3 100-mixture min .73935/
   .53939; w3 60 random mixtures min Rφ=.886960,R2=.703348. All positive >H.
   w1 H+random mixtures λ=.05,.2,.5,.8 min Rφ=.316116,R2=.171093 >H.
4. SLSQP interior starts (w1): R2 .99H+.01unif→nit6 R2=.081251211102,
   Rφ=.152490663083; .999/.001→nit8 R2=.0812512110875,Rφ=.152490663015;
   Rφ start→nit3 Rφ=.152490662956,R2=.081251211078; p_min~−1e-13,p_max1/49.
   All converge back to H. Local slopes: toward uniform Rφ≈+12.66,R2≈+2.56;
   toward25 random vertices all positive min Rφ+7.976757,R2+1.785427; w3
   H→12 vertices min slopes dRφ/dt≥8.88687,dR2/dt≥1.99741; w4 p_t=(1−t)H+t
   uniform t=.001 .160325/.083812; t=.01 .211106/.106894; t=1 2.219799/
   2.110798, slopes~9.808/2.561. Coset lines endpoints H, interior barriers
   .2–.98, no dip. H local min along all sampled feasible directions.
5. Boundary obstruction (w4): H boundary vertex, tangent cone {z∈kerW:
   z_x≥0 x∉H}; no nonzero tangent supported only H. At H levels1,2 C=1 and
   φ not C² at1 (φ(1−ε)≈ε|logε|, derivative diverges). Ordinary Hessian at H
   does NOT exist. Interior pδ=.99H+.01uniform Rφ=.211105846,R2=.106893914
   (above H); central-diff Hessian on full218-dim tangent (25 translation
   blocks,3897 evals,h2e-4): Rφ all218 eigenvalues negative range[−54638.9,
   −3261.34]; R2 217 negative one positive +98.61 range[−54619.8,98.61].
   Strong nonconvexity/boundary-singular curvature; NOT counterexample, NOT
   Hessian at H; rules out naive positive-Hessian/convexity proof.
6. n6: product p⊗q Rφ/R2 additive; best p=q=H. P3 80 random vertices min
   Rφ=.79845,R2=.62288;134 mixtures min .43222/.26762; all8 hyperplane dirs
   equal H; mixtures uniform1.67957/best random1.17779/.99267; P2 120
   vertices best Rφ=.47951(c=.23976),best R2=.367963; w3 n2 p2 .431685/
   .311469, random vertices Rφ≥.505886, lines from p2 above p2. Tensor v⊗H
   Rφ(v)+Rφ(H)≥.964123>2H. Exact sparse n6 evaluator validated H×H
   .304981325907666/.162502422177325 within1e-13 (~10s support2401).
   Non-product n6 mixture sweep not completed.
7. w5 audit pass true, discrepancies empty: values/chain/additivity verified;
   local perturbations increase; raw zero-mode d at H invalid (negative
   outside support); no counterexample.

## REMAINING BLOCKERS

### B1. No p with Rφ≤0/R2≤0 found; no value below H/H×H
Every tested point positive: H min Rφ .15249066/R2 .08125121; H×H 2×.
Random vertices/mixtures far above; local rays/slopes positive; SLSQP returns
H. No counterexample; sequential bound remains unrefuted.

### B2. Global positivity/minimality unproved
H is local min along sampled directions; no proof global over P3; no full
global optimization dim218. H×H best in product/P2/P3/hyperplane tests; no
proof global over P6 dim102024. No uniform lower bound Rφ≥c n, R2≥c n, or
Λ_n≥Λ0; no all-n proof. Known caps c≤.0508302209845985, c2≤.0270837370295508.

### B3. Hessian/singularity
Ordinary Hessian at H doesn't exist because φ(C) not C² at C=1; boundary
tangent cone stratified. Interior-mixture Hessian indefinite negative (not
relevant to H); naive convexity/positive-curvature proof impossible. Need
stratified tangent-cone analysis or global inequality.

### B4. Untested regions
Non-product n6 mixtures away from H×H (only H×H/product/P2/P3/hyperplane/
sparse evaluator; no sweep); full P6 optimization; far-start global P3
optimization; higher n (7,8,...). No finite-only Θ claim; no sequential bound
proof.

### B5. Sequential bound status
No p with Rφ≤0 found; no proof Rφ≥c n>0. Rφ≤H−L exact; if uniform positive
c, weak TRMI with β=c/lnθ and conditional Θ(C7)<θ; all open/unproved.
Corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward

> **Rφ/R2 remain positive on all explored P3/P6 points (best H .15249/.08125,
> H×H .30498/.16250), no counterexample; H local min along sampled rays and
> SLSQP/SLSQP returns H. No global proof; H is singular boundary (φ not C²
> at C=1), interior Hessian indefinite; non-product n6 and global P6 still
> unexplored. Need global inequality or certified counterexample.**
