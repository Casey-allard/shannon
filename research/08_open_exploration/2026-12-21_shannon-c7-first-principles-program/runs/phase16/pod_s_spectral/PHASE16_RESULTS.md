# Pod S — PHASE 16 RESULTS (task-118, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase16/pod_s_spectral/`. **Status:** Phase-16 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..15 inputs read-only.

**Task:** optimize R_phi (and R2) over `P_n=ker R_n∩Δ` at u1, starting at H n3
and H×H n6; gradients/Hessian/descent/projected optimization/LP mixtures. Any
p with R_phi≤0 refutes sequential bound; else collect certified local/global
evidence.

**Verdict:** **NO p with Rφ≤0 or R2≤0 found; no tested point below H n3
(Rφ=.152490662954, R2=.081251211089) or H×H n6 (Rφ=.304981325907,
R2=.162502422177).** H/H×H remain best known; every known/random vertex,
mixture, local ray, SLSQP start, product/P2/P3/n6-sparse point tested is
positive and above H/H×H. **No proof of global positivity or global
minimality; no counterexample.** H is a boundary vertex with singular φ(C) at
C=1 (φ(1−ε)≈ε|logε|); ordinary Hessian at H does not exist; interior mixture
Hessian strongly indefinite, ruling out naive convexity argument. Known caps
c≤.0508302209845985 (φ), c2≤.0270837370295508 (R2). No finite-only Θ claim.

---

## 1. Definitions / verified base values

u1=1/(2cos(π/7))=.5549581320873712; θ=7/(1+2u1)=3.3176672073940954;
W=I+u1 A(C7); P_n={p∈Δ: W^{⊗n}p=θ^{-n}1}; m_n=θ^{-n}. For p∈P_n,
q(x,y)=p_xp_yW_xy/m; q_i(y_i)=Pr_q(Y_i=y_i | X=x,Y_{<i}=prefix); C_i=Σq_i²;
φ(C)=min Shannon entropy of 7-symbol dist with collision C;
target=nΛ_n ln(1/u1), Λ_n=n^{-1}Σ_i E H(q_i). Rφ=Σ_i Eφ(C_i)−target;
R2=Σ_i E[−ln C_i]−target; Rφ≥R2≥R1; H−L=ΣEH−target≥Rφ.

- **H n3** (uniform on H={x0+2x1+3x2=0}, n=3): EH=.744071682376,
  target=.450037047006, **Rφ=.152490662954**, **R2=.081251211089**,
  H−L=.294034635370; chain residual −1.7e-16 (w5). Per levels: i=0 Eφ=
  .602527710; i=1,2 deterministic C=1,φ=0. Matches Pod E Phase14 w3.
- **H×H n6**: Rφ=.304981325907=2×H, R2=.162502422177=2×H,
  target=.900074094011, EH=1.488143365=2×; additive by q factorization;
  per-level levels0,3 carry all, levels1,2,4,5 C=1. Verified w2 exact sparse
  evaluator (diff≤1e-13).
- Other verified candidates: p1 n1 Rφ=.327956932/R2=.263963026; p2 n2
  .431685351/.311468746; p1³ n3 .983870797/.791889079; p1⊗p2 .759642283/
  .575431772; uniform n3 2.219798673/2.110798232; all match Pod E Phase14.

## 2. n=3 face optimization (w1,w3,w4)

- Face rank125, nullity/dim **218**, p=pH+Bz, p≥0. Exact vectorized Rφ/R2
  with analytic gradients; gradient validated at uniform vs central FD along3
  random directions (~1e-10 rel); boundary H algebraic R2 gradient misses
  one-sided zero-support terms—FD used for boundary.
- **Random LP vertices:** w1 25 vertices Rφ∈[.777173,.888235], R2 min.604210;
  w3 12 vertices Rφ .811632–.914588, R2 .629399–.751601 (different RNG
  sample; all above H). w3 earlier 100-mixture run min Rφ=.73935/R2=.53939.
- **Random convex mixtures:** w1 H+random λ=.05,.2,.5,.8 min Rφ=.316116,
  R2=.171093 (all >H); w3 60 random mixtures min Rφ=.886960,R2=.703348; all
  positive >H.
- **Projected SLSQP from interior starts** (w1): R2 from .99H+.01uniform
  nit6 → R2=.081251211102, Rφ=.152490663083; from .999H+.001uniform nit8 →
  R2=.0812512110875, Rφ=.152490663015; Rφ from .99H+.01uniform nit3 →
  Rφ=.152490662956, R2=.081251211078; p_min ~−1e-13, p_max=1/49. All
  converge back to H up to numerical noise.
- **Local ray slopes at H:** w1 toward uniform slopes Rφ≈+12.66,R2≈+2.56;
  toward each of 25 random LP vertices all positive, min Rφ slope **+7.976757**,
  min R2 **+1.785427**. w3 H→12 random vertices all above H, min initial
  slopes **dRφ/dt≥8.88687, dR2/dt≥1.99741** at t=1e-4. w4 along
  p_t=(1−t)H+t·uniform: t=.001 Rφ=.160325/R2=.083812; t=.01
  .211106/.106894; t=1 2.219799/2.110798; one-sided slopes ~9.808/2.561.
  Coset-translate lines (w3): endpoints equal H by symmetry, interior barrier
  .2–.98; no dip below H. **No feasible decreasing direction found.**
- **Boundary/Hessian obstruction (w4):** H is boundary vertex; feasible
  tangent cone {z∈kerW: z_x≥0 for x∉H}; no nonzero tangent supported only on
  H. At H levels i=1,2 have C=1 and φ(C) is not C² at1
  (φ(1−ε)≈ε|logε|, derivative diverges). **Ordinary Hessian at H does not
  exist**; high curvature is singular.
- **Interior-mixture Hessian (w4, NOT at H):** at pδ=.99H+.01uniform
  (Rφ=.211105846,R2=.106893914, both above H), central-difference Hessian on
  full218-dim tangent space via25 H-translation symmetry blocks (3897 evals,
  h=2e-4): Rφ all218 eigenvalues negative, range [−54638.9,−3261.34]; R2
  217 negative, one positive +98.61, range [−54619.8,98.61]. Strong
  nonconvexity; **not a counterexample, not Hessian at H**; rules out naive
  positive-Hessian/convexity proof. Needs stratified tangent-cone analysis at
  deterministic boundaries or global inequality.

## 3. n=6 / H×H and structured families (w2,w3,w4,w5)

- Product submanifold p⊗q, p,q∈P3: Rφ(p⊗q)=Rφ(p)+Rφ(q), R2 additive.
  Best found p=q=H → H×H (above). No lower product.
- P3: 80 random LP vertices min Rφ=.79845,R2=.62288; 134 convex mixtures min
  Rφ=.43222,R2=.26762 — all >H. All8 allowed P3 hyperplane directions equal
  H exactly (.15249066/.08125121); mixtures of8 much higher (uniform mix
  Rφ=1.67957; best random mix Rφ=1.17779,R2=.99267).
- P2: 120 random LP vertices best Rφ=.47951 (c=.23976>H c=.05083), best
  R2=.367963; w3 n2 p2 Rφ=.431685,R2=.311469, random vertices Rφ≥.505886,
  all lines from p2 stay above p2. Product partitions involving P2 worse
  per-coordinate than H.
- Tensor-factor directions v⊗H (w3): Rφ(v)+Rφ(H)≥.964123>2H; no lower.
- **Exact sparse n6 sequential evaluator** implemented (w2 `sparse6_lib.py`;
  enumerates each x's ≤729 W-neighbors; ~10s for H×H support2401), validated
  H×H Rφ=.304981325907666,R2=.162502422177325 within1e-13. **Non-product n6
  mixture sweep not completed before wrap; no negative/lower candidate.**
- w5 audit: H, H×H additive, p1,p2,uniform verified; local convex mixes all
  increase; raw zero-mode d at H invalid (nonzero outside support→negative);
  no counterexample.

## 4. Status / gaps

**Tested positive, no counterexample:** H n3 and all random vertices/mixtures/
local rays/SLSQP starts; H×H n6 and all P2/P3/product/hyperplane tests; known
Pod E candidates. **No p with Rφ≤0 or R2≤0.**

**Not proved:** global positivity/global minimality of H over P3 or H×H over
P6; uniform lower bound Rφ≥c n or R2≥c n or Λ_n≥Λ0; no all-n result. **Not
tested:** non-product n6 mixtures far from H×H; full global optimization on
dim102024 P6; Hessian at H (singular/nonexistent); far-start global SLSQP
on P3 (only interior local starts around H). No finite-only Θ(C7) claim;
corridor unchanged.

## 5. Files

`PHASE16_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n3_optim/`, `w2_n6_optim/`,
`w3_mixtures_global/`, `w4_theory_deriv/`, `w5_phase16_audit/`.
