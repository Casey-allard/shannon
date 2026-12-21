# Pod S — PHASE 20 RESULTS (task-130, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase20/pod_s_spectral/`. **Status:** Phase-20 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..19 inputs read-only.

**Task:** build an actual symmetry-reduced SOS/Handelman certificate for
Q_{C0*}≥0 on P3 (p=pH+Bz,p≥0); try sparse truncated Gram/constraints, exact
rational reconstruction or rigorous dual gap; if no certificate, get explicit
separating direction/counterexample.

**Verdict:** **NO actual SOS/Handelman certificate, no rigorous dual gap, and
no explicit separating direction/counterexample Q_{C0*}<0 found.** Honest
null certificate result with exact formulations/size obstructions and strong
local/sample evidence: normalized `Q_{C0*}=1−lnC0*−C_full/C0*−target` has
minimum **+.002224761133** at H and p_outer (tie) with C0*=.404881769889
(w4's C0*=.404881748688 gives H .002224737484, p_outer .002224811201);
H×H .1505917–.1505917; uniform3 .856718; known points all positive. **H is
first-order optimal on P3 in every feasible tangent direction**: analytic
gradient tangent LP min ∇Q(H)·d=**+2.5146266578>0** (HiGHS optimal, residual
7e-13); along minimizing direction Q increases from .002224761 to .117007
(t=.05). Random P3 vertices/mixtures/coset lines and p_t n6 ray positive at
C0*; no Q<0 found. No SLSQP/multistart full Hessian at C0* run by w3 (w1
SLSQP from .99H+.01uniform returns H status4 boundary; random starts and 30
random vertices above); no interval B&B global bound. Phase19 w1's "no fixed
C0 works globally" was based on C_H and arbitrary midpoint; **corrected**:
C0* makes all five known benchmarks positive (H min, p_outer nearly active).
No finite-only Θ claim.

---

## 1. Normalized Q_{C0*} values / corrections (w1,w3,w4,w5,lead)

Correct Q (Phase19): `Q_{C0}(p)=m²(1−lnC0)−(1/C0)Σp_xp_y²W_xy²−m ln(1/u1)Σp_xp_yW_xy a`;
normalized **Q_{C0}/m² = 1−lnC0−C_full/C0−target**, where
C_full=m^-2Σp_xp_y²W², target=E_q[a]ln(1/u1)=(ln(1/u1)/m)Σp_xp_yW a.
C0 options: w3 C0*=.4048817698891116; w4 C0*=.40488174868787347.

At w3 C0*: H **.002224761133**; p_outer **.002224761133** (tie); H×H
.150591718695; uniform3 .856718363490; p1 .013350214758; p2 .161684483225;
p1³ .607570691353; p1⊗p2 .463269210799. At w4 C0*: H **.002224737484**
(min), p_outer .002224811201, H×H .150591726362, uniform3 .856718409642,
p1 .013350175353, p2 .161684456327, p1³ .607570697476, p1⊗p2 .463269206900,
uniform6 .039891620638. At C0=C_H=.587847: H .081251211089, H×H .043366981304,
uniform3 .520614818150, p1 .186077782381, p2 .260026417386,
p1³ .509531969314, p1⊗p2 .424835330739, **p_outer −.357164874894**
(C0-choice failure; R_full=2.18475>0). At C0=1: H −.03788423, H×H −.2456384,
p_outer −.87615665. C0* is known-benchmark maximin, not proven global.

w1 correction: earlier Phase19 claim "no fixed C0 works globally" was based
only on C_H and arbitrary Cstar=.654249; wrong for known points. w4's
optimized C0* makes all five known benchmarks positive (H min, p_outer
nearly active). Tangent cubic route not obstructed by known points.

Lead p_t=(1−t)H×H+t p_outer n6 L at C0*=w3 .40488175 (from Phase18 stored
C_full,target): t=.001 .1506874, .01 .1514915, .1 .1542393, .5 .0884482,
1 p_outer .002224808; H×H .150591726. All positive; min at p_outer endpoint.

## 2. Local/first-order and P3 search (w1,w3,w4)

- **w3 H tangent LP:** analytic cubic gradient at H; feasible tangent cone
  `{d∈kerA: d_i≥0 for i outside supp(H)}`, normalized sum outside=1 (sum
  inside? tangent directions preserve face/simplex). LP min ∇Q(H)·d =
  **+2.514626657775>0** (HiGHS optimal; max|Ad|=7.3e-13). H is first-order
  optimal in every feasible P3 tangent direction; no first-order descent.
  Along minimizer direction d_H (saved `d_H.npy`; feasible residual≤3.6e-14):
  t=1e-4 Q=.00247618,R_full=.08138961; .001 .00473492/.08263568; .003
  .00972845/.08540803; .01 .02692572/.09514436; .02 .05074341/.10912875;
  .03 .07368885/.12317768; .05 .11700703/.15135701 — all increase.
- **w4 H→uniform:** L_C0* rises: t=1e-5 .00224629, 1e-4 .00244026, .001
  .00437839, .01 .02360440, .1 .200738, 1 .856718; positive local slope;
  no nearby negative direction found. p_outer isolated nonproduct margin
  positive by construction.
- **w1 SLSQP at C0*:** from uniform .8567184096; from .99H+.01uniform
  .002224737469 at H (status4 numerical boundary); random starts
  .23220255,.24845841,.27072820; 30 random vertices L∈[.4456905733,
  .5542702565]; one infeasible/diverged ignored. No valid P3 negative.
- **w2 39 P3 candidates at C0*=.40488175:** all positive; min L=H
  .00222473893476; uniform .856718406810; p1³ .607570697100. No negative
  candidate/separating direction.
- **w3 sample coverage:** Phase19 15 random LP vertices min .332495 at C_H
  (intervals contain C0*), 60 mixtures min .369073, 7 coset lines min H;
  all positive at C0*. No SLSQP/multistart/full Hessian at C0*, no interval
  B&B, no explicit separating direction. n6 nonproduct C_full for mixtures/
  p_t recomputed only lead from Phase18 stored values (positive above).

## 3. SOS/Handelman formulation and size obstruction (w1,w2,w4)

- **w1 prospective symmetry-reduced Handelman LP (not assembled/solved):**
  p=pH+Bz, z∈R218; g_i=p_i=pH_i+(Bz)_i≥0 (343 linear inequalities);
  degree-3 Handelman ansatz `Q_{C0*}(z)=Σ_{|α|≤3} c_α g(z)^α`, c_α≥0.
  Group G=F7³⋊(sign flips×S3), order16464. Burnside orbit counts of
  monomials in p/g: degree0..3 = [1,1,20,564], cumulative **586 nonnegative
  orbit variables** vs ~6.8M nonsymmetric. **Not done:** expanding 586 orbit
  sums in invariant z basis and matching Q; no LP/SDP solver run; no
  objective/status/gap; no dual/separation. Remaining task: assemble the
  586-var Handelman LP or w2 sparse Gram SDP; if infeasible extract dual/
  separation, if feasible verify exact coefficient identity and PSD/rational.
- **w2 sparse Gram/SDP size obstruction (not run):** P3 343 p variables,
  affine dim218, rank125 equalities,343 inequalities. Q cubic; homogenize
  by Σp=1→quartic; degree-2 monomials in343 vars **59,340**; dense Gram
  symmetric entries **1,760,647,470** impractical. Translation F7³
  invariance: 174 monomial orbits; monomial space=1 trivial+173 regular
  copies ⇒ invariant Gram 342 blocks size173+one block174 = total
  **5,162,667 invariant quadratic variables**; coordinate hyperoctahedral
  further block reduction not built; no sparse SDP run. Handelman
  degree-3 LP monomials C(346,3)=**6,843,880** not attempted; positivity
  multipliers p_i≥0 not built. Primal/dual objective=None, gap=None, no
  PSD/rational certificate, no infeasibility proof.
- **w4 symmetry counts:** G=F7³⋊(C2³⋊S3) order16464; Burnside cycle index
  13 cycle types. Ambient monomial orbits: d0=1,d1=1,d2=20,d3=564,d4=38,276,
  d5=2,501,992,d6=143,834,916; cumulative≤4=38,862. These are ambient
  counts before affine ideal reduction (smaller, not computed). Symmetry
  alone insufficient; no explicit invariant SOS/Handelman SDP built. Narrow
  H/p_outer margins force near-tight certificate; need affine ideal/face/
  KKT reduction.
- **w5 audit:** pass true, discrepancies empty with SOS/p_t gaps flagged.
  No w1/w2 certificate outputs existed at audit time (only w1 scripts);
  no PSD/rational reconstruction to verify. No Phase20 counterexample from
  w3/w4 at audit time; later w3 found none. Known values verified.

## 4. Status / gaps

**Established/verified:** no SOS/Handelman certificate built; no rigorous
dual gap; no separating direction/counterexample Q<0; H first-order local
minimum over P3 tangent cone (min derivative +2.5146); Q_{C0*}>0 at all
known benchmarks (min +.00222476 H/p_outer tie), 30 random vertices,
39 candidates, mixtures, coset lines, p_t ray; no R_full≤0 or below-H point;
C0* correction (known points all pass).
**Open:** actual certificate (586-var Handelman LP or sparse Gram SDP
unassembled/unsolved); rigorous dual/B&B global lower bound; full second-
order/global P3 optimization at C0*; n6 nonproduct C_full mixtures; all-n
proof; no finite-only Θ claim. Corridor unchanged.

## 5. Files

`PHASE20_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_sos_handelman/`,
`w2_sparse_gram/`, `w3_counterexample/`, `w4_symmetry_theory/`,
`w5_phase20_audit/`.
