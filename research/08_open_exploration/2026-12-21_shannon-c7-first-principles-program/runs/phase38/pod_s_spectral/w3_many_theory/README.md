# Pod S / W3 Phase 38 — theory of convex combinations of many n9 crystals; can multi-weight mixtures dip?

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-183, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase38/pod_s_spectral/w3_many_theory/` only |
| status | phase-38 complete (theory/assessment); **Phase37 all10 pairs + same-K coset scans show only humps/no dips; no proof excluding multi-component dips; m=θ^-9 constant in P9 (Phase37 draft m-variable formula corrected); candidates for w1/w2/w4** |

## 1. Mixture of m crystals: P9 convexity, common stabilizer, quotient

Each crystal \(p_a\)=uniform on coset \(x_a+H_a^0\), \(H_a^0=K_a^\perp\) (|H|=7^6=117649), lies in P9. For \(p=\sum_{a=1}^m w_a p_a\), \(w_a≥0,\sum w=1\):
\[
P_9=\{p≥0,\sum p=1,Wp=θ^{-9}\mathbf1\},\qquad
\boxed{m=p^TWp=θ^{-9}\text{ constant for all }p∈P_9}
\]
since Wp=θ^-9 1. For any two P9 points p_a,p_b, \(p_a^TWp_b=θ^{-9}\); thus the Phase37 theory draft allowing variable m/c_ab was wrong: **cross c_ab=θ^-9 always**, no energy variation. Target is still quadratic in weights:
\[
\text{target}=\frac{\ln(1/u_1)}{m}\sum_{a,b}w_aw_b\,p_a^T(W\circ A)p_b,
\]
diagonal = endpoint targets; cross \(\tau_{ab}\) can differ from endpoint values. Row kernels:
\[
P(Y=y\mid X=x)=θ^9p_yW_{xy}=\sum_a w_a K_a(x,y),\qquad K_a(x,y)=θ^9p_a(y)W_{xy},
\]
each K_a stochastic for every x (Wp_a=θ^-9 1). p_mix and target are linear/quadratic in w; collision functionals \(C_i(x)\) are nonlinear in the convex combination of kernels. R2=ΣE[−lnC_i]−target, Rphi=ΣE φ(C_i)−target, RJ=−ΣlnE C_i−target, R2=RJ+gaps.

**Common stabilizer / quotient:** let \(H=\cap_a H_a^0\). Since H⊂K_a⊥, K_a⊂H⊥; p_mix is H-periodic. Quotient Q=F7^9/H, |Q|=7^{9−dimH}; each crystal is a union of |H_a|/|H| H-cosets; \(p(y)=q_{\bar y}\) with \(q_{\bar y}=\sum_{a:\bar y∈\bar x_a+H_a}w_a/|H_a|\). Row law at quotient state uses weights summed over offsets d in coset x−y: finite DP on |Q| states. Generic two-crystal H dim4 size2401 →|Q|=7^5=16807 (translation reduced reps97); C0/C4 share first6 base, H dim5 size16807→|Q|=7^4=2401 (reps13). More distinct crystals shrink H (dim≤4), so no fixed small quotient. Support types remain four centered types s1,s2_d1,s2_d2,s3 because each row still has ≤3 next symbols; mixtures/cross terms change probabilities/C_i only.

## 2. Endpoints and Phase37 numerical evidence (read-only; not rerun)

| crystal | R2 | Rphi | RJ | Rfull | D |
|---|---:|---:|---:|---:|---:|
| C0 n9bestR2 | **.006290758767** | .516431574789 | −.020822570100 | .003175784869 |39|
| C1 n9bestRphi | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 |41|
| C2 orbit6 split | .271504684115 | .481310713513 | .186899977988 | .015904210271 |39|
| C3 orbit5 split | .111998319064 | .480685241426 | .060853091129 | .129422322167 |33|
| C4 bestgap | .125286163881 | .483797849567 | .108207721679 | .129422322167 |33|

Phase37 complete distinct-K pair scan (w1): all10 pairs ×11 weights, every interior t has R2/Rphi far above both endpoints; minima at endpoints; global min R2=.006290758767 at C0, Rphi=.429682791149 at C1; no R2/Rphi≤0. Examples: C0+C1 t=.5 R2=.939978156,Rphi=1.256519526; C0+C1 t=.01 R2=.298903974,Rphi=.485687693; t=.99 R2=.037803145,Rphi=.556359856; C0+C4 t=.5 R2=.655403566,Rphi=1.066711651 (smaller hump due shared base/common H size16807). Same-K coset scans: w2 2,825 q evals + w4 5,730 points, no interior lower; C0 best nonvertex sparse R2=.1187; C1 best nonvertex .264010/.437599 > vertex; single-coset perturbations increase. No counterexample; numeric only.

## 3. Can many-crystal mixtures dip when pairs do not?

* **No convexity theorem.** Pair curves are edge tests; a nonconvex function can have an interior minimum at a multi-component direction (negative curvature on a vector supported on ≥3 vertices) invisible on all pair edges. So Phase37 pair humps do **not** prove all many mixtures non-dipping.
* **Mechanism spreading cross mass:** more components/small weights spread p_y over more cosets and make row kernels more uniform (lower C, larger entropy terms/R2/Rphi) → likely larger humps, as same-K uniform q over343 cosets gives R2=6.332,Rphi=6.660. But overlaps can add p_y (concentrate) and target cross terms can vary; no monotone sign.
* **Overlap/common stabilizer:** nearly identical crystals (large H) give smaller humps (C0/C4 max R2 .655) than generic pairs (H size2401, max .94–.97); many crystals clustered near C0 are small perturbations; C0 appears strict local min along all342 same-K coset directions and all four C0-pair directions (w1/w2/w4). No proof for untested multi-weight directions/Hessian.
* **Many small weights vs few:** near a pure vertex weights ~1,ε_i; first derivatives along tested rays increase. Interior KKT requires equal partial derivatives and tangent Hessian PSD; multi-crystal KKT/Hessian not solved. Vertex C0 has tiny R2 margin .00629; C1 robust Rphi .42968; any dip must improve one while not blowing up other.

## 4. Candidate families for w1/w2/w4

1. **C0..C4 many-way:** all triples (10), quads (5), 5-way uniform; random Dirichlet weights; SLSQP/projected gradient over simplex; check R2<.006290758767 or Rphi<.429682791, ≤0.
2. **Fixed-base shears \(s∈F7^2\) (49)** sharing first6 base (C0,C4 are two of them), plus their coset translates; mixtures among49 and with C1/C2/C3; exploit common stabilizer size.
3. Cosets of C0/C1/multiple K; sparse supports2–8; multi-crystal coset shifts; common-stabilizer clusters (large overlap) to reduce hump.
4. Product/sheared n9 crystals with low R2/Rphi; monitor cross target, row support, C_i distributions.
5. Check multi-component second variation at C0/C1; vertices local/global in tested set only.

## 5. Limits / barriers

* No convexity/concavity theorem; pair/same-K humps do not exclude multi-weight dips; Phase37 did not test all multi-weight mixtures.
* Finite-state/KKT barriers (Phase35): four support types fixed but probabilities/moments crystal- and weight-dependent; state/quotient grows as H shrinks; no uniform mass/variance bound; barG/G3 crystal-specific.
* Extreme points of full P9 not classified; crystals may not exhaust them; nonlinear minimizer need not be extreme.
* No all-n proof; all Phase37/38 numerics float64; no finite-only Θ claim; corridor unchanged.

## 6. Files

* `scripts/01_many_theory.py` → `outputs/01_many_theory.json` — m-crystal formulas/m fixed correction, common stabilizer/quotient, Phase37 evidence summary, many-vs-pair mechanisms, candidates, limits.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Theory:** P9 convex; m=θ^-9 constant, cross c_ab=θ^-9; target quadratic with cross terms; row kernels linear in weights; common stabilizer quotient H, |Q|=7^{9−dimH}, no fixed small quotient; support types remain4. **Evidence:** Phase37 all10 pairs and same-K scans show interior humps only, no dip below C0 R2 .006290759/C1 Rphi .429682791; no ≤0. **Open:** many-crystal (triples/quads/five-way/49 shears) optimization could in principle dip; no proof/convexity; all-n/finite-state barriers remain. No finite-only Θ claim.
