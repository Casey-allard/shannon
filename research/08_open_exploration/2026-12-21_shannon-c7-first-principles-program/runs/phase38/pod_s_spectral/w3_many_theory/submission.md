# W3 Phase-38 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-183, tree-6be26c8968d658d3). **Scope:** only `runs/phase38/pod_s_spectral/w3_many_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used. Theory/assessment; Phase37 numerics read-only, not rerun.

## 1. m-crystal mixture formulas / correction

P9={p≥0,sum1,Wp=θ^-9 1} convex. Each crystal p_a uniform affine coset x_a+K_a⊥ (|H|7^6=117649)∈P9; p=Σw_a p_a∈P9. **For every P9 point m=p^TWp=θ^-9 constant** (Wp=θ^-9 1), and for any P9 p_a,p_b cross p_a^TWp_b=θ^-9. Thus Phase37 theory-draft variable-m/c_ab formulation was wrong: **c_ab=θ^-9 always**, m fixed.

Target=(ln(1/u1)/m)Σ_{a,b}w_aw_b p_a^T(W∘A)p_b; diagonal=endpoint targets, cross τ_ab can vary; target quadratic in w. Row kernel P(Y=y|X=x)=θ^9 p_yW_xy=Σw_a K_a(x,y), K_a(x,y)=θ^9p_a(y)W_xy stochastic for every x. p_mix,target linear/quadratic in w; collision C_i functionals nonlinear in convex combination.

**Common stabilizer/quotient:** H=∩H_a^0; K_a⊂H⊥; p_mix H-periodic; Q=F7^9/H, |Q|=7^{9−dimH}; q_{\bar y}=Σ_{a:\bar y∈\bar x_a+H_a}w_a/|H_a|; row DP over quotient. Generic pair H dim4 size2401→|Q|=16807 (reps97); C0/C4 share first6 base, H dim5 size16807→|Q|=2401 (reps13). More distinct crystals shrink H, no fixed small quotient. Support types remain four centered types s1,s2_d1,s2_d2,s3; only probabilities/C_i change.

## 2. Endpoints / Phase37 evidence

| crystal | R2 | Rphi | RJ | Rfull | D |
|---|---:|---:|---:|---:|---:|
| C0 | **.006290758767** | .516431574789 | −.020822570100 | .003175784869 |39|
| C1 | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 |41|
| C2 | .271504684115 | .481310713513 | .186899977988 | .015904210271 |39|
| C3 | .111998319064 | .480685241426 | .060853091129 | .129422322167 |33|
| C4 | .125286163881 | .483797849567 | .108207721679 | .129422322167 |33|

Phase37 w1 all10 pairs×11 weights: every interior t far above both endpoints; minima at vertices; global min R2 .006290758767 C0, Rphi .429682791149 C1; no ≤0. Examples: C0+C1 t=.5 R2=.939978156,Rphi1.256519526; t=.01 .298903974/.485687693; t=.99 .037803145/.556359856; C0+C4 t=.5 .655403566/1.066711651 (smaller hump, shared base H size16807). Same-K scans w2 2,825 q + w4 5,730 points: no interior lower; best nonvertex C0 sparse R2 .1187; C1 .264010/.437599 > vertex; single-coset perturbations increase. Numeric only.

## 3. Can many-crystal mixtures dip when pairs do not?

- **No convexity theorem.** Pair curves are edge tests; nonconvex function can have multi-component interior minimum invisible on all pair edges. Phase37 pair humps do NOT prove all many-weight mixtures non-dipping.
- **Spreading cross mass:** more components/small weights spread p_y and make kernels more uniform (lower C, larger entropy terms) → likely larger humps (uniform same-K q over343 cosets gives R2=6.332,Rphi=6.660); overlaps can instead add p_y/concentrate and target cross terms vary; no monotone sign.
- **Overlap/common stabilizer:** nearly identical crystals (large H) give smaller humps (C0/C4 max .655 vs generic .94–.97); many clustered near C0 are small perturbations. C0 appears strict local min along all342 same-K coset directions and all four C0-pair directions; no proof for untested multi-weight/Hessian.
- **Many small vs few:** near vertex first derivatives tested increase. Interior KKT requires equal partials and tangent Hessian PSD; multi-crystal KKT not solved. C0 R2 margin tiny .00629; C1 Rphi robust .42968; dip must improve one without blowing other.

## 4. Candidate families for w1/w2/w4

1. All C0..C4 triples(10), quads(5), 5-way uniform, random Dirichlet, SLSQP/projected gradient; compare R2<.006290759 or Rphi<.429682791, ≤0.
2. Fixed-base shears s∈F7² (49) sharing first6 base (C0,C4 two), cosets; mixtures among49 and with C1/C2/C3.
3. Cosets of C0/C1/multiple K; sparse supports2–8; multi-crystal coset shifts; common-stabilizer clusters.
4. Product/sheared low-R2/Rphi n9; monitor cross target,row support,C_i.
5. Multi-component second variation at C0/C1; vertices local/global only in tested set.

## 5. Limits

No convexity/concavity theorem; pair/same-K humps do not exclude multi-weight dips (not all tested). Finite-state/KKT barriers Phase35: four support types fixed but probabilities/moments weight-dependent; quotient grows as H shrinks; no uniform bound; barG/G3 crystal-specific. Full P9 extreme points unclassified; nonlinear minimizer need not be extreme. No all-n proof; Phase37/38 numeric float64; no finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.

## Files

- `scripts/01_many_theory.py` → `outputs/01_many_theory.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Theory:** P9 convex; m=θ^-9 constant, c_ab=θ^-9 (Phase37 correction); target quadratic cross; kernels linear in w; common H quotient |Q|=7^{9−dimH}; support types4. **Evidence:** Phase37 all10 pairs + same-K scans show humps only; no dip below C0 R2 .006290759/C1 Rphi .429682791; no ≤0. **Open:** many-crystal/49-shear optimization could in principle dip; no proof; all-n/finite-state barriers. No finite-only Θ claim.
