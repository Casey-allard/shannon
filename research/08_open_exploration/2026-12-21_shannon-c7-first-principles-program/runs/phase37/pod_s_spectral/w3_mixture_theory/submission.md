# W3 Phase-37 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-180, tree-6be26c8968d658d3). **Scope:** only `runs/phase37/pod_s_spectral/w3_mixture_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. P9 convexity and mixture formulas

P9={p≥0,sum1,Wp=θ^-9 1} convex. Uniform coset crystals p_a on H_a=x_a+K_a⊥ (hitting, |H|=7^6=117649) lie in P9; any p=Σw_a p_a remains P9.

\[
m=p^TWp=\theta^{-9}\sum w_a^2+2\sum_{a<b}w_aw_b c_{ab},\quad c_{ab}=\frac{1}{7^{12}}\sum_{x∈H_a,y∈H_b}W_{x-y}\ge0,
\]
target=(ln(1/u1)/m)p^T(W∘A)p, K_x(y)=p_yW_xy/m, C_i(x)=Σ p_i(sym|x)². For x∈H_a, y may lie in any H_b with W_xy>0: cross transitions across crystals; rows become mixtures; still next symbols⊆{x_i−1,x_i,x_i+1}, support≤3, same four centered support types s1,s2_d1,s2_d2,s3 (Phase35). Mixtures/cross terms change probabilities/C_i, not type set. R2=ΣE[−lnC_i]−target; Rphi=ΣEφ(C_i)−target; RJ=−ΣlnE C_i−target; R2=RJ+gaps.

## 2. Endpoints / linear reference

| crystal | R2 | Rphi | RJ | Rfull | D |
|---|---:|---:|---:|---:|---:|
| C0 n9bestR2 | **.006290758767** | .516431574789 | −.020822570100 | .003175784869 |39|
| C1 n9bestRphi | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 |41|
| C2 orbit6 split | .271504684115 | .481310713513 | .186899977988 | .015904210271 |39|
| C3 orbit5 split | .111998319064 | .480685241426 | .060853091129 | .129422322167 |33|

C0/C1 w=.5 linear interpolation R2=.133871123209,Rphi=.473057182969 (reference only; actual mixture may differ). **No distinct-K mixture numerically evaluated here.**

## 3. Convexity/concavity

No convexity/concavity theorem for w↦R2 or Rphi. m,target rational via c_ab; rows rational; R2/Rphi logs/φ of sums of squares. If cross W small, mixture approaches weighted averages of endpoint metrics; if large, mixed rows can smooth (lower C) or concentrate (higher C); interior may lie either side in principle.

**Same-K evidence (Phase31 Pod E):** all343 vertices tied R2=.006290758767,Rphi=.516431574789; pairwise g=(1,0,0),t=.5 gives **R2=.954975817,Rphi=1.361423108** far above vertices; all342 pairwise minima at vertices (19,494 evals); dense simplex samples above; uniform q R2=6.332394697,Rphi=6.659396020. Empirical interior-above on fixed-K quotient, not theorem and not distinct K; interior dips elsewhere not excluded.

R2≤Rphi; R2≤0 requires Rphi≤0. C0 tiny R2 margin .00629 but Rphi .51643; C1 lower Rphi .42968 but R2 .26145.

## 4. KKT / extreme points

P9 high-dimensional polytope (N=7^9,rankW=5^9). Crystals are vertices of fixed-K quotient simplex {p_q:Fourier⊂K}; they need not exhaust full P9 extreme points; global nonlinear R2/Rphi minimizer need not be extreme. KKT active zeros + face stationarity needed; no finite classification. C0/C1 mixtures are interior P9 directions; Wp=θ^-9 1 preserved convexly.

## 5. Candidate mixtures for w1/w2/w4

1. **C0+C1**: low-R2 C0 with lowest-Rphi C1; test w∈{.01,.05,.1,.25,.5,.75,.9}; cross c01,m,target; target Rphi<.4296828 or R2<.006290759.
2. **C0+C3** (orbit5 split .1120/.4807), **C0+C2**; C1+C3/C2; multi-crystal 2–4 simplex weights; SLSQP.
3. Same-K/affine translates varying cross c_ab; coordinate permutations/order.
4. Product/sheared low-R2/Rphi n9 crystals; monitor cross support overlap.
5. Monitor R2/Rphi/RJ/target/m, conditional C_i types, barG/G3 mixtures; R2≤0/Rphi≤0; no finite-state/KKT uniform shortcut (Phase35).

## 6. Obstructions / status

No analytic obstruction to interior dips for distinct K; no convexity theorem. Cross terms can be nonzero; H_a/H_b overlap or largely disjoint changes cross magnitude. Support-type abstraction loses probabilities/moments; barG/G3 crystal-specific; KKT strata exponential; no uniform all-n bound. **This task is theory/candidates only; no actual distinct-K mixture values, no negative, no proof.** w1/w2/w4 must evaluate. No finite-only Θ claim; corridor unchanged.

## Files

- `scripts/01_mixture_theory.py` → `outputs/01_mixture_theory.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Theory:** P9 convex; mixture formulas incl. cross m,target,row laws; support types unchanged; no convexity/concavity theorem. **Evidence:** same-K quotient interior above vertices (midpoint R2 .955,Rphi1.361); C0/C1 weighted reference .133871/.473057; C0 low margin .00629 vs C1 lower Rphi .429683. **Open:** distinct-K mixture scans by w1/w2/w4; possible interior dip/R2≤0; KKT/extreme point classification; all-n proof. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
