# Pod S / W3 Phase 37 — theory of P9 mixtures of distinct hitting crystals/cosets

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-180, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase37/pod_s_spectral/w3_mixture_theory/` only |
| status | phase-37 complete (theory/formulas/candidates); **no distinct-K mixture numerically evaluated here; no concavity theorem; same-K evidence interior above vertices; R2/Rphi positivity open for distinct-K mixtures** |

## 1. Convexity of P9 and mixture formulas

\(P_9=\{p≥0,\sum p=1,Wp=θ^{-9}\mathbf1\}\) is convex. Every crystal \(p_a\) uniform on an affine coset \(H_a=x_a+K_a^\perp\) (hitting K_a; |H_a|=7^6=117649) lies in P9 by Fourier (support K_a⊂A9; Wp=θ^-9 1); any convex combination \(p=\sum_a w_a p_a\) stays in P9 (energy m=p^TWp may include cross terms).

For coset crystals:
\[
m=p^TWp=\theta^{-9}\sum_a w_a^2+2\sum_{a<b}w_aw_b c_{ab},\qquad
c_{ab}=p_a^TWp_b=\frac{1}{7^{12}}\sum_{x\in H_a,y\in H_b}W_{x-y}\ge0,
\]
\[
\text{target}=\frac{\ln(1/u_1)}{m}\,p^T(W\circ A)p,\quad
K_x(y)=\frac{p_yW_{xy}}m,\quad
C_i(x)=\sum_{\text{symbols}}p_i(\text{sym}\mid x)^2.
\]
For x∈H_a, y can lie in any H_b with W_xy>0: **cross transitions across crystals** exist unless cross W is identically zero; rows become mixtures of component row laws. Conditional next symbols are still among {x_i−1,x_i,x_i+1}, so conditional support size≤3 and the **four centered support types s1,s2_d1,s2_d2,s3 remain**; mixtures/cross terms change probability patterns/C_i, not the type set. \(R_2=\sum_iE_x[-\ln C_i(x)]-\)target, \(R_\phi=\sum_iE_x[\phi(C_i(x))]-\)target, \(R_J=-\sum_i\ln E_x[C_i(x)]-\)target, \(R_2=R_J+\sum\) gaps.

## 2. Endpoint values / weighted-average reference

| crystal | R2 | Rphi | RJ | Rfull | D |
|---|---:|---:|---:|---:|---:|
| C0 n9bestR2 | **.006290758767** | .516431574789 | −.020822570100 | .003175784869 |39|
| C1 n9bestRphi | .261451487651 | **.429682791149** | .202629573138 | −.047144442521 |41|
| C2 orbit6 split | .271504684115 | .481310713513 | .186899977988 | .015904210271 |39|
| C3 orbit5 split | .111998319064 | .480685241426 | .060853091129 | .129422322167 |33|

Reference linear interpolation C0/C1 at w=.5: R2=.133871123209, Rphi=.473057182969 (not actual mixture; actual may differ above/below). No distinct-K mixture evaluated in this theory task; w1 evaluator/w2 optimizer needed.

## 3. Convexity/concavity analysis

No convexity/concavity theorem for w↦R2 or Rphi is proved:
* m and target are rational functions of w via cross terms c_ab; target=p^T(W∘A)p/m; rows K_x(y)=p_yW_xy/m rational; R2/Rphi involve logs/φ of sums of squares of rational probabilities.
* If cross W is small, row laws nearly separate and mixture approaches weighted averages of endpoint metrics; if cross W is large, new mixed rows can smooth collisions (lower C, larger entropy) or concentrate them (higher C), so interior can lie either side of linear interpolation in principle.
* **Same-K coset-simplex evidence (Phase31 Pod E):** all343 vertices tied at R2=.006290758767,Rphi=.516431574789; example pairwise q=(1−t)δ0+tδg g=(1,0,0),t=.5 gives **R2=.954975817,Rphi=1.361423108**, far above vertices; all342 pairwise minima at vertices (19,494 evals), dense simplex samples above; uniform q R2=6.332394697,Rphi=6.659396020. This is empirical nonconvexity-with-interior-above on a fixed-K quotient, not a theorem and not distinct K; interior dips elsewhere not excluded.
* R2≤Rphi always; to get R2≤0 would need Rphi≤0. C0 has tiny R2 margin .00629 but robust Rphi .51643; C1 has lower Rphi .42968 but large R2 .26145.

## 4. KKT / extreme point structure

P9 is a high-dimensional polytope (N=7^9, rank W=5^9). Uniform K⊥/coset crystals are vertices of the fixed-K quotient simplex {p_q: Fourier support⊂K} (q∈Δ343); they need not exhaust extreme points of full P9, and global nonlinear R2/Rphi minimizers need not be extreme points. KKT active zeros on p plus stationarity on faces would be needed; no finite classification. Mixtures of low-R2 and low-Rphi crystals are interior directions in P9; KKT/linear constraint Wp=θ^-9 1 is preserved automatically by convexity.

## 5. Candidate mixtures for w1/w2/w4

1. **C0+C1**: combine low-R2 C0 with lowest-Rphi C1; test w∈{.01,.05,.1,.25,.5,.75,.9}; watch cross c01, m,target,R2,Rphi; target Rphi below .4296828 or R2 below .006290759.
2. **C0+C3** (orbit5 split R2 .1120,Rphi .4807) and **C0+C2**; C1+C3/C2; multi-crystal mixtures (2–4) with simplex weights; SLSQP on weight simplex using w1 evaluator.
3. Same-K cosets/affine translations of other crystals; vary coset shift to change cross c_ab while keeping endpoints; coordinate permutations/order.
4. Product/sheared n9 crystals with low R2/Rphi; mixtures of C0 with n9bestRphi orbit5 etc; check cross support overlap.
5. Monitor R2<R2(C0), Rphi<Rphi(C1), or ≤0; conditional support types/C_i distribution and barG/G3 envelopes along mixture; no finite-state/KKT uniform shortcut (Phase35).

## 6. Obstructions / status

* No analytic obstruction to interior R2/Rphi dips for distinct K; no concavity/convexity theorem either. Cross terms can be nonzero; supports H_a,H_b may overlap (cosets same K) or be largely disjoint (different K), changing cross transition magnitudes.
* Support-type abstraction still loses probability/moment info; barG/G3 certificates crystal-specific; KKT strata exponential; no uniform all-n bound.
* This task reports theory/candidate directions only; **no actual distinct-K mixture numeric values**, no negative found, no proof; w1/w2/w4 must evaluate. No finite-only Θ claim; corridor unchanged.

## 7. Files

* `scripts/01_mixture_theory.py` → `outputs/01_mixture_theory.json` — mixture formulas, endpoint table, same-K evidence, candidates, obstructions.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 8. Verdict / gaps

**Theory:** P9 convex; crystal/coset mixtures formulas incl. cross m,target,row laws; support types unchanged; no convexity/concavity theorem. **Evidence:** same-K quotient interior above tied vertices (R2 .955,Rphi1.361 at example midpoint); C0/C1 weighted average .133871/.473057 reference only; C0 low margin .00629 vs C1 lower Rphi .429683. **Open:** actual distinct-K mixture scans by w1/w2/w4; possible interior dip/R2≤0; KKT/extreme point classification; all-n proof. No finite-only Θ claim.
