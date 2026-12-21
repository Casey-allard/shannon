# Pod S — PHASE 17 RESULTS (task-121, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase17/pod_s_spectral/`. **Status:** Phase-17 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..16 inputs read-only.

**Task:** optimize Rφ/R2 over the n=6 non-product u1 face, especially
perturbations of H×H and mixtures, searching for Rφ≤0 or a point below H×H;
exact sparse evaluator; sample bounds if not exhaustive.

**Verdict:** **NO n=6 non-product point with Rφ below H×H
(Rφ=.304981325908, R2=.162502422177) or Rφ≤0 found.** H×H remains best known.
Explicit non-product exact P6 point `p_outer=uniform on H6=ker(1,2,3,1,2,3)`
(support16807) gives Rφ=2.460887309354, R2=2.301911489432; the feasible mixture
ray `p_t=(1−t)H×H+t p_outer` increases monotonically from H×H with initial
slopes Rφ≈+8.011768, R2≈+2.78069 (t=.001…1 table below). All tested
perturbations/mixtures/product/n3-direction points are above H×H. Theory:
H×H is a vertex of P6 (dim102024); generic non-product directions make
deterministic levels nondeterministic and Rφ has +∞ first variation because
φ(1−ε)≈(ε/2)(1+ln(2/ε)); R2 deterministic-level changes are nonnegative;
nondeterministic levels 0,3 sign not proved but sampled slopes positive. **No
global proof; sample bounds only; no counterexample.** w5 audit pass true,
discrepancies empty. No finite-only Θ claim.

---

## 1. n=6 face/tangent structure (w4)

N=7^6=117649; rank W^{⊗6}=5^6=15625; affine/tangent dim **102024**;
support H×H=2401; outside states115248. Feasible tangent cone at p0=H×H:
`{z∈ker W^{⊗6}: z_x≥0 for x outside H×H}`; H×H is a vertex (W restricted to
support invertible). Product tangent `{v⊗p_H+p_H⊗w: v,w∈kerW3}` dimension
**436** (injective); non-product complement dimension **101588**.

**Explicit non-product exact P6 point:** `K=span(1,2,3,1,2,3)`,
`H6=K^⊥`, size16807, `p_outer=uniform on H6`. Enumerated 729 vectors of
D6: coset weight sums all **12.6035613368**, counts [105,104×6]; verified
`W6 p_outer=θ^-6=.0007498995262` on all seven cosets ⇒ p_outer∈P6. Since
H×H⊂H6, `z=p_outer−p0` is feasible for t∈[0,1], non-product (support16807
vs2401). Also p1^⊗6 support15625 ∈P6 (w5).

**First variation at H×H:** conditional collision sequence concatenates
[.587847,1,1,.587847,1,1]; levels i=1,2,4,5 deterministic C=1.
- **Rφ:** near C=1, φ(1−ε)≈(ε/2)(1+ln(2/ε)), derivative→−∞ wrt C. Along
  generic feasible nonproduct directions `1−C_i=a_i t+O(t²)` with a_i>0 ⇒
  Rφ right derivative **+∞ (positive barrier)**; no first-order negative Rφ
  direction; Rφ is not differentiable/C² at H×H; no finite Hessian. Product
  uniform-ray slopes from n3×2: ~19.616 Rφ, ~5.122 R2 (positive).
- **R2:** at deterministic levels d/dt[−lnC_i]=−C_i'(0)≥0 since C_i≤1;
  nondeterministic levels i=0,3 may in principle have either sign. Full n6
  R2 directional derivative along p_outer−p0 not computed by w4; w1 finite
  evaluations give positive initial slope +2.78069 and monotone increase.

## 2. Non-product ray p_t=(1−t)H×H+t p_outer (w1,lead,w2,w3)

p_outer support16807, invariant under H1×H1 symmetry; w1 coset evaluator
validated at t=0 to 7e-14, m=θ^-6 error≤1e-18. Lead independently evaluated
p_outer sparse (support16807, 110.9s): Rφ=2.460887309353969,
R2=2.3019114894321, target1.8586183573165376, Eφ4.319505666670507,
Eneg4.160529846748638, EH4.3925977771119324; w2 and w3 independently match.
w1 table:

| t | Rφ(p_t) | R2(p_t) |
|---:|---:|---:|
| 0 | **0.304981325908** | **0.162502422177** |
| .001 | 0.312993094038 | 0.165283111919 |
| .01 | 0.365359608761 | 0.190331379579 |
| .1 | 0.710509695857 | 0.442205463152 |
| .5 | 1.776281817718 | 1.511383334563 |
| 1 (p_outer) | **2.460887309355** | **2.301911489431** |

Both increase monotonically; slope at t=0: Rφ≈**+8.011768**, R2≈+2.78069.
No barrier dip; non-product tangent direction has positive slope.

## 3. Mixtures/perturbations searched (w1,w2,w3,w5)

- **w1 hyperplane-product mixtures** (support4753): 0.5P11+0.5P22 →
  Rφ1.086573181,R2.916789898; 0.1P11+0.9P22→Rφ.622491034; cross mixture same
  1.086573181; all far above H×H, slopes positive.
- **w1 n3 tangent directions:** v=H2−H1, d=v⊗H1 or H1⊗v; ε=1e-4 gives n6
  Rφ≈.305841168,R2≈.162693945; slopes Rφ≈+8.598418,R2≈+1.915229.
- **w2 H×H+Q×H mixtures** (Q n3 direction(1,2,4); support union4459):
  t=.1 Rφ=.570841594,R2=.353864347,c=.095140266; t=.5
  Rφ=.955649959,R2=.781305696,c=.159274993; Q×Q t=.5 Rφ1.086573181,
  R2=.916789898,c=.181095530; all above H×H.
- **w5 independent H×H+coset(1,0) mixture** (support4802, q pairs100842, P6):
  t=.001/.01/.1 → Rφ=.312798/.360107/.624305, R2=.165203/.189534/.427541;
  all increase.
- **w3 scan (final):** baseline H×H and full p_t ray t=.001/.01/.1/.5/1
  evaluated (~109–113 s each), matching w1 table; slopes initial Rφ≈8.0118,
  R2≈2.7807, at t=.01 slopes6.038/2.783; every t>0 strictly above H×H in
  Rφ,R2,c,c2. Earlier nonproduct mixtures t=.5: H×H+H_g⊗H_h g=h=(1,0,0)
  or (1,1,1), support4802 → Rφ=1.20124595,R2=1.02918985,c=.20020766/
  c2=.17153164 (translation-identical); H_dir124⊗H_dir124 support4753 →
  Rφ=1.08657318,R2=.91678990,c=.18109553/c2=.15279832. All far above H×H;
  no below candidate. Sample/scan only, not exhaustive.
- **w5 evaluator validation:** own sequential evaluator; H×H support2401 q
  pairs21609 Rφ=.3049813259074,R2=.1625024221775, chain residual2.2e-13;
  p1^⊗6 support15625 q pairs1771561 Rφ=1.967741593173,R2=1.583778157244
  (=6×p1), W residual6.5e-19; 5 random small-support n3 sparse-vs-dense
  max diff≤1.4e-16.

## 4. Status / gaps

**Best known: H×H** Rφ=.304981325907,R2=.162502422177 (per-coordinate
c=.0508302209846,c2=.02708373702955). Every non-product/mixture/tangent
point tested is positive and above H×H; no Rφ≤0. **No global proof of
positivity or H×H minimality; search not exhaustive** (sample mixtures and
structured directions only; finite t grid; full P6 dim102024 not optimized).
p_outer ray is one non-product direction; generic nonproduct first variation
of Rφ is +∞ due singular φ at deterministic levels, but R2 nondeterministic
level signs and finite-t dips are not ruled out globally. No finite-only Θ
claim; corridor unchanged.

## 5. Files

`PHASE17_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (sparse evaluator + p_outer eval),
`w1_n6_eval_face/`, `w2_mixture_optim/`, `w3_sample_bounds/`,
`w4_n6_tangent_theory/`, `w5_phase17_audit/`.
