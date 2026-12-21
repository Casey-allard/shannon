# c7-e-w4 — Phase 26: universal X-slice superadditivity REFUTED at n=4 arbitrary p

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 26; same roster) |
| Target | test `R_J(p) ≥ Σ_a w_a R_J(p_a)` (u1 kernel, normalized first-coordinate slices) for arbitrary p; iterate to n1 leaves; per-level surpluses; equality families; counterexample to linear gap |
| Status | **Universal superadditivity is FALSE: random n=4 p give negative surplus Δ=R_J(p)−Σw_aR_J(p_a), worst −.0101338993 (support16); also R_J(p)<0 for arbitrary n=4 p (−.0071725270, support21).** n=2/n=3 random arbitrary p: no genuine negative surplus (min ~−6.7e−16 floating) and n1 R_J≥0; n4 is first failure. Face/global candidates all have positive surplus (min S62 u1eval `.05198555`); no face/global counterexample to R_J positivity. EOH out of scope; corridor unchanged. |

## 1. Definitions / evaluator

All `R_J` here use the **u1 Gibbs kernel** `W_{u1}` at every n (including
s=.6 minimizer arrays, treated as arbitrary p). For p on V_n:
`m=p^TW^{⊗n}p`, `q=ppW/m`, `C_i=Σq_i²`, `E[a]=m^{-1}ΣppW a`,
`target=E[a]ln(1/u1)`, `R_J(p)=Σ_i−ln(E C_i)−target`.
For first coordinate slice `p_a=slice/w_a`, `w_a=Σ_z p(a,z)`:
`Δ(p)=R_J(p)−Σ_a w_a R_J(p_a)`. Recursively slices p_a to n1 leaves. A node
at dimension r contributes its weight×Δ; total
`R_J(p)=Σ_leaves weight R_J(leaf)+Σ_{nodes}weight Δ(node)`.
`scripts/01_slice_iteration.py`.

## 2. Counterexamples for arbitrary p (n=4 sparse random Dirichlet supports)

| witness | support | R_J(p) | weighted slice R_J | Δ=R_J−ΣwR_J | per-level surplus {n4,n3,n2} |
|---|---:|---:|---:|---:|---|
| **rand298** | 16 | +.0250664981 | .0352003974 | **−.0101338993** | {4:−.01013390,3:.03520040,2:3.1e−17} |
| **rand297** | 14 | +.0058604962 | .0141633020 | **−.0083028058** | {4:−.00830281,3:−.00019691,2:.01436021} |
| **rand303** | 21 | **−.0071725270** | ~0 | **−.0071725270** | {4:−.00717253,3:8.7e−17,2:3.6e−17} |
| **rand305** | 25 | −.0004805160 | .0043339200 | **−.0048144361** | {4:−.00481444,3:5.36e−6,2:.00432856} |

Exact nonzero supports/weights are saved in `outputs/slice_iteration.json`
(`p_nonzero_indices`, `p_nonzero_weights`, deterministic seed 20261230).
Other random surpluses: rand249 ≈−2.9e−17, rand281 ≈−6.7e−16 are floating
zero, not genuine. n2 random (80): min Δ≈−2.9e−17; n3 random (15): min
Δ≈−6.7e−16; n1 random R_J≥0. Thus the claimed universal X-slice
superadditivity fails first at n=4 arbitrary p; rand303/305 also show
**arbitrary-p R_J<0** at n=4. These do not refute positivity at global
minimizers/face points (where all tested R_J>0), only the universal
arbitrary-p statement and induction route based on it.

## 3. Face/known candidates (u1 kernel) — all surplus positive

| candidate | n | R_J(p) | weighted slice R_J | Δ | leaf weighted R_J | per-level surplus |
|---|---:|---:|---:|---:|---:|---|
| p2 | 2 | .23469653 | .12048187 | .11421466 | .12048187 | {2:.114215} |
| p1² | 2 | .40999981 | .20499990 | .20499990 | .20499990 | {2:.205} |
| p1³ | 3 | .61499971 | .40999981 | .20499990 | .20499990 | {2:.205,3:.205} |
| p1⊗p2 | 3 | .43969643 | .23469653 | .20499990 | .12048187 | {2:.114215,3:.205} |
| H | 3 | .08125121 | ~0 | .08125121 | 0 | {2:0,3:.081251} |
| uniform n2 | 2 | 1.40719882 | .70359941 | .70359941 | .70359941 | {2:.703599} |
| uniform n3 | 3 | 2.11079823 | 1.40719882 | .70359941 | .70359941 | {2:.703599,3:.703599} |
| S62 (u1 kernel) | 3 | .16814791 | .11616236 | **.05198555** | .05476507 | {2:.061397,3:.051986} |
| S65-orig (u1) | 3 | .18741969 | .12635910 | .06106059 | .04719248 | {2:.079167,3:.061061} |
| p* (u1) | 3 | .21320943 | .14503936 | .06817007 | .08263279 | {2:.062407,3:.068170} |
| Hdef (u1) | 3 | .08125121 | ~0 | .08125121 | 0 | {2:0,3:.081251} |
| S20 (u1) | 2 | .16457219 | .09219870 | .07237349 | .09219870 | {2:.072373} |
| p1⁴ | 4 | .81999961 | .61499971 | .20499990 | .20499990 | {2:.205,3:.205,4:.205} |
| p2² | 4 | .46939306 | .35517840 | .11421466 | .12048187 | {2:.114215,3:.120482,4:.114215} |
| S20² | 4 | .32914437 | .25677087 | .07237349 | .09219870 | {2:.072373,3:.092199,4:.072373} |

Face/global min surplus `.05198555` (S62 with u1 kernel); products/uniform/H
all positive. No below-H/new face counterexample.

## 4. Iteration / linear growth / equality

* For p1^m and uniform n, per-level surplus is constant (p1^4 levels all
  `.20499990`; uniform n3 both `.70359941`), so iterated surplus grows
  **linearly** in depth: p1^4 leaf .2049999 + 3 levels×.205 = .8199996;
  uniform n3 leaf .703599 +2×.703599=2.110798. H has only top-level surplus
  `.08125121` (lower levels 0); p2²/S20² have nonuniform positive per-level
  surpluses but still sum to positive. H^⊗m (Phase25 repeated-block) would
  give m×.081251 surplus, linear in m, but is a positive face family.
* Equality families: point masses `δ_x` (R_J=0, slices point masses R_J=0,
  Δ=0) and uniform on any independent set/code (m=1/k, q diagonal, C_i=1,
  E[a]=0 ⇒ R_J=0; slices independent codes uniform, Δ=0). No other equality
  found. For all face/global candidates surplus is strictly positive; for
  arbitrary n4 sparse p it is negative, so no universal superadditivity or
  universal linear-gap iteration theorem exists in this form.
* Per-level totals can sum linearly for p1^m/uniform, but not uniformly:
  H has surplus concentrated at top level; arbitrary p can have negative
  level surplus. No proof of linear gap; no face/global R_J counterexample;
  no unconditional Θ claim; EOH out of scope.

## 5. Artifacts

* `scripts/01_slice_iteration.py` → `outputs/slice_iteration.json`, `.log`
Read-only inputs: phase-0/5/6 outputs, phase-25 results, prior briefs. Only
this member dir written; no pycache; no git.
