# W3 Phase-16 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-118, tree-6be26c8968d658d3). **Scope:** only `runs/phase16/pod_s_spectral/w3_mixtures_global/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Setup / evaluator verification

Implemented independent sequential Rφ/R2 evaluator (`seq_lib.py`); reproduces Pod E values: H n3 u1 Eφ=.60252771, target=.45003705, **Rφ=.15249066295**, **R2=.08125121109**, EH=.74407168; p1³ .98387080/.79188908; p1⊗p2 .75964228/.57543177; uniform n3 2.21979867/2.110798; p1 .32795693/.26396303; p2 .43168535/.31146875.

## Sampling / mixtures / local evidence

1. **12 random P3 LP vertices** (support125 each): Rφ .811632–.914588, R2 .629399–.751601; all positive, all >H. No negative.
2. **60 random convex mixtures** (Dirichlet over H, 12 vertices, p1³, p1⊗p2, uniform): min **Rφ=.88695961**, min **R2=.70334848**; all positive >H. Earlier independent 100-mixture seed gave min Rφ=.73935/R2=.53939, still >H.
3. **Local lines H→12 random vertices** t={1e-4,1e-3,.01,.05,.1,.25,.5,1}: every line above H; min initial slopes **dRφ/dt≥8.88687**, **dR2/dt≥1.99741** at t=1e-4. H local min along all sampled directions; no negative slope.
4. **Coset-translate lines:** p_g uniform g+H has Rφ=R2 equal H by symmetry; line (1−t)H+t p_g rises to barrier .2–.98 then returns to H; min equals H at endpoints, no dip below. H not isolated but separated by positive barrier; orbit of equal minima.
5. **n2 local:** phase8 best p2 Rφ=.43168535/R2=.31146875; 10 random n2 vertices Rφ≥.505886; all lines p2→random stay above p2. p2 local min along sampled directions; no negative.
6. **n6 H×H:** additivity Rφ=.30498132,R2=.16250242. Tensor-factor directions v⊗H give Rφ(v)+Rφ(H)≥.964123>2H for all sampled n3 v; no product-direction decrease. **Non-product n6 mixtures of H×H with other points not computed** (117649 support, expensive) — gap. w5 audit local perturbations increase H.
7. **Hessian:** only line-restricted slopes/barriers, not full tangent Hessian; sampled initial slopes positive, consistent with strict local min along directions; no negative curvature direction found.

## Files

- `scripts/seq_lib.py`, `scripts/02_experiments.py` → `outputs/02_experiments.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Evidence:** no Rφ≤0 or R2≤0 found; no tested point below H (.15249066/.08125121); random vertices/mixtures and sampled local lines all above H; H is sampled min. **Not proved:** global positivity over P_n; no full Hessian; non-product n6 mixtures not evaluated. Known caps unchanged c≤.05083022098 (φ), c2≤.02708373703 (R2). No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
