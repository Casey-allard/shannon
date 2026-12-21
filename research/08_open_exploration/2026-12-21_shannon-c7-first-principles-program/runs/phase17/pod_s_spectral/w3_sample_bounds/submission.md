# W3 Phase-17 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-121, tree-6be26c8968d658d3). **Scope:** only `runs/phase17/pod_s_spectral/w3_sample_bounds/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Baseline

H×H n6: **Rφ=0.3049813259076658**, **R2=0.1625024221773247**, c=.0508302209846, c2=.0270837370296 (exact sparse evaluator; matches Pod E). Support2401.

## Priority p_outer scan (w4/lead): p_outer uniform on H6=ker(1,2,3,1,2,3), support16807

p_t=(1−t)H×H+t p_outer, exact sparse evaluations (~109–113 s each, support16807):

| t | Rφ | R2 | c | c2 |
|---:|---:|---:|---:|---:|
| 0 | **.3049813259** | **.1625024222** | **.0508302210** | **.0270837370** |
| .001 | .3129930940 | .1652831119 | .0521655157 | .0275471853 |
| .01 | .3653596088 | .1903313796 | .0608932681 | .0317218966 |
| .1 | .7105096959 | .4422054632 | .1184182826 | .0737009105 |
| .5 | 1.7762818177 | 1.5113833346 | .2960469696 | .2518972224 |
| 1 (p_outer) | **2.4608873094** | **2.3019114894** | .4101478849 | .3836519149 |

- Initial slopes at t=.001: **8.0118** (Rφ), **2.7807** (R2); at t=.01 slopes6.038/2.783. Every t>0 strictly above H×H in Rφ,R2,c,c2. p_outer matches lead/w1 (2.460887309354/2.301911489432). H×H local min along this direction; no dip/negative; no w5 candidate.

## Earlier nonproduct mixtures (t=.5, supports4753–4802, 22–24s each)

| point | support | Rφ | R2 | c | c2 |
|---|---:|---:|---:|---:|---:|
| .5 H×H+.5 H_g⊗H_h g=h=(1,0,0) |4802|1.20124595|1.02918985|.20020766|.17153164|
| .5 H×H+.5 H_g⊗H_h g=h=(1,1,1) |4802|1.20124595|1.02918985|.20020766|.17153164|
| .5 H×H+.5 H_dir124⊗H_dir124 |4753|1.08657318|.91678990|.18109553|.15279832|

All far above baseline; none below/negative.

## Structural / gaps

- Block mixtures with one factor fixed are tensor products: Rφ=H+Rφ(n3mix)≥2H (n3 coset lines ≥H, Phase16); product p⊗q additive with best sampled P3 H → product min H×H.
- Random Dirichlet mixtures of P3 LP vertices/products and arbitrary random P6 vertices not evaluated (supports 10^4–10^5; runtime support×729). Budget: 4 baseline/mix +5 p_t exact n6 evaluations; no exhaustive optimization; **no certified lower bound beyond H×H**.
- No full nonproduct tangent/Hessian grid; w5 audit local perturbations increase H.

## Verdict

Best remains **H×H**: min Rφ=.3049813259076658, R2=.1625024221773247, c=.0508302209846, c2=.0270837370296. All 9 exact n6 points at or above baseline; no negative/below-baseline candidate; no near-drop; no w5 flag. Distribution: baseline .30498133; nonproduct mixes [1.08657,1.20125]; p_t t∈(.001,1] [.31299,2.46089]; supports2401,4753–4802,16807. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.

## Files

- `scripts/sparse6_lib.py`, `scripts/01_scan_n6.py` → `outputs/01_scan_n6.json`
- `scripts/02_outer_scan.py` → `outputs/02_outer_scan.json`; `scripts/03_outer_one.py` → `outputs/outer_t_{0.001,0.01,0.1,0.5}.json`
- `README.md`, `submission.md`
