# Pod S / W3 Phase 17 — non-product n=6 u1 face scan for R_phi / R2

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-121, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase17/pod_s_spectral/w3_sample_bounds/` only |
| status | phase-17 complete; **no point below H×H; no Rφ≤0/R2≤0; best remains H×H**; p_outer priority scan completed and matches lead/w1 |

## 0. Baseline and priority p_outer scan

At u1: H = uniform on hyperplane \(x_0+2x_1+3x_2=0\) (n=3, support49); H×H=H⊗H on n=6 (support2401). Copied exact sparse evaluator (`sparse6_lib.py`):
\[
R_\phi(H{\times}H)=0.3049813259076658,\quad R_2(H{\times}H)=0.1625024221773247,
\]
c=.050830220984611, c2=.027083737029554, target=.900074094011408, m=.0007498995262.

**p_outer (w4/lead):** uniform on \(H_6=\ker(1,2,3,1,2,3)\subset\mathbb F_7^6\), support16807 (contains H×H support); it is a valid P6 face point (line multiples hit ±3). \(p_t=(1-t)H{\times}H+t\,p_\mathrm{outer}\); exact sparse evaluations (parallel; ~109–113 s each, support16807):

| t | Rφ | R2 | c=Rφ/6 | c2=R2/6 | ΔRφ from H×H | ΔR2 from H×H |
|---:|---:|---:|---:|---:|---:|---:|
| 0 (H×H) | **0.3049813259** | **0.1625024222** | **0.0508302210** | **0.0270837370** | 0 | 0 |
| 0.001 | 0.3129930940 | 0.1652831119 | 0.0521655157 | 0.0275471853 | +0.0080117681 | +0.0027806897 |
| 0.01 | 0.3653596088 | 0.1903313796 | 0.0608932681 | 0.0317218966 | +0.0603782829 | +0.0278289574 |
| 0.1 | 0.7105096959 | 0.4422054632 | 0.1184182826 | 0.0737009105 | +0.4055283700 | +0.2797030410 |
| 0.5 | 1.7762818177 | 1.5113833346 | 0.2960469696 | 0.2518972224 | +1.4713004918 | +1.3488809124 |
| 1.0 (p_outer) | **2.4608873094** | **2.3019114894** | 0.4101478849 | 0.3836519149 | +2.1559059834 | +2.1394090673 |

* Positive initial slopes: at t=.001, (Rφ(t)−Rφ(0))/t≈**8.0118**, (R2(t)−R2(0))/t≈**2.7807**; at t=.01 slopes6.038/2.783. Every t>0 is strictly above H×H in both Rφ and R2 and per-coordinate c/c2. p_outer value matches lead/w1 (Rφ=2.460887309354,R2=2.301911489432). H×H is local min along this outer-hyperplane direction; no dip below baseline, no negative.
* No candidate flagged for w5.

## 1. Non-product mixture scan (previous evidence)

All \(p=(1-t)H\otimes H+t A\otimes B\), t=.5; exact sparse eval (~22–24 s each, supports4753–4802):

| point | A,B | support | Rφ | R2 | c | c2 |
|---|---|---:|---:|---:|---:|---:|
| mix 1 | H_g⊗H_h, g=(1,0,0),h=(1,0,0) | 4802 | 1.20124595 | 1.02918985 | .20020766 | .17153164 |
| mix 2 | H_g⊗H_h, g=(1,1,1),h=(1,1,1) | 4802 | 1.20124595 | 1.02918985 | .20020766 | .17153164 |
| mix 3 | H_dir124⊗H_dir124 | 4753 | 1.08657318 | .91678990 | .18109553 | .15279832 |

Mixes1/2 identical by translation symmetry; mix3 still far above H×H. No mix below baseline/≤0.

## 2. Analytic / structural checks and gaps

* Tensor/block mixtures with one factor fixed: \(H\otimes[(1-t)H+tH_g]\) is a tensor product, \(R_\phi=R_\phi(H)+R_\phi(\text{n3 mix})\ge2H\) (n3 coset lines stay ≥H; Phase16). Any product p⊗q with p,q∈P3 is additive; best P3 sampled point remains H .15249066, so sampled product min is H×H.
* Random Dirichlet mixtures of P3 LP vertices/products and arbitrary random P6 vertices were not evaluated: supports 10^4–10^5 make sparse runtime support×729 (~minutes each). Sample budget was 4 mixture/baseline evaluations plus 5 p_t evaluations. No exhaustive search and no certified lower bound beyond H×H.
* No full nonproduct tangent/Hessian grid; w5 audit local perturbations increase H.

## 3. Sample bounds / verdict

* **Best known remains H×H:** min Rφ=.3049813259076658, R2=.1625024221773247, c=.0508302209846, c2=.0270837370296. All 9 exact n6 points evaluated (baseline,3 nonproduct mixes,5 p_t) lie at or above baseline; no negative or below-baseline candidate; no near-H×H drop.
* Distribution: Rφ baseline .30498133; nonproduct mixes [1.08657,1.20125]; p_t t∈(.001,1] [0.31299,2.46089]. Supports2401 baseline, 4753–4802 mixes, 16807 p_t.
* **No certified global lower bound beyond H×H; evidence only.** No finite-only Θ(C7) claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).

## 4. Files

* `scripts/sparse6_lib.py` — copied read-only Phase16 w2 sparse exact evaluator.
* `scripts/01_scan_n6.py` → `outputs/01_scan_n6.json` — baseline + three nonproduct mixtures.
* `scripts/02_outer_scan.py` → `outputs/02_outer_scan.json` — p_outer t=1 exact.
* `scripts/03_outer_one.py` → `outputs/outer_t_{0.001,0.01,0.1,0.5}.json` — parallel p_t evaluations.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.
