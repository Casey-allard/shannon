# Pod S / W3 Phase 16 — sampling, mixtures and local evidence for R_phi / R2 at u1

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-118, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase16/pod_s_spectral/w3_mixtures_global/` only |
| status | phase-16 complete; **no R_phi≤0 or R2≤0 found; no point below H (.15249066/.08125121); H local min along all sampled n3 lines; mixtures all above H**; non-product n6 mixtures not computed |

## 0. Definitions and verification

For \(p\in P_n=\ker R_n\cap\Delta\) at u1, \(q(x,y)=p_xp_yW_{xy}/\vartheta^{-n}\); sequential conditional rows \(q_i(y_i|x,y_{<i})\), \(C_i=\sum q_i^2\), \(\phi(C)\)=minimum 7-symbol Shannon entropy at collision C; target \(E_q[a]\ln(1/u_1)\); \(R_\phi=\sum_i E\phi(C_i)-\text{target}\), \(R_2=\sum_i E[-\ln C_i]-\text{target}\). Evaluator `scripts/seq_lib.py` reproduces Pod E phase14 values to displayed precision:
H n3 u1: Eφ=.60252771, target=.45003705, **Rφ=+.15249066295**, **R2=+.08125121109**, EH=.74407168; p1³ Rφ=.98387080/R2=.79188908; p1⊗p2 Rφ=.75964228/R2=.57543177; uniform n3 Rφ=2.21979867/R2=2.110798; p1 n1 .32795693/.26396303; p2 n2 .43168535/.31146875.

## 1. Independent n=3 face sampling (vertices, mixtures)

* **12 random LP vertices** of P3 (HiGHS random objectives; all support125): Rφ range **0.811632–0.914588**, R2 range **0.629399–0.751601**. All positive; min Rφ=.81163206 at support125, far above H .15249066.
* **60 random convex mixtures** (Dirichlet weights over H, 12 random vertices, p1³, p1⊗p2, uniform): min **Rφ=0.88695961**, min **R2=0.70334848**; all positive, all above H. (An earlier independent 100-mixture run with another seed gave min Rφ=.73935, R2=.53939, still above H.)
* No point with Rφ≤0 or R2≤0; no point below H in random sampling/mixing.

## 2. Local perturbation / line searches

* **H n3 → 12 random LP vertices**, t grid {1e-4,1e-3,1e-2,.05,.1,.25,.5,1}: every line stays **above H**; min initial slopes at t=1e-4: **dRφ/dt ≥ 8.88687**, **dR2/dt ≥ 1.99741**. H is a local minimum along every sampled direction; no negative slope found.
* **Coset translate lines:** p_g uniform on g+H has Rφ=R2 equal to H by symmetry (.15249066/.08125121); line (1−t)H+t p_g rises to barrier .2–.98 then returns to H at t=1. Min along line equals H at endpoints; **no dip below H**. H is not isolated (translates are equal global face points) but local barrier positive.
* **n2 local:** phase8 best p2 has Rφ=.43168535/R2=.31146875; 10 random n2 vertices have Rφ≥.505886; lines p2→random vertices all stay above p2 (p2 local min along sampled directions). No negative dip.
* **n6 H×H:** additivity gives Rφ(H×H)=2H=.30498132, R2=.16250242. Tensor-factor directions v⊗H have Rφ=Rφ(v)+Rφ(H)≥.811632+.152491=.964123>2H for all sampled n3 v; no decrease along product directions. **Non-product n6 mixtures of H×H with other n6 points were not computed** (117649 support; dense evaluation expensive) — open gap. w5 audit reports local perturbations increase H (consistent).

## 3. Hessian / tangent-space estimate

Only line-restricted slopes and barriers were computed, not a full Hessian. Along sampled feasible directions from H, initial slopes are positive (Rφ≥8.89, R2≥2.00), consistent with H being a strict local minimum in those directions; coset translates connect via a positive barrier back to equal value (flat orbit of symmetry minima). No negative curvature direction found.

## 4. Files

* `scripts/seq_lib.py` — sequential Rφ/R2 evaluator (verified against Pod E).
* `scripts/02_experiments.py` → `outputs/02_experiments.json` — known points, 12 random n3 vertices, 60 mixtures, H line slopes, coset lines, n2 local.
* `README.md`, `submission.md`.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Evidence:** all tested n3 vertices/mixtures and local lines have Rφ>0,R2>0 and Rφ≥H,R2≥H (H is sampled min); no negative candidate. **Not proved:** global positivity over P_n, no full Hessian, non-product n6 mixtures not evaluated. Known caps stay c≤.05083022098 (φ), c2≤.02708373703 (R2) at H. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
