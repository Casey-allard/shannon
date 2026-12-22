# c7-e-w4 — Phase 48: coset-simplex random/perturbation search on C1/other n9 Rφ planes; no drop below vertex

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 48; same roster) |
| Target | independent aggressive optimization/multi-start on 343-coset simplex q∈Δ343 of n9 Rφ-min plane C1 and other n9 Rφ planes; exact Rφ/R2; seek below `.429682791149` or ≤0 |
| Status | **No Rφ≤0, no Rφ below C1 vertex `.429682791149`.** Correct X-syndrome-averaged quotient evaluator (rows q(s+Kd)W_d/Z_s) built for C1/n9best/local Rφ planes. Vertices q=δ_s reproduce crystal values: **C1 Rφ `.429682747353` (grid; target `.429682791149`), R2 `.261451487652`**; C2 n9best Rφ `.516431574319`, R2 `.006290758768`; C3 local Rφ `.444148282113`, R2 `.266929029980`. All dense Dirichlet (4 each, α .1–3) and vertex perturbations (ε .02/.05/.2) are far above vertices; min Rφ remains vertex. **No completed SLSQP/PG/Frank-Wolfe optimization**; random/perturbations only. EOH out of scope; corridor unchanged. |

## 1. Evaluator and planes

H-periodic p_q(x)=q(Kx)/|H|, H=K⊥; correct row at starting syndrome s
is `q(s+Kd)W_d/Z_s`; collision trie averaged over s with weight q(s).
Vertex q=δ_s is uniform coset H; all cosets translate so crystal values
independent of s. Planes:
- **C1** n9 Rφ-min rows `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`.
- **C2** n9best rows `[(1,0,1,2,4,1,0,0,6),(0,1,2,3,2,5,0,1,3),(0,0,0,0,0,0,1,2,3)]`.
- **C3** Phase35 local Rφ `.444148` rows `[(1,0,0,4,5,2,4,4,6),(0,1,0,2,4,0,6,0,6),(0,0,1,0,0,0,4,0,5)]`.
`scripts/01_coset_opt.py`, `outputs/coset_opt.json` (exact D9 19683 offsets;
level-prefix bincounts; φ grid 30001 points; dense eval ~1–3s).

## 2. Vertex verification

| plane | vertex q=δ0 R2 | vertex Rφ | other vertices s=1,49,342 |
|---|---:|---:|---|
| C1 n9Rφmin | **.261451487651** | **.429682747353** (target .429682791149; grid diff 4.4e−8) | same R2/Rφ to ~1e−11 |
| C2 n9best | .006290758767 | .516431574319 | same |
| C3 localRφ | .266929029979 | .444148282113 | same |

Other vertices all match (translate invariance), verifying C1 uniform-crystal
baseline within φ interpolation.

## 3. Random/perturbation search results (all above vertex)

For each plane: 4 dense Dirichlet(α=.1,.3,1,3) samples + 3 dense perturbations
around δ0 (ε=.02,.05,.2). Ranges:
- C1: Dirichlet Rφ **4.535–6.469**, R2 4.092–6.121; perturbations ε .02/.05/.2 Rφ **.624152/.872338/2.000594**, R2 .397761/.599213/1.569978.
- C2: Dirichlet Rφ 4.498–6.469, R2 4.040–6.122; perturbations Rφ .623613–1.964744, R2 .365547–1.431188.
- C3: Dirichlet Rφ 4.546–6.466, R2 4.118–6.121; perturbations Rφ .631663/.870622/1.982786, R2 .395711/.591027/1.543347.
All positive and far above vertex Rφ; no R2/Rφ≤0; no below C1 `.429682791`. Uniform q (uniform F7^9) Rφ ~6.33–6.66 as expected.

## 4. Coverage / missing optimization

Completed: correct evaluator for3 planes; vertex checks (4 each); 4 Dirichlet
+3 vertex perturbations per plane (24 non-vertex evaluations); no **SLSQP/
projected-gradient/Frank-Wolfe/exponentiated-gradient** runs, no boundary
KKT/gradient diagnostics, no multi-entry pairwise grid beyond prior phases.
No claim vertex is global simplex minimum; random dense/perturb all increase
Rφ. Best Rφ remains C1 vertex `.429682791149`. No uniform proof; no
unconditional Θ claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_coset_opt.py` → `outputs/coset_opt.json`, `.log`
Read-only inputs: n9 plane rows, prior values. Only this member dir written;
no pycache; no git.
