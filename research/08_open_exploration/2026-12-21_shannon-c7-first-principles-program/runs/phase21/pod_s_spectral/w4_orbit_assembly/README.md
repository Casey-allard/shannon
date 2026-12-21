# Phase 21 / W4 — degree≤3 monomial orbit machinery and 586-orbit rank/feasibility

**Worker:** `c7-pod-s/c7-s-w4` (task-132, tree-6be26c8968d658d3)
**Write scope:** `runs/phase21/pod_s_spectral/w4_orbit_assembly/` only.

## 0. Bottom line

- Generated **all 586 monomial orbits of degree ≤3** in the 343 coordinates `p_x`
  under `G=F7³⋊(C2³⋊S3)` (order16464): orbit counts
  **`[1,1,20,564]`** for degrees0,1,2,3, exactly matching Burnside/Phase20.
  Orbit-size sums per degree are exactly the raw monomial counts
  `[1,343,58996,6784540]` (cumulative6,843,880).
- Saved representatives + sizes (JSON) and full member lists (gzip JSON,
  base64 little-endian uint32 concatenated codes).
- Built vectorized orbit-sum evaluator `S_o(p)=Σ_{members}m(p)` and evaluated the
  600×586 matrix at 600 random positive affine-face points `p=u+αQz`.
  Numerical rank is **137** (SVD, tol `1e-10`; stricter tol gives121), so
  **449 dependencies** among the 586 orbit sums restricted to P3. This agrees
  with the full586 assembly reported by w1/w2 (`rank137`).
- Because rank<586, coefficients of `L_{C0*}` are not unique; least-squares
  residual `~7e-14` with nonunique mixed-sign coefficients (296 negative/290
  positive), not a valid certificate. Full586 LP is **infeasible** per w1
  (Farkas `b·y=-.00283555`, min `A^T y≈-1.7e-18`) and w2 independent
  (`-0.00130788`, min≈`-8.7e-19`). Degree≤3 invariant Handelman certificate on
  the sampled face is refuted; no finite-only Θ(C7) claim.

## 1. Orbit generation

Group action on vertices `x∈F7³`:
`x_i ↦ t_i + sign_i·x_{perm(i)} mod7` (translations343 × signed coordinate
perms48). Monomials correspond to multisets of vertices of size d≤3.

Generation (script 01):
1. Anchor one vertex at0; enumerate all multisets of remaining d−1 vertices
   (for d=3: 58,996 pairs), canonicalize under stabilizer `H0` (signed coordinate
   perms, 48 elements).
2. Union anchored `H0`-orbits related by translating any vertex of the multiset
   to0.
3. Generate the full `G`-orbit of each component by all 48×343 transformations,
   deduplicate, pick minimal sorted code as representative.

Verified:
- degree0:1 orbit size1;
- degree1:1 orbit size343;
- degree2:20 orbits size sum58,996;
- degree3:564 orbits size sum6,784,540.
Total orbits **586**; total members **6,843,879** nonconstant plus constant.

Files:
- `outputs/orbits_degree0123_reps_sizes.json` — all586 orbit records:
  global id, degree, representative sorted vertex-index tuple, orbit size.
- `outputs/orbits_degree0123_members.json.gz` — compressed full member lists:
  per degree, orbit lengths plus base64 of concatenated little-endian uint32
  codes. Code convention: sorted vertex indices `(a,b,c)`,
  `code=((a*343)+b)*343+c` (drop trailing entries for lower degree; degree0
  code0).

## 2. Orbit-sum evaluator and rank on P3

For each point `p∈R^{343}`, orbit sums are sums of monomials over member lists:
degree0 `1`; degree1 `Σ p_x`; degree2 `Σ p_a p_b`; degree3 `Σ p_a p_b p_c`.
Evaluator uses predecoded index arrays and per-orbit `np.bincount`.

Sampling: `W=W_{u1}^{⊗3}`, `u=uniform`, `Q` orthonormal basis of `ker W`
(dim218); 600 random positive face points `p=u+αQz` with minimum atom
`1e-5`/`1e-4` (all satisfy `Wp=θ^-3 1`, sum1). Evaluation of 600×586 matrix
took ~122s.

SVD: `svmax=34.79262`, `svmin=1.7097e-19`;
`rank(sv>svmax*1e-10)=137`; stricter `1e-7` gives121. Therefore
**586 orbit sums restrict to rank137 functions on P3** (lead/w1/w2 full
assembly also gives rank137); **449 linear dependencies**. These come from the
affine face ideal `W3p=M1` (rank125 linear constraints) plus further
degree≤3 relations on the face; ambient orbit count586 overcounts the
restricted function space.

Output: `outputs/orbit_rank_eval.json` (singular values top/small, rank,
sampling details; no huge matrix saved).

## 3. Unique coefficients / Handelman LP status

Since rank137<586, `L_{C0*}=Q_correct/m²` does not have unique coefficients in
the586 orbit-sum basis. Our least-squares solve on samples has residual
`7.3e-14` with nonunique coefficients in `[-209.30,195.25]`, 296 negative /290
positive — mixed signs, not a certificate. Per lead/w1/w2, the full586 assembly
LP is infeasible:
- w1: Farkas `b·y=-.00283555`, min `A^T y≈-1.7e-18`;
- w2 independent: `-0.00130788`, min≈`-8.7e-19`.

Thus no degree≤3 invariant Handelman certificate for `Q_{C0*}≥0` on this face
exists in the full orbit-sum ansatz; the restriction rank137 explains why the
586-variable LP collapses. Certificate needs higher degree / non-invariant or
nonlinear/SOS structure beyond degree3 Handelman; no proof of R_full≥0, no
counterexample. No finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_orbit_generation.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w4_orbit_assembly/scripts/01_orbit_generation.py>)
- [scripts/02_orbit_rank_eval.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w4_orbit_assembly/scripts/02_orbit_rank_eval.py>)
- [outputs/orbits_degree0123_reps_sizes.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs/orbits_degree0123_reps_sizes.json>)
- [outputs/orbits_degree0123_members.json.gz](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs/orbits_degree0123_members.json.gz>)
- [outputs/orbit_rank_eval.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs/orbit_rank_eval.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w4_orbit_assembly/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
