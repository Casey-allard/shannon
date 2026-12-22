# Pod S / W3 Phase 43 — methods/theory for constructing P5 vertices, product/tensor supports, greedy/LP/local search

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-198, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase43/pod_s_spectral/w3_P5_vertex_methods/` only |
| status | phase-43 complete; vertex criterion/methods formalized; product-vertex theorem verified (H×p2 support1029 vertex R2=.39271996/Rphi=.58417601; p1^5 support3125 full-rank vertex); face-LP/greedy/local recipes; no new full-P5 scan |

## 0. P5 geometry / vertex criterion

P5 rank W5=5^5=3125, N=7^5=16807, kernel/affine dim13682. Phase8 criterion: p vertex iff support S has |S|≤3125 and W5|_S injective (columns independent); then p_S is unique solution of W_S p_S=θ^-5 1; vertex iff p_S≥0. Generic nondegenerate vertex |S|=3125. Known hitting-line crystals support|H|=7^4=2401 are **not** vertices (Phase42: disjoint K-cosets 336–1,176, rank W_H≤2065<2401); they lie in higher-dimensional faces.

## 1. Product/tensor vertex construction (proved + verified)

If p_i are vertices of P_{n_i} supported on S_i with W_{n_i}|_{S_i} injective, then p=⊗p_i is a vertex of P_{sum n_i}: support \(S=∏S_i\), and \(W_n|_S=⊗ W_{n_i}|_{S_i}\) is injective (Kronecker product ranks multiply). Verified component ranks:
p1 n1 rank5/5 (min eig.1021), p2 n2 rank21/21 (min eig.1281), H n3 rank49/49 (min eig.6920).

| P5 product | factors | support | vertex | R2 | Rphi |
|---|---|---:|---|---:|---:|
| H×p2 | n3 H × n2 p2 | **1029** | yes (49·21) | **.392719957157** | **.584176013899** |
| p1×H×p1 | 1+3+1 |1225|yes|.609177263504|.808404527346|
| p1³×p2 |1+1+1+2|2625|yes|1.103357824691|1.415556147535|
| p1⁵ |1×5|**3125** (=rank, full nondegenerate)|yes|1.319815131038|1.639784660982|

R2/Rphi additive under tensor products. **H×p2 is an explicit P5 vertex with R2=.392719957,Rphi=.584176014, support1029**, far below p1⁵ but support only1/3 of rank. Hitting-line crystals (support2401) are nonvertices; task-cited line value1.488 not independently recomputed here.

## 2. Other vertex construction methods

* **Face LP on H:** fix hitting K, restrict support to H=K⊥ (2401 vars). The face P5∩{supp⊂H} has rank(W_H)=|H|−#disjoint K-cosets ≤2065 (cosets hit1225–2065). Its vertices are vertices of full P5 with support≤rank(W_H)≤2065 and p≥0. Solve random LP objectives on this much smaller 2401-var face; uniform crystal is feasible start; explore all 1360 hitting lines K by symmetry/orbit classes. This is a promising exact vertex sample source.
* **Greedy basis/simplex:** start feasible p0 uniform H (nonvertex). Kernel directions supported on disjoint K-cosets (dim336–1176) allow motion; move to boundary to make coordinates zero, or run simplex/Phase-I: choose basis of3125 columns consisting of support H (rank≤2065) plus at least1060 outside columns; pivot to a feasible positive basis. A boundary vertex of the restricted face has support≤rank(W_H). Standard LP with random objective returns BFS support≤3125; no random-support guess needed.
* **Random support solve:** pick S size≤3125, solve A_S x=b least squares; random S gives some negative entries with probability near1, so almost never feasible. Biased supports from products/orbits/tensor/locality or simplex basis are far better.
* **Coset/tensor patterns:** fixed-K quotient has343 cosets; uniform one coset support2401 nonvertex. q over multiple cosets has support>3125 unless zeroed; nonuniform within coset/LP needed. Tensor products of P1/P2/P3/P4 vertices give explicit vertices; orbit/translation/coordinate perms generate families.
* **Local moves/KKT:** at vertex support S, basis columns W_S; edge direction to outside column j solves W_S d_S=−W_j (normalize d_j=1) and pivot ratio min_{i:d_i<0} x_i/(−d_i); adjacent vertices. Reduced costs for linear objective; nonlinear R2/Rphi local search along edges/convex mixtures; no convexity theorem.
* **Mixtures:** P5 convex; mixtures of product/random vertices stay P5. Phase37/38 n9 pairs showed interior humps only (no convexity theorem); P5 interiors could in principle dip below product .392720/.584176 or random vertex minima; needs w1/w2/w4 numeric scan.

## 3. Known values / relation

H×p2 n5 R2=.392719957,Rphi=.584176014 (vertex support1029). p1⁵ R2=1.319815,Rphi1.639785 (full-support rank3125 vertex). H×p1 n4 R2=.345214,Rphi=.480448 (n4 vertex? product H(vertex P3)×p1(vertex P1) yes vertex support245). Full P5 random-vertex minima not computed here; hitting-line crystals are nonvertices and cannot be returned by generic LP; no all-n proof.

## 4. Candidate search directions for w1/w2/w4

1. Face-restricted LP on H for each hitting-line orbit: random objectives on 2401 vars (rank≤2065) → vertices of P5 support≤2065; evaluate R2/Rphi, seek below .392720/.584176. Fast vs full16807.
2. Full P5 random LP vertices (support3125) and product/structured supports; compare.
3. Local edge walks/SLSQP from H×p2 vertex and other product vertices; mixtures of H×p2 with lower-Rphi vertices; monitor dips.
4. Use greedy simplex starting from p0 uniform H to construct boundary vertices; track kernel disjoint cosets.
5. Symmetry quotient by K orbits/coordinate permutations; no exhaustive vertex enumeration (N16807 huge).

## 5. Obstructions / gaps

No all-n proof; no convexity theorem; random-support nonnegativity tiny; nonvertex crystals in faces; finite-state/KKT barriers Phase35; D/R2 relation not formal. Full P5 vertex/minima distribution open; no finite-only Θ claim.

## 6. Files

* `scripts/01_P5_vertex_methods.py` → `outputs/01_P5_vertex_methods.json` — component metrics/ranks, product-vertex values/supports, vertex construction methods, known values/obstructions.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Proved/verified:** product of vertices is a P5 vertex by Kronecker injectivity; ranks p1 5/5,p2 21/21,H49/49; H×p2 support1029 vertex R2=.392719957/Rphi=.584176014; p1⁵ support3125 vertex R2=1.319815/Rphi1.639785; face-LP/greedy/random-support/local/mixture methods described. **Open:** actual random/face-LP/local/mixture minima below products; full vertex distribution; all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
