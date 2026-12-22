# W3 Phase-43 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-198, tree-6be26c8968d658d3). **Scope:** only `runs/phase43/pod_s_spectral/w3_P5_vertex_methods/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. P5 vertex criterion

P5 rank3125,N16807,kernel/affine dim13682. Vertex iff support S≤3125, W5|_S injective, and unique solution W_S p_S=θ^-5 1 has p_S≥0. Generic nondegenerate vertex |S|=3125. Hitting-line crystals support|H|=2401 are NONvertices (Phase42: disjoint K-cosets336–1176, rank W_H≤2065<2401) lying in higher-dim faces.

## 2. Product-vertex theorem and verified values

If p_i vertices of P_{n_i}, p=⊗p_i is vertex of P_{sum n_i}: support∏|S_i|, W|_S=⊗W_{n_i}|_{S_i} injective (Kronecker rank multiplies). Verified ranks p1 n1=5/5 (min eig.10206), p2 n2=21/21 (.12810), H n3=49/49 (.69202).

| P5 product | support | R2 | Rphi |
|---|---:|---:|---:|
| **H×p2** (49·21) | **1029** | **.392719957157** | **.584176013899** |
| p1×H×p1 |1225|.609177263504|.808404527346|
| p1³×p2 |2625|1.103357824691|1.415556147535|
| p1⁵ |**3125** |1.319815131038|1.639784660982|

R2/Rphi additive. H×p2 explicit P5 vertex support1029; p1⁵ full-rank vertex support3125. Task-cited hitting-line value1.488 not independently recomputed; line crystal is nonvertex.

## 3. Vertex construction methods

- **Face LP on H:** support restricted H=K⊥ (2401 vars), rank(W_H)=|H|−#disjoint cosets≤2065; vertices of this face are vertices of full P5 support≤2065. Random objectives on smaller face; uniform crystal feasible start; all1360 hitting lines by orbits. Promising sample source.
- **Greedy basis/simplex:** from p0 uniform H nonvertex; kernel dirs disjoint K-cosets dim336–1176; run simplex/Phase-I basis3125 = supportH rank≤2065 + ≥1060 outside columns, pivot to feasible positive basis; boundary face vertex support≤rank(W_H). Random objective LP returns BFS support≤3125.
- **Random support solve:** pick S≤3125 solve W_Sx=b; random S almost always has negative entries; biased product/orbit/tensor supports far better.
- **Coset/tensor patterns:** 343 fixed-K cosets; multiple cosets support>rank unless sparse; use tensor products of P1/P2/P3/P4 vertices/orbits.
- **Local/KKT:** at vertex S, edge to outside j: solve W_S d_S=−W_j, pivot ratio min d_i<0 x_i/(−d_i); adjacent vertices; reduced costs; nonlinear R2/Rphi along edges/mixtures; no convexity theorem.
- **Mixtures:** convex P5; Phase37/38 n9 pairs interior humps only; P5 interior dips below product .392720/.584176 possible in principle, needs w1/w2/w4.

## 4. Candidate search for w1/w2/w4

1. Face-restricted LP on H per hitting-line orbit (2401 vars, rank≤2065) random objectives→vertices P5 support≤2065; evaluate R2/Rphi seek below .392720/.584176.
2. Full P5 random LP vertices support3125 and structured/product supports; compare.
3. Local edge walks/SLSQP from H×p2 and other product vertices; mixtures H×p2 with lower-Rphi vertices; monitor dips.
4. Greedy simplex from uniform H to boundary vertices; track disjoint cosets.
5. Symmetry orbit reduction; no exhaustive vertex enumeration.

## 5. Obstructions/gaps

No all-n proof; no convexity theorem; random-support nonnegativity tiny; nonvertex crystals in faces; finite-state/KKT barriers Phase35; D/R2 relation not formal. Full P5 vertex/minima distribution open; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files

- `scripts/01_P5_vertex_methods.py` → `outputs/01_P5_vertex_methods.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Proved/verified:** product of vertices is P5 vertex (Kronecker injectivity); ranks p1/p2/H full; H×p2 support1029 vertex R2=.392719957/Rphi=.584176014; p1⁵ support3125 vertex R2=1.319815/Rphi1.639785; face-LP/greedy/random-support/local/mixture methods. **Open:** actual random/face-LP/local/mixture minima below products; full vertex distribution; all-n proof. No finite-only Θ claim.
