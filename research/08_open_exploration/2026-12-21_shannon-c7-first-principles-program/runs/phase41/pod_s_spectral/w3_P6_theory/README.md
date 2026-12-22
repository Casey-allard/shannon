# Pod S / W3 Phase 41 — theory of full P6 face polytope, crystal vertices, random-objective sampling and local mixtures

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-192, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase41/pod_s_spectral/w3_P6_theory/` only |
| status | phase-41 complete; **rank/dim verified; all7 n6 hitting-crystal orbits are vertices of full P6** (support2401<rank15625, massively degenerate); random generic objective selects support15625 vertices, unlikely crystal; known minima clarified; mixtures/local-move analysis |

## 1. P6 geometry and rank

\(P_6=\{p≥0:W_6p=θ^{-6}\mathbf1\}\) (equiv kerR6∩Δ). W1 rank=5 (zero eigen only at±3), so W6=W1^{⊗6} has rank \(5^6=\mathbf{15,625}\), N=7^6=117,649, kernel dim \(7^6-5^6=102,024\). The sum constraint is implied:
\[
\mathbf1^TW_6p=(7/θ)^6\sum p=\theta^{-6}7^6=(7/θ)^6\quad\Rightarrow\quad\sum p=1.
\]
Thus P6 affine dimension **102,024**; a generic nondegenerate basic feasible vertex has support ≤rank(W6)=**15,625** (equal at nondegenerate vertices). Known uniform K⊥ crystals have support |K⊥|=7^4=**2401** (K dim2), so are candidates for highly degenerate vertices (115,248 active zeros vs generic102,024 zeros).

## 2. Crystal vertices of full P6: coset-covering proof

Let H=K⊥ and p uniform on H. Suppose q supported on H satisfies W6q=0. Fourier: \hat q is supported in zero-eigen modes A6 (nonzero frequencies with some coordinate±3). Since q is supported on H, \hat q is constant on each K-coset. At frequency0, λ0>0 so \hat q(0)=0, hence \hat q=0 on the entire zero coset K. If every nonzero K-coset intersects P6={0,±1,±2}^6, every such frequency is a positive-eigen mode (W6 eigen≠0), so \hat q=0 on that coset too. Therefore \hat q=0 ⇒ q=0 ⇒ W6 restricted to columns H is injective, and p=uniform H is an **extreme point/vertex of the full P6 polytope** (not just a feasible point).

Verified for all7 n6 hitting-plane orbit representatives from Phase27 w2:
| orbit | rows w_i (v1_i,v2_i) | cosets hit by P6 | total cosets | hitting bad |
|---:|---|---:|---:|---:|
|0|[[0,1],[0,2],[0,3],[1,0],[2,0],[3,0]]|2401|2401|0|
|1|[[0,1],[0,2],[0,3],[1,0],[2,0],[3,1]]|2401|2401|0|
|2|[[0,1],[0,2],[0,3],[1,0],[2,1],[3,1]]|2401|2401|0|
|3|[[0,1],[0,2],[0,3],[1,0],[2,1],[3,2]]|2401|2401|0|
|4|[[0,1],[0,2],[0,3],[1,0],[2,1],[3,4]]|2401|2401|0|
|5|[[0,1],[0,2],[1,0],[1,2],[2,5],[3,3]]|2401|2401|0|
|6|[[0,1],[0,2],[1,0],[1,3],[2,0],[3,6]]|2401|2401|0|

i.e. K+P6=F7^6 for every orbit; GL2 row changes, coordinate signs/permutations preserve; Phase27 w2 exhaustive classification (7 orbits) shows **all n6 hitting-plane uniform crystals are vertices of full P6**. They are sparse degenerate vertices (support2401), not generic.

## 3. Known n6 values / flag

* Lead K6 basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6): R2=**.190253473026**, Rphi=.328820050558, RJ=−.020822570100, D13.
* K* orbit5 canonical order: R2=**.030747107975**, Rphi=.328194578473, RJ=−.020398119960, D11.
* Global n6 R2 min (separate point/order): **.021955432225**; at that order Rphi≈.312163109 (not .296847).
* Global n6 Rphi min (separate point/order): **.296847404346**; there R2≈.047651994 (not .021955).

**Flag:** the lead baseline `.030747107975/.296847404346` pairs K*'s R2 with the global Rphi minimum at another orbit/order; these are separate minima, not one simultaneous crystal. Any claim of a vertex beating both must specify which objective/order.

## 4. Random-objective LP vertex sampling

For generic random objective c (Gaussian etc), LP max c·p over P6 returns a.s. a nondegenerate vertex with support size **15,625**, not a 2401-support crystal. A crystal vertex p=uniform H is optimal iff ∃λ (and sum multiplier; sum is redundant) with y=W6λ in range(W6) such that
\[
y_j=c_j\ (j∈H),\qquad c_j\le y_j\ (j\notin H).
\]
Equivalently c lies in the normal cone of that degenerate vertex, cut by115,248 inequalities. This normal cone is full-dimensional but narrow; random c hits it only with small solid-angle probability. Crystals form only finitely many orbits among enormously many P6 vertices. Therefore random-objective sampling is expected to mostly explore generic 15,625-support vertices (likely larger/sparser-unstructured D/q and R2/Rphi), not the known low-R2 crystals; structured/targeted objectives (aligned with K or near crystal normal cones) are needed to sample them. No general distribution over vertices (random objective is not uniform over vertices); w2/w4 sample actual values.

## 5. Local mixtures / KKT / can vertices/mixtures beat n6 minima?

P6 is convex: convex combinations of vertices are P6; R2/Rphi are nonlinear. Phase37/38 n9 distinct-crystal pairs showed **interior humps only** (all10 pairs; e.g. C0+C1 t=.5 R2 .94/Rphi1.26 vs endpoints .00629/.42968), same-K coset simplex scans vertex minima; no convexity/concavity theorem, so interior dips in P6 are not excluded analytically. Local KKT at a vertex uses reduced costs/c_j≤y_j; edge directions d∈kerW with d outside support≥0; adjacent-vertex ratio test. Generic vertices have 15,625 positive coords; mixtures of generic+crystal could in principle raise/lower depending cross q transitions. No evidence yet; w1/w2/w4 must sample vertices and mixtures. Known n6 minima .0219554322 (R2) and .296847404346 (Rphi) are at different orders/orbits; no proven lower bound over all P6; random vertices unlikely to improve unless objective/vertex structure targeted.

## 6. Files

* `scripts/01_P6_theory.py` → `outputs/01_P6_theory.json` — rank/dim, all7 coset-vertex checks (2401/2401, hitting bad0), vertex proof, known values/flag, random objective normal-cone analysis, mixtures/barriers.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Proved/verified:** rankW6=15625, P6 dim102024, sum implied, BFS support≤15625; uniform K⊥ crystals are vertices of full P6 (coset coverage K+P6=F7^6 checked all7 orbits; Fourier injectivity proof); known crystal values and separate minima flagged; generic random objective returns15,625-support vertices, crystals require normal-cone structured c. **Open:** actual random-vertex R2/Rphi distribution (w2/w4), whether any vertex/mixture beats .021955/.296847 or ≤0; no all-n proof; no finite-only Θ claim.
