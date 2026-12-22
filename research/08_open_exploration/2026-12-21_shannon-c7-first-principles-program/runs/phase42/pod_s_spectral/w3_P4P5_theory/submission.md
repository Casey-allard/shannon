# W3 Phase-42 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-195, tree-6be26c8968d658d3). **Scope:** only `runs/phase42/pod_s_spectral/w3_P4P5_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. P4/P5 geometry

Pn={p≥0:W_n p=θ^-n1}, W_n rank5^n, N=7^n; sum implied (1^TW_np=(7/θ)^n sum p=θ^-n7^n). P4: N=2401,rank625,kernel/affine dim1776, crystal support7^3=343, generic vertex support≤625. P5: N=16807,rank3125,kernel13682, crystal support2401, generic support≤3125. Vertex criterion Phase8: support≤5^n and B^n={0,±1,±2}^n characters independent on S (W_n|_S injective).

## 2. All n4/n5 hitting crystals are NON-vertices of full P4/P5

Uniform p on H=K⊥ (K dim1 hitting). q supported H, W_nq=0 ⇒ Fourier qhat constant on K-cosets; zero at0 ⇒ zero on zero coset; zero on cosets intersecting B^n (positive eigen modes). Free on K-cosets disjoint from B^n. Thus dim ker(W_n|_H)=#disjoint K-cosets, rank(W_n|_H)=|H|−#disjoint. p vertex iff no disjoint cosets.

**Exhaustive hitting-line enumeration** (canonical first nonzero1):
- n4: **128 hitting lines** (matches Phase7); cosets hit by B^4 **245–331 of343**, disjoint **12–98**; rank W_H≤331<343. No n4 crystal is a full P4 vertex.
- n5: **1,360 hitting lines**; cosets hit **1,225–2,065 of2,401**, disjoint **336–1,176**; rank≤2065<2401. No n5 crystal is a full P5 vertex.

Examples: k=(1,0,2,3): hit245,disjoint98; k=(1,0,0,2,3): hit1225,disjoint1176. Therefore p±εq feasible nonneg for nonzero q supported H with Wq=0 (dimension disjoint cosets); crystals lie inside higher-dimensional faces/segments, not extreme. Contrast P6: support2401<rank15625 but all2401 K-cosets meet B6 (Phase41 all7 orbits), so uniform crystals ARE full P6 vertices.

## 3. Random-objective LP vertices

Generic random c selects nondegenerate vertex support **625 (n4)/3125 (n5)**, not343/2401 crystals. Crystals nonvertices ⇒ no linear objective uniquely selects them; random LP explores generic vertices (likely larger/unstructured D,R2/Rphi), not crystals. Nonlinear objectives or fixed-K quotient needed to target crystals.

## 4. Known n4/n5 values

Prior verified products: H×p1 n4 R2=**.345214237296**,Rphi=.480447595150; H×p2 n5 R2=**.392719957157**,Rphi=.584176013899; p1^4 R2≈.8199996,p1^5≈1.0249995. Full n4/n5 vertex/nonlinear minima not located/exhaustive; no claim products are minima. Hitting crystal R2/Rphi not computed here.

## 5. Mixtures/local/KKT/open

P4/P5 convex; nonlinear R2/Rphi; n9 pairs interior humps only but no convexity theorem. Nonvertex crystals have kernel directions q∈ker(W|_H) (≥12 n4/336 n5 at extreme k) with p±εq feasible; nonlinear metrics may improve/worsen; SLSQP/projected search needed. Random generic vertices support625/3125 may have larger D; whether any vertex/mixture/perturbation beats product values open for w1/w2/w4. No all-n proof; finite-state/KKT barriers Phase35; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files

- `scripts/01_P4P5_theory.py` → `outputs/01_P4P5_theory.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Proved/verified:** rank/dim n4/n5; all hitting-line crystals nonvertices full P4/P5 (128/1360 lines enumerated; disjoint cosets≥12/336); generic random vertices support625/3125; P6 contrast. **Known:** products .345214/.480448 (n4), .392720/.584176 (n5); full minima open. **Open:** random vertex/mixture/kernel perturbation improvements n4/n5; all-n proof. No finite-only Θ claim.
