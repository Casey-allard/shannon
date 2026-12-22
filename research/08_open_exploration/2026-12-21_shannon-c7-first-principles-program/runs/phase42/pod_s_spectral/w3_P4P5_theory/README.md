# Pod S / W3 Phase 42 — theory of P4/P5 faces, hitting crystals vs full vertices, random objectives and mixtures

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-195, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase42/pod_s_spectral/w3_P4P5_theory/` only |
| status | phase-42 complete; **all n4/n5 hitting-line crystals are NON-vertices of full P4/P5** (128/1360 lines enumerated; every K-coset coverage fails, disjoint cosets≥12/336); rank/dim and random-objective/mixture theory |

## 1. P4/P5 geometry and vertex support bounds

P_n={p≥0:W_n p=θ^{-n}1}, W1 rank5 ⇒ W_n rank5^n; N=7^n. Sum is implied as in P6:
\[
1^TW_np=(7/θ)^n\sum p=\theta^{-n}7^n=(7/θ)^n\ ⇒\ \sum p=1.
\]
| n | N | rank W_n=5^n | kernel/affine dim | crystal support | generic nondegenerate vertex support |
|---:|---:|---:|---:|---:|---:|
|4|2,401|625|1,776|7^3=343|≤625 (=625 generic)|
|5|16,807|3,125|13,682|7^4=2,401|≤3,125 (=3,125 generic)|

Phase8 exact vertex characterization: p is a vertex of P_n iff support S has |S|≤5^n and the characters B^n={0,±1,±2}^n restricted to S are linearly independent (rank |S|). Equivalently W_n restricted to columns S injective.

## 2. Hitting crystals n4/n5 are NOT vertices of full P4/P5

Uniform crystal p on H=K⊥ (K dim1 hitting line in F7^n; support|H|=7^{n−1}). Let q be supported on H with W_nq=0. Fourier: qhat supported in zero-eigen modes A_n; q supported H ⇒ qhat constant on each K-coset. qhat(0)=0 (λ0>0) ⇒ zero on zero coset K; on any nonzero K-coset **intersecting B^n**, qhat=0 because all frequencies in B^n have λ≠0. Only K-cosets **disjoint from B^n** remain free. Hence
\[
\dim\ker(W_n|_H)=\#\{\text{K-cosets disjoint from }B^n\},\qquad
\operatorname{rank}(W_n|_H)=|H|-\#\text{disjoint cosets}.
\]
p is a vertex of full P_n iff there are **no disjoint K-cosets** (all 7^{n−1} cosets meet B^n).

**Exhaustive check of all hitting lines** (canonical projective vectors first nonzero1):
* n4: 128 hitting lines (matches Phase7 count128). Cosets hit by B^4 range **245–331 of343**; disjoint cosets **12–98** (min disjoint12). Rank W|_H ≤331<343. **No n4 hitting crystal is a full P4 vertex.**
* n5: 1,360 hitting lines. Cosets hit by B^5 range **1,225–2,065 of2,401**; disjoint cosets **336–1,176**. Rank W|_H ≤2,065<2,401. **No n5 hitting crystal is a full P5 vertex.**

Example k=(1,0,2,3) n4: cosets hit245/343, disjoint98; k=(1,0,0,2,3) n5: hit1225/2401, disjoint1176. Therefore p=uniform K⊥ is a non-extreme feasible point: for nonzero q supported H with Wq=0 (supported on disjoint cosets), p±εq∈P_n for small ε (min p=1/|H|), so p lies inside a segment/face of dimension at least1. They are vertices only of the fixed-K quotient simplex, not full P4/P5.

**Contrast P6:** n6 crystal support2401<rank15625 but P6 rank is larger and all K-cosets meet B6 (Phase41:2401/2401 checked all7 orbits), so uniform K⊥ *is* a full P6 vertex. P4/P5 rank625/3125 is too small relative to |H|/coset structure.

## 3. Random-objective LP vertices

A generic random objective c selects a nondegenerate vertex with support **625 (n4) / 3,125 (n5)**, not a 343/2401 crystal. Since crystals are nonvertices, **no linear objective can uniquely select them**; random LP explores generic vertices (usually full rank support625/3125, p values not uniform on a subgroup), likely with larger/unstructured D and R2/Rphi. Targeting crystals requires nonlinear objectives/constraints or restriction to the fixed-K quotient; their local optimality for R2/Rphi is separate from LP-vertex status.

## 4. Known n4/n5 values / relation to products

Prior verified product values:
* H×p1 n4: R2=**.345214237296**, Rphi=.480447595150.
* H×p2 n5: R2=**.392719957157**, Rphi=.584176013899.
* p1^4 R2=4×.2049999034≈.8199996; p1^5≈1.0249995; p1^4 Rphi/H products differ.
Full n4/n5 vertex/nonlinear minimizers were not exhaustively located in prior phases; no claim these products are minima. n4/n5 hitting crystals R2/Rphi not computed here; their nonvertex status means random LP cannot report them.

## 5. Mixtures/local moves/KKT implications

P4/P5 are convex; convex combinations of vertices remain Pn; R2/Rphi nonlinear and nonconvex in general. Phase37/38 n9 pairs showed interior humps only (no convexity theorem); n4/n5 have much smaller N/rank and unknown behavior. Because crystals are nonvertices, local kernel directions q∈ker(W|_H) (dimension disjoint cosets, at least12 n4/336 n5 for extreme k) give feasible p±εq; nonlinear R2/Rphi may decrease/increase along them; SLSQP/projected search needed. Random generic vertices support625/3125 may have many more positive coords and larger D; whether any random vertex or mixture improves n4/n5 product minima is open for w1/w2/w4.

## 6. Candidate directions / obstructions

1. Sample random-objective LP vertices (HiGHS) full P4/P5: confirm support625/3125, evaluate R2/Rphi; seek below product values; targeted objectives cannot hit nonvertex crystals.
2. Restrict to fixed-K quotient/simplex or kernel perturbations p+εq (q supported on disjoint cosets) around known crystals to optimize nonlinear R2/Rphi; maybe lower than crystal values.
3. Mixtures of random vertices/crystals/affine translates; convex Pn; check interior dips; phase37 methodology.
4. Vertex characterization support≤rank/independent characters; exact enumeration small N=2401 n4 perhaps feasible; n5 huge.
5. Obstructions: no all-n proof; no convexity theorem; generic random vertices not crystal; D/R2 relation not formal; finite-state/KKT barriers Phase35. No finite-only Θ claim.

## 7. Files

* `scripts/01_P4P5_theory.py` → `outputs/01_P4P5_theory.json` — ranks/dims, exhaustive n4/n5 hitting-line coset coverage (128/1360 lines, all fail vertex), known product values, random-objective/mixture analysis.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 8. Verdict / gaps

**Proved/verified:** n4/n5 rank625/3125, affine dim1776/13682; all hitting-line crystals nonvertices of full P4/P5 (128 lines n4 cosets hit245–331/343 disjoint12–98;1360 lines n5 hit1225–2065/2401 disjoint336–1176); kernel perturbations exist; generic random vertices support625/3125; P6 contrast. **Known values:** H×p1 n4 .345214/.480448; H×p2 n5 .392720/.584176; full minima open. **Open:** random vertex/mixture/perturbation improvements n4/n5; all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
