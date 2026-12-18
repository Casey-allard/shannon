# Exact collision-energy barrier between the two square phases

For a law $p$ on the 49 words of $C_7^{\boxtimes2}$, let $E(p)=p^TQp$, where $Q_{xy}=1$ when $x$ and $y$ are equal or confusable and zero otherwise. The minimum is $1/10$. For continuous paths in the full probability simplex joining minimizing distributions in opposite handedness components, the minimum possible peak is
$$\boxed{\ \min_{\gamma}\max_t E(\gamma(t))=1/9\ }. $$

The barrier height above the two ground states is $1/90$. The archived one-vacancy path attains it. The lower bound allows arbitrary intermediate support and arbitrary real probabilities. [One-vacancy path](../cycle3_deformation/slide_components.json) · [Energy and minimizing components](README.md)

## How a negative plane lets paths avoid a face

Let $F$ be a face of a finite simplex and let $q$ be any real quadratic function on its affine span. Suppose the homogeneous quadratic part is negative definite on some two-dimensional subspace $L$ of the tangent space of $F$. Fix $c\in\mathbb R$. Any path in $F\cap\{q<c\}$ joining two points of $\partial F$ can be replaced by a path in $\partial F\cap\{q<c\}$ with the same endpoints.

It suffices to treat an arc whose interior lies in $\operatorname{relint}F$. Indeed one can first replace a path in the open sublevel by a polygonal path there; a polygonal path meets the relative interior in finitely many intervals. All perturbations below can be taken small enough to preserve the strict sublevel by compactness.

Write $g(p)$ for the gradient of $q$ restricted to $L$, represented in $L$ using its Euclidean metric. The zero set of $g$ has codimension two in the affine span of $F$: its derivative on $L$ is the invertible restriction of the Hessian. Near each endpoint, move within a containing facet to a generic point $a$ of its relative interior. This adds a short boundary segment at each end; the original interior arc can be joined to these nearby points in the open sublevel. Let $h\ge0$ be the barycentric coordinate cutting out that facet.

- If $h'|_L=0$, choose $a$ with $g(a)\ne0$. Such points are dense in this facet, since a variation in $L$ stays tangent and the Hessian on $L$ is invertible.
- If $h'|_L\ne0$, choose $a$ with $dq(a)|_L$ and $h'|_L$ linearly independent. This is dense. For a nonzero $u\in L\cap\ker h'$, varying $a$ along $u$ varies $dq(a)[u]$ with strictly negative derivative. At this chosen endpoint there is a vector $v\in L$ with both $dq(a)[v]<0$ and $h'[v]<0$.

A generic small polygonal perturbation of the interior arc avoids $g=0$ throughout, since a segment in general position misses a codimension-two affine subspace. Keep the new boundary endpoints fixed. Along the arc $p(t)$ choose continuously $v(t)\in L$ with $dq(p(t))[v(t)]<0$. Use $-g(p(t))$ in the interior. Near an endpoint of the second kind, interpolate with its chosen strictly outward descent vector inside the open descent half-plane. This works on a sufficiently short interval by continuity.

Send each interior point along this direction until it first meets $\partial F$. In barycentric coordinates the distance parameter is
$$s(t)=\min_{i:\,v_i(t)<0}\frac{p_i(t)}{-v_i(t)}.$$
It is finite and continuous in the relative interior. The ray decreases $q$ for every positive distance: its initial derivative is negative and its quadratic coefficient is negative. At an endpoint of the second kind the outward component makes $s(t)\to0$. At an endpoint of the first kind every vector in $L$ has zero component normal to that facet. This coordinate is absent from the minimum for the entire arc. All other coordinates are positive at the endpoint, so $s(t)$ extends continuously there; the endpoint and its ray image are joined by a segment in the facet, along which $q$ decreases. We have thus obtained the desired boundary path. It too can be replaced by a polygonal path within the strict sublevel on the boundary: take a sufficiently fine triangulation, and use the connected union of simplices meeting the compact boundary path.

## Two explicit downhill directions for every mixed support

Call a face **mixed** if its set of allowed words contains one ten-code from each handedness component. For an induced three-vertex path $(a,b,c)$ in the confusion graph, set $v=e_a-2e_b+e_c$. Its mass sum is zero and $v^TQv=-2$. For every opposite pair of ten-codes the verifier finds two such vectors in their union with $|v^TQw|\le1$. Their Gram matrix has both diagonal entries $-2$ and positive determinant. They span a negative-definite plane, which remains available in every larger face containing the same two codes.

The verifier generates all 980 ten-codes by row recursion. It recovers the two 490-code components by connecting codes sharing nine words and uses the physical square isometries to partition the first component into three orbits. Every isometry carrying a code into its own component preserves that component. Checking all 490 opposite codes for each representative therefore covers all 240,100 pairs. The witness test uses only integer arithmetic. An independent referee generated the ten-codes by a different row enumeration, recovered all 2,156 common-nine edges, and checked all 240,100 opposite unions directly against the 784 physical three-vertex paths. [Exact pair verifier](check_barrier.py) · [Independent all-pairs and vacancy replay](../../synth/cycle3_minimax/README.md)

## Separating the two phases below the threshold

Every law in $E<1/9$ has a ten-code in its support. Indeed on any fixed support the minimum collision energy is the reciprocal of its largest independent set, by Motzkin–Straus or by merging confusable masses and then applying Cauchy–Schwarz. The maximum size on the full square is ten.

Suppose a path below $1/9$ joined the two phases. Remove the relative interiors of mixed faces in decreasing order of dimension. Mixedness is upward closed, so a face being processed is maximal in the remaining simplex subcomplex. Each interior excursion of the current polygonal path in that face has boundary endpoints, and the negative-plane lemma replaces it within the boundary while keeping $E<1/9$. There are finitely many faces. The endpoints are unaffected: a minimizing law cannot be in the relative interior of a mixed face, since the negative plane there rules out a local minimum.

The resulting path lies in the union of the unmixed faces. The union of all closed faces lacking a minus ten-code and the union of all closed faces lacking a plus ten-code are closed sets. Their intersection admits neither type on the support, and hence has energy at least $1/9$. Inside the strict sublevel these two sets separate the opposite endpoints. This contradiction proves the lower bound. The exhibited vacancy path and path connectedness within each minimizing component give the matching upper bound. The conclusion concerns the two-dimensional physical square; an asymptotic capacity inequality requires a separate argument.

Run from the repository root:

```sh
python3 -IB research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_energy/check_barrier.py
```
