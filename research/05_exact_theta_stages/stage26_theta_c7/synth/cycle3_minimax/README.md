# Independent check of the square collision-energy barrier

For a probability law on the 49 sites of the heptagon square, let `Qᵢⱼ` be one if the sites agree or are confusable and zero otherwise. The minimax value of `pᵀQp` over paths between its two ground-state components is **1/9**. This verifies the finite input using every pair of opposite maximum codes and gives a second proof of the face-removal step. [Original theorem and ground-state argument](../../dual/cycle3_energy/EXACT_BARRIER.md)

## Checking every opposite pair

Two adjacent rows of an independent code project injectively to an independent set of columns in the heptagon. Their combined size is at most three. Summing over seven row pairs gives a maximum code size of ten. At size ten the seven deficits from three sum to one. Place the unique deficient pair at rows zero and one. Its size is two and every other pair has size three, forcing the row sizes `(1,1,2,1,2,1,2)`. The verifier enumerates the row masks of these sizes compatible both within and between rows, enforces cyclic closure, and restores all seven possible positions of the deficient pair.

This gives 980 ten-codes. Joining two which share nine words gives 2,156 edges and two components of 490 codes each. For each induced three-vertex confusion path `(a,b,c)`, the zero-sum vector `d=eₐ−2eᵦ+e𝒸` has `dᵀQd=−2`. The verifier generates all 784 such directions. For each of the 240,100 opposite pairs, it finds two directions supported by their union with an absolute cross term of at most one. Their two-by-two Gram matrix is negative definite.

Run the following from the repository root with GCC or Clang and assertions enabled. The verifier has no external data dependencies. [Complete enumeration](check.cpp)

```sh
D=research/05_exact_theta_stages/stage26_theta_c7
mkdir -p "$D/scratch/minimax"
c++ -std=c++17 -O2 "$D/synth/cycle3_minimax/check.cpp" -o "$D/scratch/minimax/check"
"$D/scratch/minimax/check"
```

## Pushing a path to the boundary

Let `F` be a simplex face and let a quadratic `q` have negative-definite homogeneous part on a two-dimensional tangent subspace `L`. Two points of the boundary that are connected inside the strict sublevel `F∩{q<c}` are also connected inside its boundary part. Here is a proof allowing endpoints in any subface.

First approximate the path polygonally in the strict sublevel. This is possible by compactness and the relative openness of the sublevel. Treat one interior excursion at a time. With endpoints fixed, take its interior polygon vertices in generic position, inserting an extra vertex if needed. All open segments stay in the relative interior and avoid the affine locus where the projected gradient `g=∇ₗq` vanishes. The locus has codimension two because the derivative of `g` on `L` is invertible. A generic segment from a fixed endpoint on that locus meets it only at the endpoint.

On the excursion write `u=g/‖g‖`. It is continuous, with one-sided limits at both endpoints because `g` is affine on the adjoining segments. Fix one active facet at each endpoint and let `h` be its barycentric coordinate, nonnegative on the face. Choose a unit endpoint direction `v∈L` satisfying both `u·v≤0` with the limiting `u` and `dh(v)≤0`. Two homogeneous closed half-planes in a plane always have a common nonzero vector. This includes a facet tangent to the entire plane.

The available directions `u(t)·v(t)≤0` are a rotating closed semicircle. Continuously connect the two prescribed choices through these semicircles. Explicitly, use coordinates in the moving orthonormal frame `(−u,Ju)` for a fixed quarter turn `J` on `L`. In this frame the semicircle is fixed. Keep the coordinates constant near the endpoints and interpolate their angle through its midpoint in between.

From each interior point `p(t)` follow its unit direction to the first boundary point. The travel distance is

$$s(t)=\min_{i:\,v_i(t)<0}\frac{p_i(t)}{-v_i(t)}.$$

It is bounded by the diameter of the simplex and continuous in its relative interior. A coordinate whose direction component approaches zero from below gives a ratio tending to infinity at an interior point and cannot cause a jump. The entire ray decreases `q` for positive travel distances because its initial derivative is nonpositive and its quadratic coefficient is strictly negative.

The distances have one-sided limits at the endpoints. Near an endpoint the direction coordinates in the moving frame are fixed. Thus each component of `v` is an affine function divided by the norm of an affine vector on the adjacent segment. Each eligible ratio in the displayed finite minimum has a one-sided extended limit. For a chosen active facet, if `dh(v)<0` at the endpoint, feasibility forces the limiting distance to be zero. If `dh(v)=0`, the segment from the original endpoint to the limiting boundary image stays in that facet. Its energy decreases by the same quadratic argument. Adding this segment at each end gives the desired boundary path inside the strict sublevel.

## From faces to the barrier

A mixed face supports a ten-code of each handedness. The checked negative plane in their union is tangent to every such face. Remove relative interiors of mixed faces in descending dimension. Before each removal the path may be taken polygonal in the remaining finite subcomplex and in the open sublevel. For instance, choose a sufficiently fine subdivision around the compact path so that every simplex meeting it stays in the open sublevel. The boundary argument then replaces its finitely many excursions through the selected face. Ground-state endpoints cannot lie in a mixed relative interior because an interior local minimum cannot have a negative tangent direction.

At energy strictly below `1/9` the support contains a ten-code. The minimum on a fixed support is the reciprocal of its independence number, as follows by merging mass on a confusable pair onto the endpoint with smaller cross contribution until the support is independent. After removing all mixed face interiors, the two closed unions of faces missing one or the other phase have no common point in the strict sublevel. A path there cannot connect the opposite phases.

For the matching upper bound the verifier checks a ten-code, a deletion, three unit vacancy slides and a reinsertion ending at an opposite ten-code. Change the initial ten weights linearly to uniform mass on the nine remaining sites. This has peak `1/9` by convexity of the sum of squared weights on an independent set. During a slide the eight unchanged sites distinguish both locations of the sliding word. The two possible locations are confusable and have joint mass `1/9`, so redistribution between them keeps the energy equal to `1/9`. The final reweighting reverses the deletion argument. This gives a path attaining the claimed minimax value.
