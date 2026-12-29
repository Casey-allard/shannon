# Complementary rank is a minimum over a specified part of the spectrum

[Step 20](../../../06_socratic_steps/socratic_step20_theorists/seat_omega.md) asks for a lower bound on fractional Haemers of disjunctive powers of the complement. [Transfer](TRANSFER.md) prices complementary powers at specially selected points. Here the starting price $h$ can be arbitrary. We retain the possibility of decreasing it on every graph simultaneously. The resulting function need not itself be spectral, as cautioned in [Types](TYPES.md).

Use nonempty finite graphs and strong products. Write $g\le h$ for pointwise order on the graph spectrum. For each spectral point $h$ and graph $X$ define
$$
 D_h(X)=\min_{g\le h} g(X),\qquad
 A_h(X)=\sup_W\alpha(XW)/h(W).
$$
Then
$$
 D_h(X)=\lim_n A_h(X^n)^{1/n}.
 \tag{1}
$$
For vertex-transitive $X$ on $N$ vertices put $B_n=\overline{X^n}$. If $h$ respects [finite comparisons](COMMON_FACTOR.md), then
$$
 \boxed{D_h(X)=\frac{N}{\lim_n h(B_n)^{1/n}}.}
 \tag{2}
$$
In particular this holds for fractional Haemers over any field. Consequently the old D1 test for a strict gap at the heptagon asks **exactly** for a spectral point below that field's fractional Haemers on every graph and strictly below theta on the heptagon. The point may depend on the target. No sign is assumed for this test.

## Proof of (1)

$A_h$ is supermultiplicative by independent coding, and $A_h(X)\le g(X)$ for each $g\le h$. This gives existence of the limit and one direction. Suppose $r$ lies strictly between the limit and $D_h(X)$ in increasing order. By compactness there are finitely many graphs $Y_i$ such that no spectral $g$ has both $g(X)\le r$ and $g(Y_i)\le h(Y_i)$ for all $i$.

Take the convex hull of the compact set of vectors of log values on this list including $X$. Each mixture dominates a realized vector. Indeed [Vrana's interpolation](https://arxiv.org/abs/1903.01857) mixes logarithmic probabilistic refinements linearly, and maximizing over laws gives at most the mixture of maxima. Thus even the compact convex hull misses the closed lower orthant with corner $(\log r,(\log h(Y_i))_i)$. Strictly separate them. The coefficients must be nonnegative because the orthant extends to minus infinity. Approximate by nonnegative rationals preserving the strict gap by compactness and clear denominators. The coefficient $a$ at $X$ is positive by testing $h$. Writing $W$ for the product of the $Y_i$ to their integer coefficients, [Zuiddam duality](https://arxiv.org/abs/1807.00169) now gives
$$
 \Theta(X^a W)=\min_g g(X)^a g(W)>r^a h(W).
$$
Hence some $k$ has $\alpha(X^{ak}W^k)>r^{ak}h(W^k)$, a contradiction.

## Proof of (2) and the clone correction

Write $Y[t]$ for $t$ independent clones per vertex, with complete adjacency across adjacent base vertices. For arbitrary $h$ and transitive $X$,
$$
 A_h(X)=N\sup_{t\ge1}\frac{t}{h((\overline X)[t])}.
$$
Indeed the diagonal with every clone gives the lower bound. Given a code of size $M$ in $XW$, take one copy per automorphism of $X$ and translate the labels. Every label occurs $t=M|\mathrm{Aut}(X)|/N$ times. This maps $(\overline X)[t]$ into the disjoint union of the copies of $W$ indexed by automorphisms, preserving separation. Within one copy, equal or adjacent $X$ labels on distinct occurrences force separated external words. Hence $h((\overline X)[t])\le|\mathrm{Aut}(X)|h(W)$.

For comparison-preserving points $h(Y[t])=t h(Y)$ by [G86](../G86.md#comparison-and-finite-tests). Fractional Haemers has this equality directly. A fit with block size $d$ on the blowup is exactly a fit with blocks of size $td$ on the base by grouping, and direct sums allow arbitrary divisibility. Apply (1) to obtain (2). Independent review checked separation on transitive lists and the need to account for clones in the one-shot argument.

## Minimal spectral points

A spectral point $h$ is minimal in pointwise order iff
$$
 \lim_n h(\overline{X^n})^{1/n}=|X|/h(X)
$$
for every transitive $X$. Indeed if minimal, (1) gives $D_h=h$. Each comparison $\alpha(UW)\le\alpha(VW)$ for all $W$ passes to powers by replacing one factor at a time, hence to $D_h$ by (1). Thus $h$ respects comparisons and (2) applies. Conversely the diagonal implies for every $g\le h$
$$
 |X|^n\le g(X)^n g(\overline{X^n})\le g(X)^n h(\overline{X^n}).
$$
So $g=h$ on transitive graphs. Partition an arbitrary power into vertex types. Each type induces a transitive graph. The largest type value bounds the whole from below and the sum bounds it from above by deleting edges between types. Taking roots removes the polynomial number of types, giving equality everywhere.

Interpolation between minimal points remains minimal. On transitive inputs uniform maximizes every refinement by invariance and concavity, so both sides of the limiting identity interpolate exactly in logs. This does not imply topological closedness, which would require controlling the limit as the point varies.

In [G87](../G87.md#adjudication), $h_*$ can equivalently take the supremum over **all minimal** points pricing $G$ at $c$. Indeed selected points are minimal by construction. For any minimal $f$ at $c$ select a point $g_b$ by minimizing $G$ then $P_b=\overline{H^b}$. Then
$$
 g_b(H)\ge7/g_b(P_b)^{1/b}\ge7/f(P_b)^{1/b}\to f(H)
$$
where the limit refers to the final expression. This does not exchange the limits in G88.

Theta is minimal by its transitive complement identity. Fractional clique cover dominates every point and gives ordinary capacity in (1), recovering $7^n/\alpha(G^n)$ as its price of $B_n$. The pentagon square pins all lower envelopes under theta to $\sqrt5$, independently of nonlinear realizations. The Haemers specialization imposes no equality with theta, and the diagonal preserves the W32.3 complement cost at every point.

## What interpolation can and cannot buy

Write $I_\lambda(h,j)$ for Vrana interpolation with weights $1-\lambda,\lambda$, $0<\lambda<1$. On every transitive $X$,
$$
 D_{I_\lambda(h,j)}(X)=D_h(X)^{1-\lambda}D_j(X)^\lambda .
$$
Indeed the clone formula gives this even for $A$. The cloned complement is transitive. The two suprema may be approached at the same clone count by taking common multiples, because $Y[kt]$ is bounded in separation order by $k$ disjoint copies of $Y[t]$. Then take powers. Thus interpolating two fields cannot make the old D1 test succeed if both individual tests fail.

There is also a simultaneous converse. If $f\le I_\lambda(h,j)$, there are $u\le h,v\le j$ with
$$
 I_\lambda(u,v)\le f .
$$
For a finite list of transitive graphs consider all vectors of log values of $I_\lambda(u,v)$ over such pairs. This set is compact convex since interpolation preserves each pointwise upper constraint and mixes transitive log values exactly. If no vector is below the vector of $f$, separate as in (1) with nonnegative integer coefficients. The product $Y$ corresponding to those coefficients is transitive and would satisfy $D_h(Y)^{1-\lambda}D_j(Y)^\lambda>f(Y)$, impossible. Compactness gives a single pair for all transitive tests, hence all graphs by types. When $f$ is minimal equality holds and both $u,v$ must be minimal, since strictly decreasing either one on some transitive graph strictly decreases the mixture there.

For $h=\vartheta$ and $j$ fractional clique cover, the minimal points below the mixture are therefore **exactly** the interpolations of theta with arbitrary minimal points in those proportions. Their least price on $G=C_7$ is $T^{1-\lambda}c^\lambda$. If $c<T$, no minimizer at $c$ can lie below any such proper mixture. This last restriction alone already follows on the tests $B_n$ by the diagonal and Fekete. The simultaneous decomposition identifies the allowed points even away from this endpoint. It supplies no strict price or construction by itself.
