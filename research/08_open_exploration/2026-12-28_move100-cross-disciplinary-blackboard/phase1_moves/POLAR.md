# Two complex phases and a forced third harmonic

[Interactive projection](../checks/polar.html) · [Exact check](../checks/polar.py) · [G166](../G166.md#adjudication)

Casey asked about a polar plot in three or four dimensions. [FOURTH](FOURTH.md) tested a linear network with an exchange symmetry. [Move 99](../../2026-12-27_move99-configuration-entropy/TRIANGLES.md) tried to make designated contacts bipartite, which fails even for disjoint triangles of words. Here we **allow triangles**, with any two phase functions of the message. We test whether the same labels work on many triangles and across many sites, including pairs that separate in more than one place.

## Six marked differences

Use two complex numbers $z=\omega^a,w=\omega^b$ with $\omega=\exp(2\pi i/7)$. The pair has four real coordinates and lies on a two-dimensional torus, on the unit 3-sphere after division by $\sqrt2$. Use the three waves
$$
 f(a,b)=(z,w,\overline{zw})/\sqrt3
$$
with the real inner product. The third phase is determined. This nonlinear feature map uses six real coordinates for evaluation. For difference $(u,v)$ its inner product is the mean cosine of $u,v,-u-v$ in units of $2\pi/7$.

The minimum is $-c$ where
$$
 c=-[2\cos(4\pi/7)+\cos(6\pi/7)]/3>0.
$$
It occurs precisely on $D=\{\pm(2,2),\pm(2,3),\pm(3,2)\}$. The checker enumerates the 49 differences with rational intervals from the largest root of $x^3-x^2-2x+1$, namely $2\cos(\pi/7)$. Every marked edge has two gaps of length two and one of length three. If the first two gaps are both two, the third is three. The raw four-dimensional inner product differs between steps (2,2) and (2,3). The third wave equalizes them.

For comparison, on a *single* cycle any stationary real Gram for nonconfusable letters orthogonal has the form $I+sA(C_7)$. Its eigenvalues $1+2s\cos(2\pi j/7)$ can vanish on at most two modes. Rank at least five rules out this particular direct three- or four-dimensional representation. The familiar three-dimensional umbrella with **adjacent** letters orthogonal has the opposite convention.

## Exact price of the phase test

The marked graph H on 49 pairs is a triangular torus since $(2,2),(2,3)$ are a basis modulo seven and the third generator is minus their sum. Its confusability graph is the complement. With a constant real coordinate, $(\sqrt c,f)/\sqrt{1+c}$ is unit, orthogonal on marked edges, and has squared overlap $1/B$ with the constant direction, where
$$
 B=1+1/c=3.228808374\ldots<T=\vartheta(C_7).
$$
This upper bound is tight for $\vartheta(\overline H)$. For adjacency A of H the character eigenvalues are twice the sum of the three cosines above, after changing to the dual basis. Thus $(I+A/(6c))/49$ is positive semidefinite of trace one, zero on distinct edges of the complement, with entry sum B. A specialist independently checked this matching primal. This is a theta computation, not an assertion that the capacity of the complement is B.

## Rate consequence for arbitrary nonlinear codes

Retain $n-k$ sites of an ordinary code C. On each of the k replaced sites choose **any** pair of functions $C\to\mathbb Z_7$. Require every distinct pair of words either to separate somewhere retained or to give a marked difference at some replacement. Then
$$
 \boxed{|C|\le T^{n-k} B^k.}
$$
Tensor the unit vectors above and the ordinary [physical rays](CONTACT_ODDS.md#local-test-and-missing-rectangles) at retained sites. Distinct words are orthogonal. Apply Bessel to the product handle. No independence of the phase functions or sequential order is needed. The first phase alone is always an ordinary separating letter on marked edges, so one may also decode these assignments as ordinary heptagon codes.

Consequently at theta rate **every** simultaneous assignment has $k=o(n)$. Even at the audited lower rate the fraction is at most $\log(T/3.2588588840205)/\log(T/B)\approx0.659$. A theorem permitting a positive fraction in every hypothetical theta-rate family would force strictness. This is the missing implication. Individual rewrites on different axes cannot simply be added.

More generally let E be the graph of pairs missed by all retained sites and replacements. Append a unit basis vector for each color in a coloring of E, with a uniform handle. The bound gains a factor $\chi(E)$. Thus a vanishing fraction of missed pairs is insufficient by itself. Subexponential repair colors suffice for the same limiting test.

## One successful substitution and a failed extrapolation

For the 343 words $(-a-b-3d,-2a-4b-d,a,b,d)$ replace the second letter by
$$
 (2a+4b+d,\ 2a+5b+3d).
$$
These two phases cover all 1,372 pairs that rely on this letter among 58,653 unordered pairs. For instance increments $(a,b,d)=(1,-1,0),(-1,0,0)$ successively yield an exclusive triangle starting at zero. The steps project to $(-2,-3),(-2,-2)$ with total $(3,2)$. This triangle survives the rewrite. Repeating the five-letter block permits one replacement per copy even for arbitrary subsets of the product. The gain over T is a factor $(B/T)^{n/5}$ for this family, whose original rate $7^{3/5}$ is already known.

**Failure of complete affine replacement.** If all five replacements are affine in the three parameters, a rank-two one covers 42 nonzero increments. Five such maps cannot cover all 342. A rank-one map sees at most two opposite marked steps on its line, a seven-cycle if nonempty. Its orthogonal price is at most $1+1/\cos(\pi/7)$ by the three-dimensional vectors with angle increment $6\pi/7$ and constant coordinate chosen to zero the edge inner product. A constant sees no edges and costs one. Thus any deficient rank would force $343\le (1+1/\cos(\pi/7))B^4$, which is false. This failure does not exclude nonlinear replacements or low-cost repair across copies.

## Stress test on one common optimizer

For [color pressure](COLOR_PRESSURE.md) keep the optimizer vectors $u_x$ on P. On a deleted block J of size b, use the same phase test with k replacements and b−k ordinary block labels. It need only cover edges of $R_J$, because all other distinct pairs with confusable exteriors are already orthogonal. The score comparison gives
$$
 (T/B)^k\le 7^{eb}.
$$
Allowing missed edges of chromatic number r multiplies the right side by r. At $e<\log(T/B)/\log7$ even a single perfect one-site replacement is impossible on the optimizer. This makes explicit which value of the penalty tests the geometry.

The bound survives loss of some mass. Cover only the graph on a subset U of P. Outside U use private perpendicular units with zero handle overlap. Then $p(U)(T/B)^k\le r7^{eb}$. Thus a successful singleton substitution on more than $B/T$ of limiting mass is enough to violate the comparison as $e\downarrow0$. This addresses the [shared-helper failure](SHARED_HELPERS.md) where few exceptional messages can supply all contacts.

**Controls.** A pentagon diagonal pair requires a five-cycle of exclusive contacts on one site. A triangle in H suffices to color it. B exceeds the pentagon price, so the substitution yields no pentagon improvement, including on keyed powers. The Bessel argument gives no new universal spectral point for W32.3 or Haemers. The marked torus is different from the degree-22 and degree-26 quotients in S4.
