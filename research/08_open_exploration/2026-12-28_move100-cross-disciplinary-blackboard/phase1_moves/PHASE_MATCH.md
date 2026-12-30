# Two address planes and many different partners

[Polar](POLAR.md) charged a coloring for missed pairs. [Record](RECORD.md) allowed partners to recur in different comparisons. Here the test can change after seeing every earlier matching and **no pair may recur**. We give up singleton exclusivity. [Gemini review](../G169.md#adjudication) · [check](../checks/phase_match.py).

## The geometry

Take a single tag from [full schedules](FULL_SCHEDULES.md), size M. At site i choose independently for each address a which cyclic gap $g_{ia}$ to forbid, 2 or 3. Write $c=\cos(\pi/7)$ and $B=1+1/c$. A message using a with label f gets the vector
$$
 (\sqrt c,\ e_a\exp(2\pi i\,3g_{ia}^{-1} f/7))/\sqrt{1+c},
$$
with real inner product and inverse modulo seven. For two addresses the moving part is in two complex planes, exactly four real coordinates. Only one plane is active. Four addresses use eight moving coordinates. The constant handle is separate.

The local inner product is $1/B$ at different addresses. At a common address it lies in $[0,1]$ and vanishes exactly at the forbidden gap. Tensor over sites to get K. For any subset U,
$$
 \sum_{x,y\in U}K(x,y)\ge |U|^2/B^n,\qquad 0\le K(x,y)\le B^{-d(x,y)}
$$
by projection of the vector sum on the product handle, where d counts differing addresses. On a positive off-diagonal pair, **at least one** common slot separates by validity of the tag, and **every** separating common slot uses its allowed gap.

## Adaptive matching theorem

Fix $0<r<3/4$. In each round choose all forbidden gaps anew. Greedily take any maximal matching of previously unused pairs with $d\ge rn$ and positive K for this round. After t earlier rounds the unmatched fraction is at most
$$
 \frac{B^n}{M}\left[\exp(n(h(r)+r\log3))+t B^{-rn}\right],
$$
with binary entropy h in nats. Indeed among unmatched vertices each row has at most $\sum_{j\le rn}\binom nj3^j$ near schedules by address injectivity, bounded by the first term by the binomial theorem with tilt $r/(3(1-r))$. At most t previous partners remain far. Maximality excludes every other positive entry. Apply the projection inequality on the unmatched set.

Thus for $M\ge3.258^n$, $r=.09$, even $\lfloor e^{.47n}\rfloor$ adaptive rounds each miss at most $2e^{-.02n}$ of the messages. This applies eventually to a largest tag in an optimal partition by the full schedule formula and the [verified lower rate](OCEAN_SLOTS.md). No equality assumption enters.

## Scope

The same estimate applies to the [six marked steps](POLAR.md) with its larger B, giving each address its own moving coordinates. For the single forbidden gap on a chosen block of k sites, retain ordinary physical rays in separate address spaces with a common handle elsewhere. Replace $B^n$ by $B^k T^{n-k}$ and keep $B^{-rn}$ since $T>B$. Positive pairs must separate in the chosen block.

Full-length abundance cannot distinguish equality from the known lower construction. Different tests get different matchings. The unresolved issue is how cheaply one family of labels can meet the requirements over intersecting blocks as the block fraction tends to zero. For the pentagon the single forbidden-gap price is already $\sqrt5$, so at capacity no exponential multiplicity follows, including on nonlinear keyed powers. This cycle-specific argument gives no new spectral point for W32.3 or Haemers.
