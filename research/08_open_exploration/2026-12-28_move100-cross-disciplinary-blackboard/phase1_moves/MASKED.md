# The two-sided test recovers the masked loss in every order

Take the uniform [masked family](ORDERS.md#hiding-from-a-menu-of-orders-and-from-a-random-order), $m$ bulk pairs $(b_i,c_i)$, $c_i=3a+2b_i$, $r=o(m)$ auxiliary pairs, $r$ copies of $a$ and one masked checksum. Let $\lambda=\log(T^2/7)$. In **every** order there are representations in [TRANSPORT](TRANSPORT.md) for which
$$
 \sum_{\rm steps}\sigma=O(r+1),\qquad
 \sum_{\rm steps}(-\log S-\sigma)\ \ge\ (m-1)\lambda-O(r+1).
$$
The actual deficit is $(m-1)\lambda+O(r+1)$. Thus the leading loss is recovered without guessing a key or changing the order. This is a stress test on a family of rate $\sqrt7$. Its rate alone follows by counting inputs.

## Removing a singleton

All fresh first members of bulk pairs are uniform and independent of the visible prefix, even if the checksum has appeared. They tensor the graph with a uniform cycle and cost zero loss. Indeed the product primal realizes $F_{\rm old}-\log T$. Pairing with the product dual having new cycle overlap squared $T/7$ proves optimality. More generally for disjoint copies indexed by an independent uniform label among $N$, $F$ decreases by $\log N$. Use orthogonal primal spaces with equal handle allocations and the same dual on all copies.

After one bulk pair has been completed, $a$ is determined by its two letters. At each subsequent completion remove the singleton $t$ of this pair from the old prefix to give a graph $G$ with law $\pi$. The old graph is $G\boxtimes C_7$ with product law. The new vertices are $(u,t,f_u(t))$, where $u$ is in $G$ and $f_u$ has slope 2 or 4. For fixed $u$ different values of $t$ separate. Thus every pair of distinct confusable new vertices projects to distinct confusable vertices of $G$.

Use the product primal before, and pull back an optimal complementary family of $G$ after the step. This is feasible by the projection just proved. In the $d$ Gram, the two factors kill every comparison with different $u$. What remains is a copy of $K$ for each $u$. Consequently
$$
 S=\frac{1}{7T}\sum_u\pi_u\mathbf1^\top K\mathbf1=\frac7{T^2},\qquad
 \sigma=F_G-\log7-F_{\rm new},\qquad L=\lambda-\sigma.
$$
In the signed equations the $\pm3$ terms are missing for slope 2, and the $\pm2$ terms are missing for slope 4. Both orientations pay. At the other steps use zero slack.

## Bounding the price directly

Split the order into intervals between nonbulk letters, starting just after the first completed pair. Within one interval strip out all singleton bulk letters. They are independent uniform factors and contribute exactly $-\log T$ each to $F$. If $F_j$ is the potential on the remaining prefix after $j$ pairs are complete, each intervening completion costs $\sigma=F_j-\log7-F_{j+1}$. These prices telescope.

Keep the fixed nonbulk observations in this interval. On the stripped graph with $j\ge1$ completed pairs, $a$ can already be recovered. Within each class of $a$ the $j$ pairs index $7^j$ copies of the conditional nonbulk graph. Restricting a primal representation to each class bounds the objective above by the average of the class optima. Conversely allocate orthogonal primal spaces among classes with squared handle weights given by their probabilities. This costs $H(a)=\log7$. Thus, writing $D$ for the average optimum of the nonbulk graph conditional on $a$,
$$
 D-\log7-j\log7\ \le\ F_j\ \le\ D-j\log7 .
$$
Here the conditional nonbulk law is independent of the pair inputs for every $a$. The class partition alone proves both inequalities. Thus the sum of slacks in the interval is at most $\log7$. There are at most $3r+2$ intervals. This proof bounds the price without using the known overall deficit.

For a shorter consistency check, $L\le\log T$ at each step since picking the best child at every old vertex gives a feasible old representation, so $F'\le F$. All first members cost zero. Summing the remaining losses and using $H(X)=(m+r+1)\log7$ gives the same asymptotic estimate.

**What is still missing.** The original one-sided test misses the shared dependence in these orders. The two-sided test succeeds because confusability after a completion projects to a smaller graph with a small total price. A general code may lack that projection. Deciding when a projection is possible and how much it costs is separate from charging the exact prefix loss itself.
