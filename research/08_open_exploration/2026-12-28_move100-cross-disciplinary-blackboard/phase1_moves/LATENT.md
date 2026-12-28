# A third-mode prediction need not expose lower modes

[DETECT](DETECT.md) used a repeated two-letter correlation, which [block matching](ADAPT.md) could absorb. Here the matching and a vector of phases can be hidden. Even access to repeated independent observations of all the exterior letters need not reveal a lower mode. We first give an exact control at optimal theta, then a [separated-code variant](PLANTED.md) strictly below capacity. Neither decides the extremal code case.

Take $n=2m$ and small fixed $\tau>0$. For phase $h\in\mathbb Z_7$ use the pair law
$$
 p_h(x,y)=49^{-1}[1+\tau\cos(6\pi(x+y-h)/7)].
$$
These are diagonals of entrywise nonnegative optimal theta matrices by the [same construction](DETECT.md#even-optimal-heptagon-matrices-admit-the-two-tests) with the allowed Fourier direction $(3,3)$. Take products on a perfect matching. The resulting matrix is optimal by multiplicativity and has trace one. Convex mixtures preserve these properties.

## Hiding the phases

Use the $2m-1$ pairwise edge-disjoint perfect matchings of the complete graph on the sites, each with a fixed ordering of its pairs. For instance match infinity to $j$ and match $j+i$ to $j-i$ on a cyclic set of size $2m-1$. Choose a uniform matching and independently a uniform phase vector $L$ in a linear space over $\mathbb F_7$ of small fixed positive rate, minimum distance at least $0.7m$ and dual distance at least $\delta m$ for some $\delta>0$. Existence follows by taking a uniform random subspace of dimension $\lfloor rm\rfloor$. A fixed nonzero vector is included with probability at most $7^{-(1-r)m}$ and in the dual with probability at most $7^{1-rm}$. Union bound using ball exponents $h(t)+t\log6$ for $t=0.7,\delta$, first taking $r$ small, then $\delta$ small. Here $h$ is binary entropy in nats. Draw the letters independently across pairs with the assigned laws.

**Every projection to fewer than $2\delta m$ coordinates is exactly uniform.** Incomplete pairs have uniform marginals and the phases on all complete pairs in that projection are independent uniform by dual distance. Yet the following properties coexist.

* Given even the exact letters on all other sites, a single site has zero Fourier coefficients at $\pm1,\pm2$. Conditioning on the matching and phases gives this directly, and posterior mixing preserves it.
* For any prescribed observed set $E$ of size at least $0.8n$, each $i\notin E$ has a positive third-mode prediction from the coarse frames on $E$ alone, uniformly for large $n$.
* The [permutation-only detector](HIDDEN.md) succeeds exponentially well. The pinned divergence per site is at most $\log(1+\tau)/2$, arbitrarily small by choice of $\tau$.

## Decoding and detection

For a true pair, the coarse-frame law given the phase distinguishes all seven phases and is different from independent uniform-input frames. To see this, restrict to template six with positive orientation at both sites. Its averaged row $(.08,.58,.34)$ has a nonzero third Fourier coefficient. Convolution preserves the third-harmonic dependence on the phase in the two centers. Each distinct pair of these finitely many output laws thus has affinity $\sum\sqrt{p q}<1$ by strict Cauchy–Schwarz, as does each against the independent law.

At least $0.6m$ true pairs are completely observed. A different phase vector on the same matching differs on at least $0.3m$ of these. For a different matching, greedily select at least $0.2m$ complete true pairs with no two endpoints connected by an alternative edge anywhere in the selected group. Each choice rules out at most two other pairs, and no edge is shared. The alternative marginal on the selected endpoints is independent uniform-input output. Thus in both cases the full affinity is exponentially small by projection and multiplication on independent pairs. A likelihood comparison errs with probability at most the affinity. Choose the phase rate small enough to take a union bound, including the polynomial matching factor. This is uniform in the choice of $E$ for each experiment.

The mate of $i$ lies in $E$ with probability $|E|/(n-1)$. With the true matching and phase, if the mate is observed the posterior third coefficient at $i$ has modulus $\tau/2$ times that of the observed mate's coarse offset law. The mean is positive by template six. Decode first, then use the same bounded predictor, losing exponentially little.

With all coarse frames, decode the matching and phases again. Test the conditional permutation likelihood against uniform permutations given the frames and decoded parameters. With correct parameters the log likelihood is a sum of independent bounded pair scores, with strictly positive mean uniform in the phase. Indeed in template six the individual rows have different third coefficients. The pair's joint center distribution given the two assigned rows therefore varies with the permutations. Consequently the conditional permutation law is not uniform on a set of positive probability. Bounded differences and the decoder estimate give exponentially small true error at a small positive linear threshold. Under the null, for each fixed coarse frame the selected likelihood has mean one, giving exponentially small false positives. The pinned divergence bound follows by data processing from the pointwise input density bound $(1+\tau)^m$.

Thus in the optimal relaxation even matching every small linear projection, reversing observed and held sites, or repeating observations cannot force a low harmonic. A proof using one of those steps must use additional structure of separated codes.
