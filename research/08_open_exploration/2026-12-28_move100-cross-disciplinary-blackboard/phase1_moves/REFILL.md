# Puncture and refill across copies

[B163](STARS.md) tested local prices for selective deletion. Change the operation. Remove a whole column in each copy and allow a **single joint encoding** to refill those columns, keeping the total length. The choice of column may vary by copy. No auxiliary tag identifying the choices is available. This is a different question from selective erasure with survivors.

Let $W$ be any separated full code of size $M$ and length $n\ge1$. Let $H_i$ be the graph on sources in which distinct words are adjacent if confusable off column $i$. Write $C=C_7$. A list $i_1,\ldots,i_b$ allows precisely
$$
 \alpha\left(C^{\boxtimes b}\boxtimes\mathop{\boxtimes}_{j=1}^b H_{i_j}\right)
$$
words. Indeed choose the punctured sources and arbitrary fresh letters. Distinct source tuples representing the same exterior are confusable there, so an independent set never double-counts a resulting word. Reinstalling the old letters gives $M^b$.

## Exact alternatives

**Every** such list has optimum $M^b$ iff there is one graph spectral point $f$ with
$$ f(C) f(H_i)=M\qquad\text{for every }i. $$
Use the [Zuiddam spectrum](https://arxiv.org/abs/1807.00169), in particular the minimum formula for Shannon capacity. In the absence of a gain, the disjoint union of all $C\boxtimes H_i$ has independence number $(nM)^b$ in its $b$th power by distributivity and additivity on components. A minimizing point must attain equality on every summand since each already contains the diagonal independent set. Conversely that point bounds every list by multiplicativity. The union is a proof device. A strict excess in a power gives an improved **individual** list.

There is also a price version. Allow $a$ fresh letters for $b$ punctures, for all nonnegative $a,b$. Charge the target $r^a(M/r)^b$ for $r>0$. No strict excess in any product iff the same simultaneous certificate exists with $f(C)=r$. To see necessity take a disjoint union of $u$ copies of $C$ and $v$ copies of each $H_i$ for positive integers $u,v$. The hypothesized product bounds give capacity at most $ur+vnM/r$ by expansion. Thus a minimizing point satisfies
$$x+(v/u)\sum_i f(H_i)\le r+(v/u)nM/r,\qquad x=f(C).$$
Pass to a convergent subsequence of points as $v/u\to r^2/(nM)$ by compactness. The left side in the limit is at least $x+r^2/x\ge 2r$ by the diagonal. Equality gives the claim. Pure fresh powers are included, so at $r<T$ a price violation could merely reflect $\Theta(C)>r$. A length-changing excess need not improve the original rate unless the price is chosen accordingly.

## A flat region in every power

For a simultaneous certificate put $x=f(C)$ and let $p_i$ be the empirical column laws. On $k$ copies take any list of columns, independently rotate the letters, and write $P$ for the product of the resulting laws. For every set $A$ of label tuples,
$$
 x^k P(A)\le f(C^{\boxtimes k}[A]).
$$
Simply restrict the diagonal independent set to those labels. It has size $M^k P(A)$ and the exterior factors cost $(M/x)^k$. In particular if $A$ maps to $C^{\boxtimes l}$ preserving separation then $P(A)\le x^{l-k}$. A violation gives a concrete length-changing construction by retaining exactly those tuples and replacing their labels by their images.

The [probabilistic refinement of Vrana, Theorems 1.1 and 1.2](https://arxiv.org/abs/1903.01857) consequently has maximum $k\log x$ at every such $P$. In fact take exact type classes for $P$ on $N$ blocks, along multiples of a denominator. Their probability is inverse polynomial or larger, so the preceding bound on $kN$ letters gives the full exponent. Concavity gives the maximum on the convex hull as well.

If even one column is nonuniform, its seven rotations form an invertible circulant. A nontrivial vanishing Fourier coefficient would make its rational coefficient polynomial divisible by $1+z+\cdots+z^6$, forcing uniformity. Taking tensor powers yields $7^k$ linearly independent laws averaging to uniform. Their convex hull contains a neighborhood of uniform in the entire probability simplex for **every** $k$. No uniform lower bound on these radii is implied. The independent check also obtained the simultaneous price certificate and the tensor neighborhood.

## A concrete test and its limitation

The [367 code](STARS.md) has first column counts $(55,52,53,52,55,50,50)$. The adjacent pair of mass $107/367$ forces $x\le367/107<7/2$ since the induced graph is complete. Thus fractional clique cover cannot certify even the balanced problem. Lovász theta cannot either by the [Bessel argument](STARS.md#why-an-orthogonal-certificate-also-fails-near-the-endpoint) with $r=T$. More directly, theta equality on the exterior would supply exactly the forbidden unit vectors by the orthonormal representation formula.

Neither exclusion covers all spectral points. Even on the 367 example the simultaneous test is undecided. Covering $A$ by cliques will never violate the displayed bound when all adjacent masses are at most $1/x$, since each clique lies in a product of adjacent pairs. This remains true for fractional covers. A useful compression must exploit separation beyond this cover argument. Moreover a balanced gain on a fixed code improves its own rate only. To infer a strict upper gap one would need, for example, a uniform exponential gain per original letter on all codes approaching $T$. The prime-cycle rotation argument applies also to five letters, where optimal square codes can have uniform columns. No assertion of rigidity for arbitrary spectral points or other control graphs is used.

## The exponential gain on arbitrary cuts

Replace a single column by any cut $S$ from a nonempty finite menu. Let $H_S$ record confusability off $S$, and $G_S=C^{\boxtimes |S|}\boxtimes H_S$. The supremum over lists of the logarithmic gain per copy is
$$
 \sup_{b,S_1,\dots,S_b}\frac1b\log\frac{\alpha(\boxtimes_j G_{S_j})}{M^b}
 =\min_f\max_S\log\frac{f(G_S)}M.
$$
Indeed repeat a list and use Zuiddam to replace its independence number by capacity in the supremum. This gives the supremum over rational frequency vectors of the minimum weighted average of the log ratios. Pass to all frequencies by continuity on compact sets. The set of attainable log-ratio vectors plus the nonnegative orthant is closed and convex. Closedness follows by compactness. For convexity mix the probabilistic refinements linearly, which preserves Vrana's four axioms and thus gives a spectral point whose log values, obtained by maximizing over distributions, are bounded above by the mixed log values. Separate any constant vector below the right side from this upper set. The separating normal has nonnegative coefficients because of the orthant, hence normalizes to a frequency vector proving the reverse inequality.

For singleton cuts each gain per copy is bounded by $\log 7$ since $H_i$ has only $M$ vertices. An order-$n$ gain would require macroscopic cuts. Including the entire word trivially gives $n\log\Theta(C)-\log M$, the original problem. Even with only proper cuts, for a sequence already approaching $T$ the theta point bounds every log ratio by $n\log T-\log M=o(n)$ using the exterior map. A contradiction would have to use real structure of that sequence.
