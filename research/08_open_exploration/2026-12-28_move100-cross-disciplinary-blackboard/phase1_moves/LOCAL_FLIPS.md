# Recovering a code from local changes of direction

[Diamond](DIAMOND.md) shows that horizontal and vertical pairs can disagree. [Peak masks](PEAK_MASKS.md) permits imitations with almost perfect list statistics. Instead of imposing all overlaps exactly, give a local cost to **changes of the available neighbor**. This tests what happens even when a previously unavailable move appears. [G196](../G196.md#adjudication) and [finite checks](../checks/local_flips.py).

## A finite local score with an exact extraction

Take any set S of occupied outputs in the n-dimensional heptagon torus. Require at most one occupied neighbor per axis at each occupied point, counting both cyclic directions. Use **all** such edges. For $z\in S$ let $f_j(z)\in\{-1,0,1\}$ denote the step to that neighbor on j, zero if absent. Put
$$
 u(z)=\#\{j:f_j(z)=0\},\qquad
 s_j(z)=\#\{i\ne j:f_i(z)\ne0,\ f_j(z+f_i(z)e_i)\ne f_j(z)\}.
$$
Everything below the sum in
$$
 W(S)=\sum_{z\in S}\left[1-u(z)-\sum_j\left(\frac{2^{s_j(z)+1}-1}{s_j(z)+1}-1\right)\right]
$$
is determined within graph distance two. Write $A_n=\alpha(C_7^{\boxtimes n})$. Then
$$
 W(S)\le 2^n\#\{\text{full binary boxes contained in S}\}\le 2^n A_n,
 \qquad
 \boxed{\sup_n\left(2^{-n}\max_S W(S)\right)^{1/n}=\Theta(C_7).}
$$
Extract by keeping every full box. They are disjoint since at any common vertex the neighbors would determine the same box. They have no edges to the rest of S, so deleting the other points can only improve the total score. In particular the finite maximum divided by $2^n$ equals the largest packing with no edges between different boxes. This extra condition excludes pairs with a single distance-two separation and no distance three.

For the capacity converse, take b blocks over any K-word code of length l and retain index strings summing to zero modulo K. The $K^{b-1}$ words separate in at least two blocks. Their boxes have no cross edges, every vertex scores one and the root tends to $K^{1/l}$. This is a relaxation for constructing or bounding packings, with no numerical improvement yet.

## Extension of a face

For a uniform z in nonempty S and an independent uniform m-subset I of axes let $F_m$ be the probability that z belongs to a full binary m-face in S with exactly those varying axes. Such faces are products of adjacent pairs, with the other coordinates fixed. $F_0=1$ and for each I the faces are disjoint. In particular
$$
 F_m|S|\le7^{n-m}2^m A_m. \tag{1}
$$
For fixed I and $j\notin I$, such a face extends along j exactly when $f_j$ on it is constant nonzero. Sufficiency uses that all translated vertices are occupied. In an earlier formulation with arbitrary partial matchings this failed: on a square keep the bottom and both vertical edges, omitting the top. The vertical signs agree on the bottom but there is no matched square. The induced-edge condition resolves this.

On the m-face let $s_j(I,z)$ count only changes along I. For a nonempty fiber of $f_j$ of relative size p the mean of $s_j(I,z)$ on the fiber is at least $\log_2(1/p)$. Indeed an r-point subset of the binary cube has average internal degree at most $\log_2 r$: split by a bit, use induction on each side and bound crossing edges by the smaller size. The required binary entropy bound follows by concavity from 0, 1/2 and 1. Jensen therefore gives
$$
 \mathbb E_{\rm face}(2^{s_j(I,z)}-1)\ge \#\{\text{nonempty fibers}\}-1 .
$$
This charges every nonconstant direction. Constant zero costs one through u. Averaging first within faces and then over uniform j and uniform I avoiding j, and dropping the face indicator on the nonnegative costs, gives
$$
 F_m-F_{m+1}\le\frac1n\mathbb E_z\left[u(z)+
 \sum_j\sum_{r=1}^{\min(m,s_j(z))}
 \binom{s_j(z)}r\frac{\binom mr}{\binom{n-1}r}\right]. \tag{2}
$$
Indeed each r-subset of change directions must lie inside I. Summing from zero to $n-1$ replaces the binomial ratio divided by n by $1/(r+1)$. Integrate $(1+x)^{s_j}-1$ from zero to one to obtain $W(S)\le |S|F_n$.

For any fixed $0<p<1$ and $m=\lfloor pn\rfloor$, (2) also yields
$$
 F_m\ge1-\frac mn\mathbb E_z\left[u(z)+\sum_j((1+p)^{s_j(z)}-1)\right].
$$
This follows since $(m-1)/(n-1)\le p$ when $n>1$. Thus small mean costs at every fixed base below two suffice at the exponential scale by (1) and then $p\uparrow1$.

## A second extraction when every point can have missing neighbors

Let $K=\max_z[u(z)+\sum_j(2^{s_j(z)}-1)]$. Every inclusion-maximal face omits at most K axes: sum the failed-extension charges over its omitted directions and average on that face. Thus if $K=o(n)$, the largest attainable root of $|S|/2^n$ remains exactly capacity. Indeed each point belongs to such a face. Choose the same omitted set of size $k\le K$ on at least $|S|/\sum_{i\le K}\binom ni$ points. Apply the count in (1) for this fixed choice. The binomial sum and $7^k$ are subexponential. This gives a code in $n-k$ uses even if there are no full n-boxes.

In particular if u is uniformly sublinear and the **total** number of changes $\sum_j s_j$ is at most $(1-\epsilon)\log_2 n$ everywhere, this conclusion holds since $\sum_j(2^{s_j}-1)\le2^{\sum_j s_j}-1$. It also covers many more changes when spread among the directions.

## Why counting only broken squares fails

For **any** $T<R<7/2$ there are sets satisfying the neighbor restriction with $|S|=(1-o(1))2^n\lfloor R^n\rfloor$, at most a constant number of missing directions at each point, at most a constant number of ordered changes from **already available** directions at each point, and exponentially small *average total* changes. This would contradict Lovász if the cost ignored newly available directions or used only the average total.

Choose $\lfloor R^n\rfloor$ independently translated binary boxes. Keep the points of each box at Hamming distance at least two from every other box. Each point then knows a unique owner and all occupied neighbors are internal. A fixed point is within Hamming distance three of a random box with probability at most $O(n^3)(2/7)^n$. By a union bound over $7^n$ points and tuples of boxes, some constant L with $7(2R/7)^L<1$ bounds the number of nearby boxes everywhere with high probability. Also the expected fraction of original point incidences with another box within distance three is at most $O(n^3)(2R/7)^n$, and is exponentially small with high probability by Markov. All other incidences survive with all moves and zero changes.

For a retained z a missing direction must step closer to another box at distance two, hence at most $2L$ such directions. For two available directions i,j the only possible change is loss of the opposite corner. That corner must be within distance one of a different box at distance two or three from z. If at distance three, both directions must lie among its three mismatches. If at distance two, correcting either mismatch in one step would already remove the corresponding immediate neighbor, impossible. Thus at most $6L$ ordered changes start from available directions. The count does not control changes from zero to nonzero. The previous extraction shows some individual vertices must have large such costs.

The arguments extend to the pentagon with its own root and D, including keyed powers by the checksum construction. They depend on a product of adjacent pairs and do not impose a line model on W32.3 or the Haemers graph.

## What harmonic recovery gives the decoder

The [rotating phase](ROTATING_PHASE.md) obstruction assumes that a change of coordinates preserves observations. Here we distinguish access to a whole field from access to one channel output. Take degree $\ell$ on the ordinary sphere and seven equally spaced equatorial positions. By the [spherical harmonic formula](https://dlmf.nist.gov/14.30#E1) the azimuthal orders m restrict to multiples of $e^{2\pi i mx/7}$. The multiplier is nonzero exactly when $\ell-|m|$ is even, since the Legendre polynomial contains every power of its parity down to zero or one and we evaluate its order-$|m|$ derivative at zero.

At degree seven the orders $\pm1,\pm3,\pm5,\pm7$ cover all residues. Degree six already suffices and is minimal for a single equatorial degree. Full complex moments thus recover arbitrary seven weights and all lower moments by Fourier inversion. Complement weights follow by subtraction. Even the two-output footprint of each symbol has invertible convolution, with multipliers $1+e^{2\pi i k/7}$. A single received output supplies neither that whole footprint nor its moments.

There is a sharp distinction between harmonic degree and number of time slots involved. Take all words over $\{0,2\}$ of odd weight (number of twos), plus $6^n$. This is a code. Switch to even weight retaining the anchor. Now exactly one pair collides, $0^n$ and $6^n$. Every proper coordinate projection with multiplicities agrees, since a forgotten bit pairs the two parities. Thus **all** proper marginal harmonics agree, even for the summed output footprints by linearity. The difference of the input counts up to sign is $(\delta_0-\delta_2)^{\otimes n}$, supported in frequency exactly where all n frequencies are nonzero. This separates feasibility, with no claim of an exponential rate gap. In contrast the local score queries membership conditional on all other coordinates, retaining these interactions.
