# Many partners within a narrow range of distances

[PARTNERS](../../2026-12-27_move99-configuration-entropy/PARTNERS.md) paid for each surviving pair by its largest possible weight. We can pay for a fractional power of the number of pairs instead. At vanishing deficit we change the **lower** kernel to select the cheaper end of the range for one-step differences. This bypasses the need to control both tails of the unchanged kernel.

## Statement for arbitrary codes

Let $C$ be a separated code of length $n$, $M=|C|$, $\Delta=\log(T^n/M)$ and $T=\vartheta(C_7)$. Fix any $k$ positions with $k\to\infty$. Count partners with **no distance three anywhere** and all distance twos inside the chosen block. Let $i,j$ count ones and twos inside, $h$ ones outside. Except for an $e^{-\Omega(k)}$ fraction of centers, each word has more than the indicated number of distinct partners in the original code.

| Assumption | Count | Further restrictions |
|---|---:|---|
| $\Delta\le .018k$ | $2.0054^k$ | $i+h\ge .027k,\ j\ge .044k$ |
| $k=n,\ M^{1/n}\ge 3.258858884$ | $2.0061^n$ | $i\ge .027n,\ j\ge .044n$ |
| $\Delta=o(k)$ | $2.18363^k$ | $i+h\ge .062k,\ i\le .483435k,\ .21514k\le j\le .365k$ (upper $.345k$ if $k=n$) |

The exceptions may depend on the block. The second line is conditional on actual size at that length. The last line with $k=n$ strengthens [G129](../G129.md#one-distance-type-and-a-minimum-degree) as described below. No upper or lower capacity bound changes.

## Common estimates

Let $A,B$ be the distance-one and distance-two matrices. Write $q=\cos(\pi/7)$, $u=1/(2q)$, $w=1+2u=7/T$, $P=I+uA$, $d=4q-2$, $e=2(1-q)$,
$$
 Q(z)=(1-dz)I+(u-ez)A+zB,\qquad Q=Q(t),\qquad t=(1+2u\cos(4\pi/7))/T .
$$
Direct Fourier evaluation gives $Q_{xy}=(1+2u\cos(2\pi(x-y)/7))/T$. The eigenvalues of $Q(z)$ are those of $P$ multiplied by $1-z(2-2\cos(2\pi r/7))/u$ at mode $r$. Modes $\pm3$ vanish identically. On the others the multipliers stay in $[-1,1]$ for $0\le z\le2t$ and in $[0,1]$ through $t$.

For a subset $S$ of centers use the sum over ordered pairs in $S^2$ divided by $|S|$. A matrix $H$ denotes its tensor on the block with $P$ outside. Each $Q(z)$ costs at most one in this normalization, even past the positive semidefinite endpoint, by the multiplier comparison on tensor products and $P^{\otimes n}[C,C]=I$. If $H$ is positive semidefinite with constant row sum $s$, the constant Fourier term gives a lower bound
$$
 (|S|/M)e^{-\Delta}(s/w)^k .
$$

To bound the part with $i+h<\alpha k$ for $H=aI+bA+cB$, replace $b$ by $x$ and exterior $u$ by $1/2$. If $b/x\ge2u$, the penalty is at most $(b/x)^{\alpha k}$. The changed sum is at most $(a+\sqrt2 c)^k$ provided
$$
 a\ge 2c+x^2/(4c),\qquad a\ge 2x+(2-\sqrt2)c.
$$
Indeed the changed factor is a sum of outer products of translates of $(\sqrt c,x/(2\sqrt c),\sqrt c)$ on consecutive triples and a nonnegative diagonal. This improves the sufficient condition in [PATH](../../2026-12-27_move99-configuration-entropy/PATH.md). Its replacement $(a+\sqrt2 c)I+(x+c)A$ has the nonnegative edge decomposition by the second inequality. Expand all other factors into nonnegative outer products and replace one site at a time using the following sharp inequality for nonnegative $v$,
$$
 v^T(B-A)v\le\sqrt2\,v^Tv.
$$
After all replacements only diagonal pairs survive.

### Why the adjacency coefficient can fall from $\sqrt2$ to one

Maximize the Rayleigh quotient of $B-A$ on the nonnegative unit sphere. The value is strictly below two because equality for $B$ alone forces a constant vector, which pays a positive adjacency cost. The support cannot contain three consecutive letters. Otherwise perturb those three by $\pm\epsilon(1,-1,1)$, leaving all other entries unchanged. Both signs are feasible before normalization. The perturbation has Rayleigh quotient two on the principal triple, so the sum of the two perturbed numerators exceeds the old quotient times the sum of their squared norms. One sign improves.

Thus the cyclic gaps between occupied letters contain no neighboring ones, so at most four letters occur. On at most three letters discard $-A$ and use the three-vertex path bound. For four letters, the gaps up to rotation and reflection are $(1,2,1,3)$ or $(1,2,2,2)$. The former has only one distance-two edge. In the latter, $B-A$ on the support is a four-cycle with three positive edges and one negative edge. Its square is $2I$ by cancellation of the two opposite paths. This proves the inequality. The coefficient one is necessary because reducing it would increase the quotient of the positive vector $(1,1+\sqrt2,1+\sqrt2,1)$ along the positive path of the signed cycle. The old transfer of adjacent mass used a constant two-by-two block and missed this cancellation.

## Positive deficit

Take $(a,b,c)=(.82990580,.65713369,.29825100)$, $p=13/20$, $Y=.315P+.685Q$. The [rational checks](../checks/degree.py) verify
$$
 H\succeq0,\qquad H_{xy}\le (Y_{xy})^p,\qquad
 m=(a+2b+2c)e^{-.018}/w>2.0054^{1-p}.
$$
At the rate in the second line replace $m$ by $(a+2b+2c)3.258858884/7>2.0061^{1-p}$. Exterior entries are in $[0,1]$ so the same power comparison works outside. The low-one bound with $x=.3275,\alpha=.027$ has base strictly below the smaller $m$. For $j<.044k$ compare against $Q(.12)$. With $E=\max(a/(1-.12d),b/(u-.12e))<c/.12$ this costs at most
$$
 (E^{.956}(c/.12)^{.044})^k<m^k
$$
with strict base slack.

Take $S$ to be all centers with at most $R^k$ qualifying partners at the claimed base $R$. The good part has at most $|S|R^k$ ordered pairs. By Hölder its normalized sum is at most $R^{(1-p)k}$ since the normalized $Y$ sum is at most one. Adding the two discarded parts and comparing with $(|S|/M)m^k$ proves the exponential exception estimate.

## At the Lovász rate

Now $(a,b,c)=(1-dt,u-et,t)$. Use $x=.251,\alpha=.062$ for low ones, giving exponential decay. For fractions $I_1=i/k,J=j/k$, all pairs away from any fixed neighborhood of
$$
 J=dt-(dt-et a/b)I_1
$$
have exponentially small normalized $Q$ mass. In fact the derivative at $t$ of the log entry per block position is $J/t-d(1-I_1-J)/a-eI_1/b$. On each tail it has fixed sign and magnitude bounded away from zero, so a sufficiently small step to $t\pm\eta$ increases the entries exponentially, uniformly by compactness. The upper comparison works on both sides.

For $0\le I_1\le .483435$ the line gives $.21514<J<.365$. When $k=n$ the surviving pairs have $I_1\ge .062$, tightening the upper bound to $.345$. The entry cost on the line
$$
 -(1-I_1-J)\log a-I_1\log b-J\log t
$$
is affine and exceeds $\log(2.18363)$ on the whole interval $[0,.483435]$. These strict tests persist in a sufficiently small fixed neighborhood. Exterior weights only decrease entries.

It remains to select this interval. For small $z>0$ the lower kernel $H=Q-zA$ is positive semidefinite. Indeed the missing Fourier modes $\pm2,\pm3$ have negative adjacency eigenvalues and the others had strictly positive $Q$ eigenvalues. Entries remain nonnegative. Its normalized lower estimate uses the factor $(1-2z/w)^k$. Above the cutoff the normalized upper estimate is $(1-z/b)^{.483435k}$ by comparison with $Q$. The latter base is smaller for sufficiently small $z$ since $2b/w<.483435$. Choose $z$ so small that $1-2z/w$ also exceeds every discarded base and the good-entry base multiplied by $2.18363$. Apply the same exceptional-subset argument as before, now with $\Delta=o(k)$.

## A narrower exact equality test

For $k=n$ on a theta-rate sequence, the qualifying $Q$ mass on the full code is at least $e^{-o(n)}$. Indeed its lower exponential rate is at least $\log(1-2z/w)$ for every sufficiently small fixed $z$, by the preceding comparison with $H$. Take $z$ down to zero after the rate limit. Split into polynomially many types and prune below half the selected average degree as in G129. Thus in the G129 equivalence we can require
$$
 .062\le i/n\le .483435,\qquad .21514\le j/n\le .345,
 \qquad \min_x\deg_{i,j}(x)>2.18363^n .
$$
Here the criterion is existence along unbounded lengths with weighted minimum degree $e^{-o(n)}$. The converse follows from G129 without any assumption about how the code was constructed.

An attempted two-step upper bound maximized the intermediate weight separately for every pair of endpoints. Its support per coordinate lies in a proper subgraph of the cycle, so one bipartition class already carries at least half the convolution weight. On a product of coordinates these choices realize at least $2^{-n}$ times the convolution. The uniform endpoint sum then has row sum at least $(w^2/2)^n>w^n$. A pointwise envelope paid for by this row sum cannot contract. Any improvement must retain consistency of the intermediate choices across endpoints or price endpoints differently.

## A control that defeated the older test

Retain also the line test with absolute tolerance $.0001$ for $J-dt+(dt-et a/b)I_1$. The proof above already permits this. At $k=n$ the new count **with this test** excludes both the [B89 regular construction and the ten-word control](../../2026-12-27_move99-configuration-entropy/CROSS.md), even with adaptive continuations. The count alone has no such conclusion here.

Use the positive semidefinite circulant $K$ with entries $(1,.735,.368,0)$ at distances zero through three. On a retained pair its tensor entry is at least
$$
 \exp(-.308 i-j)\ge\exp(-.3642n)>.6947^n
$$
since $.30797<dt-et a/b<.308$ and $dt+.00013<.3642$. For either of the two specific block codes of length $r$ the restricted tensor has norm below $(2.18\cdot .6947)^r$. The checker verifies positivity on all Fourier modes and uses positive vectors obtained from the all-ones vector by one multiplication on the 367 words and five on the ten words. A coordinatewise upper bound on the resulting ratios suffices by diagonal conjugation and the row sum bound.

At each node choose either block, in any remaining coordinates common to that node, with reflections, translations, permutations and arbitrary deletions. Descendants may make fresh choices depending on the entire prefix, with total length fixed. To bound the norm, use a unit-vector Gram realization of $K$. For each child, the sum of outer products of its continuation vectors is bounded above by the inductive norm bound times identity on the remaining coordinates. Tensor with that child's prefix projector and sum. The sum of prefix projectors has norm equal to that of the restricted block Gram matrix. This proves the same bound to power $n$ on the full tree.

An arbitrary subset, even of a union of $e^{o(n)}$ such trees, has average retained degree at most $2.18^n e^{o(n)}$ by adding the frame bounds and testing the all-ones vector. Up to $o(n)$ free guard positions in a common layout cost at most $7^{o(n)}$ by grouping by their contents. This covers the two shifted sides and type restrictions in B89. It leaves open genuinely different blocks. In particular a universal extension with this same norm bound is impossible to infer from the two checks.

## Verification and scope

Run the following from the campaign directory.

~~~bash
python3 -I -B checks/degree.py
~~~

The rational tests use the cubic for $\cos(\pi/7)$, alternating exponential bounds, positive partial sums for $\log x=2\operatorname{atanh}((x-1)/(x+1))$ at $x>1$, and a geometric upper bound on the exponential tail starting at order two. The product arguments apply to arbitrary actual codes, including thinning or padding when the deficit hypothesis still holds. The fractional-power argument generalizes given the two kernel certificates. The signed four-cycle, trigonometric constants and cutoffs use the seven-cycle specifically. No numerical threshold is transferred to pentagon, keyed flat, W32.3 or Haemers controls.

## Why one combined distance price fails

The extension of the frame estimate to every separated code is false. On the independent triple $\{0,2,4\}$ the norm is $1+.368\sqrt2>2.18363\cdot .6947$. Its powers have no one-step differences at all.

Even optimizing an exponential weight on the line alone cannot resolve this. Let $p=dt$, $g=t(d-ea/b)$ in endpoint notation. Price pairs without threes by $\exp[-s(j+g i)]$ for any real $s$. On the target line the price is $\exp(-s p n)$. The triple forces an operator bound per site at least $1+\sqrt2 e^{-s}$. Thus the smallest degree base obtainable by dividing this bound by the target price is at least
$$
 \inf_s e^{sp}(1+\sqrt2 e^{-s})
 =\exp(h(p)+p\log(2)/2)>2.185,
$$
by differentiation and the binary entropy $h$ in nats. The last check uses $.364<p<.5$. Taking an interval containing the line does not help that comparison. A successful bound needs to use the separation of ones and twos or additional structure of the code before paying for the norm.
