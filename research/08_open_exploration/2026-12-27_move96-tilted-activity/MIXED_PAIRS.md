# A necessary pair pattern in high-rate classical C₇ codes

An entry of Lee distance $j$ means that the difference of the two letters is $\pm j\pmod 7$. Take $n\ge1$ and $M\ge1$. We count **pairs having both a distance-one coordinate and a distance-two coordinate, with no distance-three coordinate**. Zeros are allowed elsewhere.

The [Stage 39 audit](../../05_exact_theta_stages/stage39_residual_frontier/phase3_audit/AUDIT_A_PROOFS_OPUS55.md#L60) distinguished a relaxation with no distance-one coordinate in any occupied pair. Here we allow arbitrary distance-one differences whenever even one coordinate has distance three. The claim is for actual sets, using their simultaneous fibers. B51's two-point relaxation supplies no such fibers.

## The bound

Put $x=2\cos(\pi/7)$, $a=1/(1+x)$, $b=x-1$ and
$$R=\frac{7(1+\sqrt{2}a)}{1+2b+2a}=3.174847921341\ldots.$$

**Theorem.** Every classical independent set of $M$ words in $C_7^{\boxtimes n}$ has at least $M/R^n-1$ partners of the specified kind per word **on average**. In particular, avoiding these pairs caps the root rate at $R$, strictly below the integrated Lean lower bound. This is a restriction on the anatomy of good codes. It supplies no upper bound of $R$ for unrestricted codes.

**Proof.** It suffices to bound the size of a set $S$ in which each pair either has some distance three or uses only distances zero and two. Indeed, on any classical code make a graph whose edges are the specified pairs. An independent subset of this auxiliary graph has precisely the stated property because a classical code already excludes pairs using only zero and one. If $|S|\le R^n$, the average-degree inequality $M/(1+\bar d)\le\alpha$ gives the theorem. This inequality follows by selecting vertices preceding all their neighbors in a uniform random ordering, then applying Jensen.

Write $A,T$ for the distance-one and distance-two adjacency matrices on seven letters. Consider
$$K=I+bA+aT,\qquad L=I+aT.$$
We have $T=A^2-2I$ and $x^3-x^2-2x+1=0$. The adjacency eigenvalues are $2,x^2-2,y=1+x-x^2,-x$ with the last three repeated twice. Thus
$$K=a(A+xI)(A-yI)\succeq0,$$
since $-x,y$ are the two smallest distinct eigenvalues. Its row sum is $\sigma=1+2b+2a$. The restrictions of $K^{\otimes n}$ and $L^{\otimes n}$ to $S$ coincide. A distance-three coordinate zeros both products and on all remaining pairs the factors agree.

For any nonnegative vector $p$ supported on $S$ we claim
$$p^T L^{\otimes n}p\le(1+\sqrt 2 a)^n\|p\|_2^2.$$
The zero-coordinate case is equality. Split $p$ by first letter into tail vectors $p_i$. Use
$$L=(1-2a)I+a\sum_{i\in\mathbb Z_7}(e_i+e_{i+2})(e_i+e_{i+2})^T$$
to expand $L^{\otimes(n-1)}=\sum_v vv^T$ with nonnegative $v$. Any two words in one such support differ only by zero or two in every coordinate. For a fixed $v$, set $w_i=v^Tp_i$. Adjacent first letters in the support of $w$ would exhibit a forbidden pair in $S$. Thus at most three first letters occur. On those letters $T$ is a subgraph of the three-vertex path, with spectral radius at most $\sqrt2$. It follows that
$$p^T L^{\otimes n}p=\sum_v w^TLw
\le(1+\sqrt2 a)\sum_i p_i^T L^{\otimes(n-1)}p_i.$$
Every first-letter fiber inherits the hypothesis, so induction proves the claim. Taking $p$ uniform on $S$ and retaining the constant eigenvector of $K^{\otimes n}$ yields
$$(\sigma/7)^n\le p^T K^{\otimes n}p=p^T L^{\otimes n}p\le (1+\sqrt2 a)^n/|S|.$$
This finishes the proof.

## Localizing all two-step differences

Let $C$ be a classical code, $\theta=\vartheta(C_7)$ and $J\subseteq[n]$ with $|J|=k$. On $C$ form the graph $G_J$ of the specified mixed pairs whose **entire set of distance-two coordinates lies in $J$**. Distance-one coordinates can occur anywhere. The same pair can occur in several graphs if the sets overlap.

**Localized bound.** For every $J$,
$$\alpha(G_J)\le R^k\theta^{n-k}.$$

**Proof.** Write $P=I+A/x$. Its least eigenvalue is zero and its row sum is $7/\theta$. Use $K$ on $J$ and $P$ on the complement to form a positive semidefinite tensor $B$. For $S$ independent in $G_J$, its indicator $f$ satisfies
$$|S|^2(\sigma/7)^k\theta^{-(n-k)}\le f^TBf$$
by the constant mode. A surviving off-diagonal entry has no three-step difference and all two-step differences in $J$. At least one two-step difference occurs by classical independence. Any one-step difference would now be an edge of $G_J$. Thus the two words agree off $J$ and use only zero and two on $J$.

Group $S$ by the exact word off $J$. Each projected fiber is a classical code avoiding mixed pairs on $J$. Inside each fiber $B$ agrees with $L^{\otimes k}$, including the zero entries from distance three. The nonnegative fiber inequality above gives $f^TBf\le r^k|S|$, where $r=1+\sqrt2 a$. Combining estimates proves the bound. The endpoints are Lovász at $k=0$ and the original avoidance bound at $k=n$.

**A common subcode.** Fix any family of $q$ sets of size $k$ and an integer $D\ge1$. Repeatedly delete a word with degree below $D$ among survivors in any of these graphs. Assign it to one witnessing $J$. Within each assigned group, every deleted word has at most $D-1$ later neighbors in $G_J$. Reverse-order greedy coloring uses at most $D$ colors. Each color class has size at most $R^k\theta^{n-k}$, so the total number deleted is at most
$$qD R^k\theta^{n-k}.$$
Every remaining word has at least $D$ remaining partners **in each graph simultaneously**.

Set $g=\log(\theta/R)=0.04400215\ldots$ and $d_n=\log(\theta^n/|C|)$. Whenever $k\to\infty$ and $d_n+\log q=o(k)$, take $D=\lfloor e^{(g-\epsilon)k}\rfloor$ for any fixed $0<\epsilon<g$. The fraction removed is at most $e^{-\epsilon k+o(k)}$. At theta rate this applies to any fixed partition into equal positive fractions, and even to disjoint blocks of size $\lceil\sqrt{n(1+d_n)}\rceil$ with a possible leftover. Distinct blocks give distinct partners because each edge needs a two-step difference. The statement does not assert one common subcode for all exponentially many choices of $J$, or a linear Hamming distance for these particular partners.

**Original target, [ruled out in Move 97](../2026-12-27_move97-localized-extraction/AVOIDANCE.md).** For some fixed $\delta,\eta>0$, find a block $|J|\ge\delta n$ and a subcode with no $G_J$ edges retaining at least $e^{-(g-\eta)|J|}$ of the words. If this holds for all sufficiently large codes of root rate above a fixed threshold below theta, it gives $|C|\le\theta^n e^{-\eta\delta n}$ for those codes. Exact optimizers violate this demand for every growing block size. The two-prefix example below fails the common-subcode test as soon as a block misses a mandatory two-step position. B51 permits pair data without simultaneous physical fibers. Here each deletion and each complementary fiber uses the same actual code.

## Why these pairs matter for correlated masks

Suppose a normalized Gram matrix $h$ agrees with $s^{d_H}$ on confusable pairs, $0<s<1$. If $y,y'$ are a specified pair with $j$ distance-two coordinates and $i\ge1$ distance-one coordinates, choose $z$ equal to $y$ except for the midpoints of the distance-two steps. Then
$$|h(z,y)-h(z,y')|=s^j(1-s^i)\ge s^{n-1}(1-s).$$
By Cauchy–Schwarz this is at most the distance between the unit Gram vectors of $y,y'$. The same estimate applies if $j=0$ and $i\ge1$. Consequently every set of identical Gram vectors has size at most $R^n$. The same is true for a ball of radius strictly smaller than $s^{n-1}(1-s)/2$ in Gram-vector distance. **That radius shrinks exponentially.** The count does not imply the constant-angle separation needed for a general correlated-mask obstruction.

## Weighted version

Let $r=1+\sqrt2 a$. For a pair of the specified kind write $h,j$ for the numbers of distances one and two, and $i$ for the first nonzero position in a fixed coordinate order (starting at one). Then
$$\frac{M}{R^n}-1\le\frac1M\sum_{\text{ordered specified pairs}}\left[
\frac{b^h a^j}{r^n}+\mathbf1_{\{h=1,\ \text{first difference is one}\}}\sqrt2\,a^{j+1} r^{i-1-n}
\right].$$

To verify, for any $w\ge0$ first note
$$w^TTw\le\sqrt2\,w^T(I+A)w.$$
Maximize the difference on the simplex and choose a maximizer with smallest support. Transferring mass between adjacent occupied letters is affine because the diagonal and adjacent entries of $T-\sqrt2(I+A)$ coincide. One endpoint would retain the maximum and shrink the support. Hence the support is independent, reducing to the path estimate above.

Apply this one-letter inequality using the same nonnegative decomposition of the tail. Now no restriction on the pair set is required. Iterate on first-letter fibers to get, in quadratic forms on nonnegative vectors,
$$L^{\otimes n}\le r^n I+\sqrt2 a\sum_{i=1}^n r^{i-1}I^{\otimes(i-1)}\otimes A\otimes L^{\otimes(n-i)}.$$
Add $K^{\otimes n}-L^{\otimes n}$ on both sides. Evaluate on the indicator of the code and use the constant-mode lower bound. Only the specified pairs survive off the diagonal. The sum over $i$ sees exactly one distance-one coordinate and requires zeros before it. Divide by $M r^n$ to obtain the claim. Any permutation of the coordinates gives a valid bound.

## Exponentially many partners at linear distance

Suppose $M_n^{1/n}\to m$ along any unbounded sequence of dimensions. The following estimates concern only partners of the specified kind with Hamming distance at least $zn$ as listed below.

| Assumed root rate | $z$ | For all but an exponentially small fraction of the codewords, the number of such partners is eventually at least |
|---|---|---|
| $m\ge3.25884$ | $0.075$ | $1.375^n$ |
| $m=\theta$ | $0.09$ | $1.5905^n$ |

The second row is a **necessary consequence of equality**, without any assumption that finite powers attain theta. The first threshold is below the integrated Lean lower bound.

**Proof.** Let $g=\log(m/R)$ and $H(t)=-t\log t-(1-t)\log(1-t)$. Average the weighted inequality over coordinate permutations. For $h=1$, placing the unique one-step coordinate before all $j$ two-step coordinates, with $l$ coordinates after it, gives mean correction weight
$$C_j=\frac{\sqrt2 a^{j+1}}{n\binom{n-1}j}
\sum_{l=j}^{n-1}\binom lj r^{-l-1}
\le\frac{2^{-j/2}}{n\binom{n-1}j}.$$
The infinite series sums to $(r-1)^{-j-1}$. Also $C_j\le\sqrt2 a^{j+1}/r$ directly.

Use $t=3/40$ for the first row and $t=1/8$ for the second. For $j\le tn$, at most $2^{j+1} n\binom{n-1}j$ possible partners have $h=1$. Hence their entire correction costs $\exp(n[t\log\sqrt2+o(1)])$ at most, with $t\log\sqrt2<g$. For $tn<j\le n/2$, the binomial estimate gives $C_j\le\exp(-n[H(t)+t\log\sqrt2-o(1)])$, uniformly. Above $n/2$ the direct estimate gives decay exponent at least $\tfrac12\log(1/a)$.

For the main weight, the total from distances below $zn$ with $z$ as in the table is at most
$$r^{-n}\sum_{d<zn}\binom nd4^d\le\exp(n[H(z)+z\log4-\log r+o(1)]).$$
This exponent is strictly below $g$. For the remaining pairs the main weight is at most $b^{zn}/r^n$. Since $z\le t$, every discarded close correction has $j\le tn$ and is already covered by the first estimate.

For these choices of $z$, the average number of far partners has lower exponential rate at least
$$\exp\big(g+\min\{\log r-z\log b,\ H(t)+t\log\sqrt2,\ \tfrac12\log(1/a)\}\big).$$
This follows by dividing the remaining weight $\exp(n[g+o(1)])$ or more by the largest remaining weight per pair. The claimed constants are rounded down with strict slack. The [arithmetic check](checks/verify_mixed.py) certifies the comparisons after exponentiation by integer powers.

Finally, choose $m'<m$ sufficiently close to $m$ that the strict comparisons still hold with $m'$ in place of $m$. If at least $\lceil (m')^n\rceil$ words had fewer partners than the stated threshold infinitely often, take exactly that many of them. They form a code of root rate tending to $m'$ with no greater partner counts, contradicting the average estimate. This proves the exceptional-fraction claim.

### A single pair cannot force a constant loss

In fact, among nonnegative Gram representations satisfying the prescribed confusable entries, the maximum possible inner product for **one specified pair** is exactly
$$1-s^{2j}(1-s^i).$$
Here $i,j>0$ are its counts of distance-one and distance-two coordinates. Let $v_w$ be its unit Gram vectors. Use both midpoint words $z,z'$ which agree on the distance-two positions and keep the remaining letters of $y,y'$ respectively. Pairing $v_y-v_{y'}$ with $v_z-v_{z'}$ gives $2s^j(1-s^i)$, while $\|v_z-v_{z'}\|^2=2(1-s^i)$. Cauchy–Schwarz proves the upper bound.

To attain it, rotate and reflect the $j$ distance-two coordinates so the letters in question are 0 and 2. On each such coordinate assign
* $e_0$ to 1, 3 and 6,
* $s e_0+\sqrt{1-s^2}e_1$ to 0 and 2,
* $s e_0+\sqrt{1-s^2}u_i$ to $i=4,5$, with nonnegative unit vectors $u_4,u_5$ in the span of $e_2,e_3$ of inner product $s/(1+s)$.

These are unit vectors and all neighboring inner products equal $s$. Expand their tensor product in the coordinate basis. In each basis component append a separate copy of the remaining-coordinate tensor representation with one-letter vectors $\sqrt s\,e_*+\sqrt{1-s}\,e_l$ for letter $l$.

If the basis component uses $e_1$, inspect its first such position. When the input letter there is 2, first translate the remaining input by $y_{\rm rest}-y'_{\rm rest}$. Two confusable words contributing to that component must have the same letter there, since 0 and 2 are nonadjacent. The translation therefore preserves all required inner products. For $y,y'$ the remaining vectors now agree on every such component. The all-$e_0$ component has squared weight $s^{2j}$ and retains inner product $s^i$ on the remaining letters, giving equality. All features are nonnegative, so sampling a feature uniformly and scaling by the square root of the feature count realizes the required second moment.

This construction depends on the chosen pair. A global obstruction would have to control many pairs at once. The preceding estimates provide the number of pairs that must be accommodated.

### Many partners alone do not force a loss

For $n=10m$, take two prefixes $(0^m,0)$ and $(2^m,1)$, followed by $l=9m-1$ independent letters from $\{0,2,4\}$. This is a classical code of size $2\cdot3^l$. Each word has at least $2^l$ specified partners at Hamming distance at least $m+1$. Indeed switch to the opposite prefix and choose, in each remaining coordinate, any two letters at distance zero or two from the current one. This exceeds the conditional count and distance thresholds above, while the code's root rate tends only to $3^{0.9}$.

Use the preceding sharp two-word construction on the prefixes. On a free coordinate, give each letter the vector $\sqrt s\,e_*+\sqrt{1-s}\,e_{c(i)}$ where $c$ assigns a common label to $\{0,2,4\}$ and distinct new labels to the others. Adjacent letters get different labels. Tensor these with the prefix construction. Every within-group inner product is one and **every** cross-group inner product is $1-s^{2m}(1-s)$. This is simultaneous exponential closeness despite more than enough specified partners. Thus counts and distances alone cannot force constant-angle separation. A proof must use an additional constraint such as the total code rate and the compatibility of many different prefix assignments.

## A uniform near-row deficit

There is also a constant-radius consequence. Suppose $S$ is a classical code without the specified pairs having **exactly one** distance-two coordinate. Write $P=I+A/x$ and $D=(xA-2I)P=T+(x-2/x)A$. For $f=\mathbf1_S$, $f^T P^{\otimes n}f=M$. Replace one $P$ by $D$. By the pair restriction, only pure single-axis distance-two pairs remain. In each fiber at most three points occur and their average degree in $T$ is at most $4/3$. Thus the resulting form is at most $4M/3$.

On the positive eigenspaces of $P$ the ratio of the two eigenvalues is $x\lambda_A-2$. This is $2x-2$ on the constant vector and at least $xy-2=-1-x$ elsewhere. Both operators vanish on the remaining eigenspace. Retain the constant mode of the full tensor and bound the other modes from below. This gives
$$\tfrac43 M\ge (3x-1) M^2/\theta^n-(1+x)M,\qquad M\le\kappa\theta^n,\quad \kappa=\frac{x+7/3}{3x-1}<1.$$
This is a **constant** deficit. It is independent of dimension but disappears under roots.

For the Gram matrices above take $\gamma=1-s^2(1-s)^2/16$. Two entries above $\gamma$ in one row correspond to vectors at mutual distance less than $2\sqrt{2(1-\gamma)}<s(1-s)$. The common-neighbor calculation excludes both confusable pairs and the specified pairs with exactly one distance-two coordinate. Consequently there are at most $\kappa\theta^n$ such entries. In [the bounded-block proof](README.md) one can therefore choose the entrywise power $q$ to grow only linearly with the largest allowed block length for fixed $s$, by requiring $(7/\theta)^{b_0}\gamma^q<(1-\kappa)/2$.

## Controls and scope

The three-letter independent alphabet $\{0,2,4\}$ gives $3^n$ admissible words. Since $R^2>10$, this inequality alone cannot decide whether a ten-word square has a specified pair. An exhaustive origin-pinned check gives nine both for the full restriction and for localization to one prescribed coordinate. Gemini via `agy` independently checked the localized proof and the reverse-order coloring argument using the stated Move 96 fiber inequality. The cube is different, as $R^3<33$. On C₅ the absence of distance three makes avoidance force coordinatewise independent alphabets, of rate two. Both the diagonal square code and the keyed fourth power therefore contain mixed pairs. The C₇ calculation exploits its two distance graphs and does not define an invariant on all graphs. The Haemers and W32.3 controls for the broader method are in the [campaign report](README.md).

The [arithmetic check](checks/verify_mixed.py) verifies the one-letter identities, rational bounds, fiber cases and small controls. The induction above is a written proof. The Codex history reviewer checked the kernel and fiber argument and contributed the weighted refinement. The separate proof reviewer checked the averaged weights, hereditary estimate, rational constants and near-row argument. The two-word construction was checked by direct inner products and exact finite tests.
