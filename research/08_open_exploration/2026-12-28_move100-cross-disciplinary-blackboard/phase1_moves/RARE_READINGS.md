# Nearly certain decoding and large disagreement moments

[Output rank](OUTPUT_RANK.md#partial-readings-give-an-unrestricted-finite-test) bounds a joint moment. [Peak masks](PEAK_MASKS.md) controls list sizes. Neither determines which distances occur inside the rare lists. We address [G199](../G199.md#adjudication) by arranging a prescribed difference between branches and controlling **all signed suffix differences at once**. [Checks](../checks/rare_readings.py).

## Statement

Let q=7 or 5, $D_0=q/2$, $u=1/(2\cos(\pi/q))$, $T=q/(1+2u)$. Choose any $\sqrt q\le R\le\Theta(C_q)$. There is a sequence of separated codes of sizes $M=R^{n+o(n)}$ with the following properties. A mask J reveals $X_i+$ a fair bit modulo q at each of its sites, for X uniform on the code. Let N count compatible words. Draw two independent words from that posterior and let D count disagreements on J. Probabilities and expectations below condition on J.

Take $n=d^2$ with even d tending to infinity. One code per length works simultaneously for every mask sequence with $t_n=|J|/n\to t\in(0,1)$ and
$$
 \max_{0\le j\le d}\left||J\cap[1,jd]|-t_n jd\right|\le n^{4/5}. \tag{1}
$$
This includes a fraction tending to one of masks at each such size by variance at most n and a union bound. Put $h=\log R-t\log D_0$. For **every** fixed $z>0$,
$$
 \lim\frac1n\log\mathbb E[N z^D]
 =\left[\log R+t\log((1+z)/q)\right]_+. \tag{2}
$$
For $0<z\le2u$ this is the minimum possible exponent at that rate, even for just one mask. Indeed the expectation equals M times the projected input energy with kernel $(I+(z/2)A_{C_q})^{\otimes |J|}$ by summing common readings. Identical words give one, and the PSD constant mode gives $M((1+z)/q)^{|J|}$.

For $h\le0$ the same limit holds for $\mathbb E[N^a z^D]$ for **every real a**, including zero. For $h<0$, $\Pr(N=1)\to1$ uniformly away from the transition. Nevertheless at $z=2u$ the exponent is positive whenever
$$
 \log R/\log D_0<t<\log R/\log T.
$$
Thus if $R=T$ is attainable, nearly certain decoding and saturation of the joint moment coexist throughout that interval. No speed of inner rate convergence is required.

## Uniform difference counts

Start with a separated d-code of size $R^{d+o(d)}$. Ensure it has, for every axis, a pair differing only by two there. Insert these pairs greedily with translations avoiding previously inserted pairs (at most $4d\,3^d$ translations forbidden). Delete conflicting original words, at most $2d\,2^d$ since a three-point interval in each axis splits into two cliques. Denote the resulting size by B. At $R=\sqrt q$ use $q^{d/2}$ original words, so $(q^d/B^2)^d=O(1)$ even after deletions. Use repeated pentagon diagonals or a subset of the heptagon triple product.

Use d successive blocks. At every parent independently translate the same labeled d-code uniformly. All $B^d$ leaves are separated at first divergence. Fix a first differing block j, two distinct ordered labels there and a complete signed difference $v\in\mathbb Z_q^{dl}$ on the $l=d-j$ subsequent blocks. The pair count with those specifications has mean
$$
 B^{j-1}\mu,\qquad \mu=B^{2l}q^{-dl}.
$$
For each common parent the two descendant trees are independent. Their cross count Z for v has that single-parent mean $\mu$.

For integer $1\le p\le n$,
$$
 \mathbb E Z^p\le \mu^p(1+Cdp^2 q^d)^{p-1}. \tag{3}
$$
Sample p independent uniform ordered pairs of labeled paths, allowing repetitions. Reveal their translations successively. On each side count initial parent nodes already exposed on the new path, and let a be the smaller count. From the next block onward at least one side has fresh independent uniform translations. The conditional chance of realizing v is at most $q^{-d(l-a)}$. Given previous paths, $\Pr(a\ge i)\le p^2 B^{-2(i-1)}$ for $1\le i\le l$ since both paths must match old prefixes of length $i-1$. Hence $\mathbb E q^{da}\le1+Cdp^2q^d$ by the geometric sum. Iterate, using a=0 on the first pair, and multiply by $B^{2lp}$. This includes l=0.

Using $p=n$ and Markov bounds every Z above by $\mu e^{O(d+\log n)}$ simultaneously with high probability. There are only $e^{O(n)}$ tests including all parents. For the lower bound (3) yields $\Pr(Z\ge\mu/2)\ge 1/[4(1+4Cdq^d)]$ by Cauchy. For $j\ge5$ there are at least $B^4$ independent trials across parents. A binomial lower-tail bound and union over all specifications give simultaneous counts at least $B^{j-1}\mu e^{-O(d+\log n)}$. Fix a realization satisfying both bounds and the [peak list bound](PEAK_MASKS.md#sharp-moment-law), all high probability events.

## Thinning and simultaneous uniqueness

Keep leaves independently with probability $p_0=e^{-n^{9/10}}$. The size is within a factor two of $p_0 B^d$ with high probability. For j with $d(j-1)\ge n^{19/20}$ the ordered pairs for a fixed specification form a matching. The opposite endpoint is determined by the first endpoint, the sibling label and v, and the two classes are disjoint. Their surviving count is binomial with mean at least
$$
 p_0^2 B^{j-1}\mu e^{-O(d+\log n)}=e^{\Omega(n^{19/20})}\ \text{or larger},
$$
since $\mu$ is bounded below. This beats the exponential union bound. Thus the lower estimates survive up to $e^{o(n)}$ even at $R=\sqrt q$. The upper estimates for counts hold by containment.

Before thinning the peak list for (1) is at most
$$
 \exp\left(\max_j\{(d-j)\log B-(|J|-k_j)\log D_0\}+O(d+\log n)\right),\quad k_j=|J\cap[1,jd]|.
$$
This is the prefix estimate in Peak masks. It is $\exp(n[h]_++o(n))$, and at most $e^{O(n^{4/5})}$ whenever $\log B/d\le t_n\log D_0$. For each mask in this latter range let W be the sum over surviving ordered distinct compatible input pairs of $2^{-D}$, counting only pairs equal or adjacent on every read site. Before thinning each word has total outgoing weight at most the peak list, by averaging over its own readings. Thus $\mathbb E W\le p_0^2 B^d e^{O(n^{4/5})}$ and changing one retention bit costs at most $2e^{O(n^{4/5})}$. Bounded differences gives $W\le p_0 B^d/n$ simultaneously for these masks, since the failure bound per mask is $\exp(-e^{\Omega(n)})$. Fix a thinning satisfying all conclusions. Now $\Pr(N>1)\le\mathbb E(N-1)=W/M$.

## The entire distance distribution on the exponential scale

Define $H$ to be binary entropy in nats. For $0\le x\le t$, put
$$
 F(x)=\max_{x/t\le f\le1}\big\{f h+ft[H(x/(ft))-\log2]\big\}
$$
with value zero for the term at $f=x=0$. For every relative open neighborhood of x the liminf of $n^{-1}\log\mathbb E[N\mathbf1_{D/n\text{ in neighborhood}}]$ is at least F(x), interpreting neighborhoods in the ambient real line. The limsup on closed sets is bounded by the supremum of F there, extending F by minus infinity outside $[0,t]$.

Indeed a compatible pair contributes $2^{-D}/M$ to this weighted histogram. At divergence j put $k'=|J|-k_j$ and $f=(d-j)/d$. For exactly s suffix disagreements there are
$$
 \binom{k'}s 2^s q^{dl-k'}
$$
possible signed suffix differences. The factor $2^s$ cancels the reading probability. Apply (3)'s simultaneous count bound, allowing $B^2$ choices of labels and at most d extra disagreements in block j. Up to $e^{o(n)}$ the upper contribution is
$$
 B^{d-j} q^{-k'}\binom{k'}s .
$$
Take subsequences with limiting f and $s/n\to x$, use (1), and sum over polynomially many indices. The identical-word term gives one at zero. For the matching lower bound at any fixed positive f choose j within $o(d)$ of $(1-f)d$ with a hidden site in block j and $d(j-1)\ge n^{19/20}$. A run of r fully observed blocks satisfies $rd(1-t_n)\le2n^{4/5}$ by (1), so even at f=1 the delay after the cutoff is $o(d)$. Use its designated axis pair so that no read position in the divergence block differs. Choose s nearest the desired proportion $x/(ft)$ of the $k'$ suffix sites. Using one label pair gives $B^{d-j-1}$ in place of $B^{d-j}$ before the other subexponential factors. This gives the same exponent. This proves the claims including the endpoints.

Maximizing $F(x)+x\log z$ first over the disagreement proportion and then f proves (2). When $h\le0$ the peak list is subexponential, so all fixed real list powers have exactly the same exponents. When $h>0$ this last inference is unavailable.

## Where the mass comes from

Suppose $h<0$ and $g=\log R+t\log((1+z)/q)>0$. Under reweighting by $N^a z^D$ the distance fraction concentrates exponentially at
$$
 x_* = tz/(1+z).
$$
Indeed f=1 and that proportion uniquely maximize the tilted expression. Under the original reading law shrinking neighborhoods of this fraction have exponent $F(x_*)=g-x_*\log z<0$ (take the length limit before shrinking). At $R=T,z=2u$ this explains how a vanishing probability of ambiguity can carry the full $(1-t)\log T$ exponent. The pentagon realizes it unconditionally. The heptagon statement at T remains conditional.

The proposed contradiction from unique typical decoding alone therefore lacks a step. The construction uses a good inner code at the requested rate. It supplies no new achievable rate. A new upper argument relying on incompatibility across masks must also handle these simultaneous spectra and may need to follow individual pairs as sites change status.

## Reusing the same input and noise across masks

Take any strictly positive function w on the q residues with $w(0)=1$. For uniform X and independent fair signs $\sigma_i$ set
$$
 S=\sum_{x'\in C}\prod_i w(\sigma_i(x'_i-X_i)),\qquad g_s=\log R+\log(q^{-1}\sum_a w(a)^s).
$$
The **same** codes can satisfy for every real $p\ge1$
$$
 \boxed{\lim n^{-1}\log\mathbb E S^p=\max(0,p g_1,g_p).} \tag{4}
$$
Share the full reading $Y=X+\text{bits}$ with sign positive exactly for bit one. Take $w(1)=1-t+tz$ and $w(a)=1-t$ for $a\ne0,1$. Then S is the conditional average over a Bernoulli-t mask of $\sum_{x'\text{ compatible}}z^{d_J(X,x')}$. At integer p its moment uses p independent masks of the same reading, with overlaps retained. This order of averaging differs from (2).

**Lower bound.** The identical path gives one. At the first block after the thinning cutoff, $j=o(d)$, fix one ordered sibling pair. Every suffix difference has multiplicity at least $B^{j-1}\mu e^{-o(n)}$. The initial blocks have weight one and the divergence block costs at worst $e^{-O_w(d)}$. Summing over differences gives, for every sign vector, a mean over X of the sum of s-th powers of individual partner weights at least $\exp(ng_s-o(n))$, for s=1,p. Use Jensen and the contribution from reusing one partner.

**Upper bound.** Before thinning consider a fresh subtree of l blocks against a fixed target and signs. Let $U_l$ sum its leaf weights, $U_0=1$, $M_s(l)=\mathbb E U_l^s$ and $a_s=\log B+d\log(q^{-1}\sum w^s)$. Translation uniformity gives $M_1(l)=e^{la_1}$. For $p>1$,
$$
 M_p(l)\le e^{a_p} M_p(l-1)+e^{O_{p,w}(d)}M_{p-1}(l-1)M_1(l-1)
$$
using suprema over targets and signs on the right. Indeed for B nonnegative summands take a largest one and apply the mean value theorem to the increase from it to the sum. This bounds the power by the sum of individual powers plus $pB^{p-1}\sum_{i\ne j}v_i^{p-1}v_j$. Individual terms average exactly through the common translation. In cross terms bound first-block factors by their maxima and use independence of descendant trees.

Thus $M_p(l)\le\exp(l\max(p a_1,a_p)+O_{p,w}(d+\log(d+1)))$ for $l\le d$. Induct in steps of one in p and unroll the geometric sum over l. For $p-1\le1$ use concavity. Otherwise $a_{p-1}+a_1\le\max(p a_1,a_p)$ by convex interpolation between 1 and p. Only cross terms pay the extra factor at each induction level.

Fix the path generating X, its translations and signs. Each alternative first diverges at one sibling whose subsequent subtree is fresh. Bound that first block by its maximum and sum over at most dB subtrees plus the identical path by the power-mean inequality. This gives the upper exponent in (4) in ensemble mean. Markov imposes it with vanishing slack and high probability on each finite menu. Enlarge menus diagonally over a countable dense set. Normalized log moments are locally equicontinuous in p and $\log w$ since $1\le S\le B^d\max(1,\max w)^n$ and each product changes by a factor at most $e^{n\|\Delta\log w\|_\infty}$. Thinning decreases S at retained words and costs $e^{o(n)}$ in normalization.

At $z=2u$ the orientation-averaged one-site matrix is $(1-t)\mathbf1\mathbf1^\top+t(I+uA_{C_q})$, PSD. The mean term is therefore a universal lower bound, as is its Jensen power. Whenever $g_p\le\max(0,p g_1)$ the displayed exponent is optimal. This does not prove universal optimality of the shared-partner term when the powered kernel loses positivity.

## Two relative displacements identify the origin

On the same codes draw X,Y,Z independently uniformly. Then, with natural logarithms,
$$
 H(X\mid Y-X)=n(2\log R-\log q)+o(n),\qquad
 \Pr\big(\#\{a:a,a+Y-X,a+Z-X\in C\}=1\big)\to1. \tag{5}
$$
The first entropy is extensive for the heptagon at rates above $\sqrt7$. The second result is exact reconstruction on typical triples, although the differences themselves are not observations supplied by the channel.

For distinct first labels, each complete pair displacement has at most
$B^2(B^2/q^d)^{d-1}e^{O(d+\log n)}$
representations before thinning by (3). First labels of independent retained words are distinct with high probability, since retention is concentrated within each of the B classes by binomial tails. Conditioning on this event, entropy of the origin given the difference is bounded by the log of the display. The reverse bound follows from the q-ary range of the difference and entropy $2\log M$ of the pair.

For three distinct first labels consider their three independent subtrees. Prescribe both relative differences on the suffix of length $dl$ with $l=d-1$. The number of triples realizing them has mean $\mu_3=(B^3/q^{2d})^l$. We claim the simultaneous upper bound $e^{O(d+\log n)}$ on the counts. Here $R^3<q^2$ by Lovász on both cycles.

Use the exposure proof of (3) with three paths. Let $a\ge b\ge c$ be the sorted counts of previously exposed initial nodes in each of the three paths. At a level with zero or one old node, the two prescribed differences still cost probability $q^{-2d}$. With two old nodes the cost is at most $q^{-d}$, and with three it is at most one. The inflation over the fresh probability is at most $q^{d(b+c)}$. The conditional probability of each sorted pattern is at most $6p^3B^{3-a-b-c}$ by matching path prefixes separately, also a valid bound for zero lengths. Summing, the inflation in one step is at most
$$
 6p^3 B^3(l+1)^3\max_{0\le c\le b\le a\le l}
 B^{-(a+b+c)}q^{d(b+c)}
 \le e^{O(d+\log n)}\mu_3^{-1}.
$$
Indeed take $a=b$, then $c=b$ since $q^d>B$, then $b=l$ since $q^{2d}>B^3$. For $p=n$ the moment bound and Markov give the claim over all specifications and first labels. Include this event when fixing the unthinned tree. Multiplying by $B^3$ allows all distinct first-label choices. Any other triple with these differences also has distinct first labels since the first-block differences are nonzero.

For each ordered triple with distinct first labels there are now at most $e^{O(d+\log n)}$ alternatives differing by a common nonzero translation. Each involves at least one new vertex since a nonzero translation has orbits of size q greater than three. Conditional on retaining the original triple the chance any alternative survives is thus at most $p_0 e^{O(d+\log n)}=o(1)$. By expectation and Markov the number of ambiguous surviving triples is $o((p_0B^d)^3)$ with high probability. This additional requirement on the thinning proves (5).

The difference pair occupies at most $M^3$ of $q^{2n}$ addresses, an exponentially sparse fraction. For heptagon rates above $\sqrt7$, testing the entropy of either displacement by itself misses this joint constraint. A proof using it must go beyond sparsity or typical uniqueness alone, since these hold at any attainable rate in the stated range.
