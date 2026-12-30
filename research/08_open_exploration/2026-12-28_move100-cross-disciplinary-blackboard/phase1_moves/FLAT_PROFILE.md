# How much independent choice survives when the colors are erased?

[Previous test and definitions](HIDDEN_LISTS.md) · [Move 99 profile](../../2026-12-27_move99-configuration-entropy/PROFILE.md) · [rational checks](../checks/flat_profile.py)

The old threshold undercounts freedom **inside** occupied coordinates. At each site take three distinguishable groups $\{0,1\},\{3\},\{5\}$. Include one representative of every length-n group string. All $n3^{n-1}$ occurrences of the first group can be set independently. Reading the groups recovers the indexing even after forgetting order. Thus there are at least $2^{n3^{n-1}}$ separated sets. The two representatives of the first group cannot both be sent with identical remaining symbols. This counts designs, not extra messages in one design.

## Transfer to flat lists

Let $P=\log c$, $D=7/2$, $N=n^4D^n$. Write $U(a)$ for the supremum of $H(p)/d$ over laws on d-letter words with iid closed conflict probability below $\exp(-da)$. For $0<a<P$ we obtain
$$
 F(e^a)=\min\{\log 2,U(a)-a\}.
$$
Here F counts **uncolored** sets meeting every received box in $(1\pm1/n)n^4$ points and admitting $\exp(n(\log D-a)+o(n))$ colors, with the budget convention of the previous test. Consequently the ordinary count above also gives $F(3)\ge(\log 2)/3$. At $P$ use the left limit, and for $c<r\le T$ there are eventually no such sets by the maximum color size.

**Upper.** Double counting incidences gives $(1\pm1/n)N$ inputs. Choosing these from all words gives the cap $\log 2$ after dividing the log count by $nN$. Fix $0<b<a$. In any pool larger than $\exp(nU(b))$, the uniform law has conflict probability at least $\exp(-nb)$. Select a maximum closed-degree pivot with deterministic tie breaking. If in the independent set, record it and remove its closed neighborhood, otherwise remove only the pivot. Each recorded pivot removes at least an $\exp(-nb)$ fraction. The $O(n\exp(nb))$ recorded words determine the terminal pool by replay. Pool plus record covers the independent set. Specifying such records for all K colors costs $O(Kn^2\exp(nb))=o(nN)$ nats. Choosing the inputs from the union of the K containers gives at most $U(b)-a+o(1)$ after normalization since $U(b)\ge P$. Take $b\uparrow a$ using Move 99 continuity.

**Support.** For any $a<u<U(a)$ there are pools S of size $\exp(nu+o(n))$ with maximum closed degree at most $|S|\exp(-n(a+\epsilon))$ for some fixed $\epsilon>0$. Start with a witnessing law of entropy rate above u and approximate it by a rational one preserving both strict inequalities. Take the type class of its repeated d-blocks, padding a bounded remainder by constants. Conditioning two iid strings on their types costs only a polynomial, and block permutations act transitively, so the mean degree bound holds everywhere. Thin independently to expected size $\exp(nu)$. For a reduced margin smaller than $u-a$, the new degree threshold is exponentially large and exponentially above the mean. Binomial tails over all vertices and size concentration give the assertion.

**Lower.** Also require $u-a<\log2$. Put $M=\lceil e^{na}\rceil$, $K=\lceil N/M\rceil$. In S there are at least $((1-o(1))|S|)^M/M!$ independent M-sets by greedy selection. For each color independently choose one uniformly and shift by an independent uniform translation. Each box sees independent Bernoulli hits of probability $M/D^n$, with uniform input there on a hit. Chernoff bounds give error at most $n^3/2$ simultaneously in all boxes with high probability. In each box with at most $2n^4$ hits, four or more duplicate losses imply four equalities along a forest on hit indices. Conditional on the hit indices the probability is bounded by $(2n^4)^8 2^{-4n}$, summable even over all $7^n$ boxes. Collapse duplicates and keep any one color for each.

For each occurrence the probability another translated **pool** contains it is at most $K|S|/7^n=o(1)$. By Markov there is a deterministic vanishing fraction bounding the ambiguous occurrences with high probability. Fix translations retaining at least half the tuples satisfying both requirements by averaging. Given the union, every word in only one pool determines its color. Listing the remaining $o(N)$ occurrences with colors costs $o(nN)$ nats, including all copies. Thus the normalized log count is at least $u-a-o(1)$. Take the supremum over u. At P the upper proof still works and a diagonal sequence of budgets approaching P from below gives the lower limsup (a zero lower bound is automatic).

## What a random selection actually costs

For Bernoulli retention $n^4/2^n$ independently per input (large n), the induced graph R satisfies in probability
$$
 n^{-1}\log\alpha(R)\to a_*,\qquad n^{-1}\log\chi(R)\to\log D-a_*,
 \qquad U(a_*)-a_*=\log2.
$$
The difference decreases strictly by monotonicity of U. It exceeds $\log2$ below $\log(7/3)$ by the uniform law.

Whenever $U(a)>a+\log2$, take the above support with $u>a+\log2$. Use $K=\lceil D^n e^{-na}\rceil$ random translates. Every word is covered at least $K|S|/(2\cdot7^n)$ times simultaneously with high probability by Chernoff, since this is exponential. Fix such a cover. Each retained word independently chooses a uniform covering color. For each color and vertex in its pool the expected number of closed neighbors assigned that color is at most
$$
 |S|e^{-n(a+\epsilon)}(n^4/2^n)2\cdot7^n/(K|S|)\le 2n^4e^{-n\epsilon}.
$$
The probability of at least h is at most this bound to power h by independence and a union over h-subsets. Choose a fixed integer $h>2\log7/\epsilon$ to cover all $K7^n$ tests. Greedy subdivision into h shades per color succeeds with high probability. Since $|R|\sim N$ in probability this also gives the corresponding lower bound on independence.

The [previous container bound](HIDDEN_LISTS.md) gives $\alpha(R)\le2.94^n$ with high probability. Thus the strict excess cannot persist above $\log2.94<P$, giving a unique interior root by continuity. For $a_*<a<P$, the expected number of retained independent $M=\lceil e^{na}\rceil$ sets is $\exp(nM[U(a)-a-\log2+o(1)])=o(1)$ by Move 99. This proves the reverse bounds. This root measures typical behavior. A capacity proof must still control exceptional selections.

## Stronger test from a confusable pair law

Use $x=(31,31,4,56,1,56,4)$ and $q_{ij}=x_i x_j/Z$ on ordered closed edges, zero elsewhere, $Z=11765$. Let $\pi$ be its marginal, $H=H(\pi)$ and
$$
 j=2H+2\sum_i\pi_i\log x_i-\log Z.
$$
Among closed couplings of these marginals q maximizes entropy by nonnegative relative entropy to q. Thus j is the least mutual information. In two independent uniform words of type $\pi$, the conflict probability is at most polynomial times $e^{-nj}$ by counting joint types (use lengths divisible by Z). See [joint types](../../2026-12-27_move99-configuration-entropy/JOINT.md). Hence $U(j-)\ge H$. Concavity and $U(P-)\ge P$ give, for $j<a<P$,
$$
 F(e^a)\ge (H-j)\frac{P-a}{P-j}
$$
since $H-j<\log2$. The right side increases with P. Substituting the [Ocean lower bound](OCEAN_SLOTS.md) gives $F(3)>0.31166$. It beats the old threshold $\log7(1-a/\log T)$ at both ends of $3\le e^a\le3.215$, hence throughout by affinity. Equality $c=T$ would require $F(3)>0.337748$. In general, if $f=F(3)<H-j$ then
$$
 P\le j+\frac{(H-j)(\log3-j)}{H-j-f}.
$$
The previous upper estimate near 0.57931 cannot use this inverse. A sharper threshold is only a necessary condition. Searching for more designs cannot by itself supply the missing upper bound.

**Controls.** On the pentagon the two groups $\{0,1\},\{3\}$ already give $(\log2)/2>\log(5/4)$ at rate two despite exact equality. The transfer proof uses only translation symmetry, independent sets and output boxes, allowing nonlinear keyed codes. Neither the C7 numerical test nor its channel realization is asserted for W32.3 or Haemers graphs.
