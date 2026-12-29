# When can uniquely determined positions move independently?

The [two open sets](UNUSED.md) permit correlated rearrangement. Here the new test permits each message its **own** choice of positions. It allows selection of the best subcode even after seeing all the random changes. It distinguishes the number of sites where a message is determined by the other notes from the number that can be changed independently with high probability.

### Positions forced by the other notes

Let $A_n=\alpha(C_7^{\boxtimes n})$. Take any separated family of size $M$ and erase one axis. Let $a$ be the independence number inside its projected support. Write $f,d,t$ for the counts of suffixes occurring once, twice and three times. No suffix occurs more often. For two different confusable suffixes their first-note sets must be disjoint with separated union. Thus triples are isolated and the doubles and triples together form an independent set, giving $d+t\le a$.

After removing triples each adjacent pair of first notes gives at most $a-t$ separated suffixes. Therefore
$$
 2(M-3t)\le7(a-t),\qquad
 f=M-2d-3t\ge M-2a-t\ge3(M-3a).
$$
This holds on **every axis**. In fact if $d_3$ doubles have notes at circular distance three, improve the last bound by $d_3$. Such a double at 0 and 3 allows only note 5 at a confusable neighbor. Hence its suffix can be added to the adjacent pair 1 and 2. All the corresponding additions are mutually separated. This subtracts $d_3$ from the right side of the first inequality.

By the [strict lower bound](OCEAN_AUDIT.md#repeated-final-route), arbitrarily large $n$ have $A_n/A_{n-1}>3.2588$, since otherwise multiplying the successive ratios gives a contradiction. On each such length take any maximum code. At least a fraction $3-9/3.2588>0.238$ of its messages are singletons on each axis. By averaging, more than $0.001$ of its messages have at least $\lceil0.237n\rceil$ singleton positions. This is individual recoverability per position, with the other notes known. Simultaneous erasure is not implied.

### A cost of independent rearrangement

Keep all messages having that many singleton positions. For each choose any $\lceil0.237n\rceil$ of them in advance and independently add 0 or 1 modulo seven there with equal probabilities. For any such fixed selection, with probability tending to one **even the largest separated subset of the displaced words has size less than $3.256^n$**. Before displacement the retained set has the full capacity rate along these lengths. The test changes the inputs and uses the original channel again. It does not model the decoder losing the old codebook.

More generally take disjoint lists of at least $2^{bn}$ words and independently sample one uniform word per list. For binary displacements disjointness follows from separation of the starting words. Apply [G116](../G116.md#counting-at-an-interior-weight) at $s=1$, $t_n=0$, $u=1/(2\cos(\pi/7))$. If $h(a)+a\log 2<b\log2$, use $\delta=b\log 2-a\log(1/u)$. A fixed container receives at most
$$
 2T^n e^{\delta n}2^{-bn}=2(Tu^a)^n
$$
hits in expectation by disjointness. For $R>Tu^a>1$, the probability of at least $R^n$ hits is at most $\exp(-\Omega(nR^n))$ by the independent Bernoulli tail bound $(e\,\mathbb EX/k)^k$ at $k=\lceil R^n\rceil$. The log container count is $O(n^2(Tu^a)^n)$, so the same bound holds after the union bound. Every separated subset is in a container.

Use $(a,b,R)=(0.032,0.237,3.256)$. If all sites can move, $(0.227,1,2.903)$ works. [Exact integer comparisons](../checks/fresh.py) use $0.5549581<u<0.555$, from the decreasing cubic $1-u-2u^2+u^3$ on $(0,1)$ obtained from the seventh roots of unity. Run python3 -B checks/fresh.py.

A common displacement instead preserves all messages by isometry. The probability loss concerns independent sampling only. It gives no upper bound on the capacity itself. A proof of strictness would need to force a rich family of independent changes from a hypothetical theta-rate code. Even the pentagon code $(i,2i)$ has every position individually recoverable, so the singleton count alone cannot supply this implication. No product functional for the W32.3 window, nonlinear pentagon codes or the Haemers graph is inferred.
