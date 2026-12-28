# Testing several redraws in the same window

[BRANCHES](BRANCHES.md) counts mutual twos and threes. The matching fails at distance one. Offsets $\{-2,0,2\}$ on both sides allow four ties without any one-step difference. Instead we use the entropy of the center mask. We can test several independent redraws against **one hypothetical observation per site**, without conditioning their actual independent noises to coincide.

## A pattern statement for graphs

Use the common-start experiment of [BRANCHES](BRANCHES.md) on any $k$ sites with $\Delta=o(k)$. Take any fixed simple graph $G$ on the branch indices, with at least one edge. For distance $j$, XOR the indicator vectors of the distance-$j$ patterns over its edges. Given any target vector determined by the starting word, the XOR differs in at least $ck$ places except with probability $e^{-\Omega(k)}$ in the following cases.

* $j=1$ and $G$ has an odd-degree vertex.
* $j=2$ and $G$ has a vertex of degree one.
* $j=0$ or $3$ and $G$ is arbitrary.

Here $c>0$ may depend on the fixed graph. In particular take one edge to force all three nonzero distances and take two edges with a common reference to separate the other outputs' patterns. A union bound over pairs and triples yields an **exponential sample** with these properties simultaneously. For threes, no bounded collection of distinct edges can have its patterns XOR to zero or even near zero in such a sample, with the exponent chosen for the prescribed bound on collection size.

## The marked mask

For a uniform word $Y$ and its ordinary observation $Z$ on $J$, put $E_i=\mathbf1_{Y_i\ne Z_i}$. The [mask proof](REDRAW.md#the-error-mask-cannot-be-listed) applies on $J$ with two changes. The lower bound on $H(Y\mid Z)$ is $m\log T+k\ell-\Delta$ for $m=n-k$. For the upper bound, at fixed mask and observation the signs specify the $J$ projection. There are at most $T^m$ compatible words with that projection, so add $m\log T$ to the sign cost. All decisions still use only earlier mask bits and other observed sites in $J$. The exterior terms cancel. Thus $H(E\mid Z)>0.005k$ whenever $\Delta\le0.001k$. The subcode argument there applies unchanged on the $k$ noisy sites. For $\Delta=o(k)$ every randomized predictor from $Z$ has probability at most $2e^{-10^{-8}k}$ of predicting $E$ within $0.0002k$ errors for sufficiently large $k$.

## Common windows force a mask prediction

Suppose a claimed conclusion fails along a subsequence with $o(k)$ errors and probability $e^{-o(k)}$. Condition on the event, giving $Q$ with divergence $o(k)$ from the original law $P$. Apply [the transcript proof](BRANCHES.md#a-common-reference) with the fixed number $b$ of branches. Write $X$ for the start and $U$ for the transcript, $H_Q(U\mid X)=o(k)$. Given $X,U$ the mean site total variation of the joint output offsets from the product of the respective marginal offsets is $o(1)$. Hence the mean site error for independent marginal offsets is also $o(1)$.

At each site and context keep in each branch the offsets of conditional probability at least $\tau_k$, where $\tau_k\downarrow0$ slowly enough that the mean product-law site error is $o(\tau_k^b)$. Except on $o(k)$ expected sites, **every tuple** of retained offsets satisfies the local XOR equation. Moreover, except on $o(k)$ expected sites, every retained set meets all three windows
$$
 W_s=\{s-1,s,s+1\},\qquad s=-1,0,1.
$$
Indeed the corresponding noise $s$ has conditional probability at least $1/4$ outside that exception by the marginal noise estimate, while the discarded mass is at most $5\tau_k$. This does not assert independence after observing a specific noise.

For $j=1$ fix a branch of odd degree. Given $X,U$ and **its own observation** $Z$, put $s=Z_i-X_i$. Choose any retained representative in $W_s$ for each of the other branches, with deterministic tie breaking. The actual offset of the chosen branch lies in $W_s$, and is retained except with vanishing mean probability. In this window the indicator of distance one equals XOR of the two off-center bits. Thus the local equation is the XOR of just the odd-degree vertices' error bits. It determines the queried bit using the target and the representatives. Predict arbitrarily at failed sites. This gives $o(k)$ expected mask errors under $Q$.

The extra information in this predictor must be paid for. Compare the queried law on $(Y,Z,X,U)$ with
$$
 R=P(Y,Z)P(X\mid Z)Q(U\mid X,Z),
$$
extending kernels arbitrarily on null contexts. Under $P$ the queried redraw is independent of the start given its observation. The chain rule gives
$$
 D(Q_{Y,Z,X,U}\|R)
 = D(Q_{Y,Z,X}\|P_{Y,Z,X})+I_Q(Y;U\mid X,Z)
 \le D(Q\|P)+H_Q(U\mid X)=o(k).
$$
Under $R$ this is a randomized predictor given $Z$, so success within $0.0002k$ has exponentially small probability. Under $Q$ success tends to one by Markov. Binary data processing would require divergence $\Omega(k)$, a contradiction.

## Other patterns

Use the same retained supports. On an edge let them be $A,B$ in the common offset alphabet. Recall $e(A)$ counts complete step-two endpoint pairs. For $j=2$ take an edge incident to a leaf, with $A$ its leaf support. At a good site the distance-two indicator must be constant over $A$ for each fixed $b'\in B$, since changing the leaf affects no other edge. If it ever equals one then $A\subseteq\{b'-2,b'+2\}$ modulo seven, giving $e(A)=0$. Otherwise all cross pairs avoid distance two. Either case gives $e(A)+e(B)\le3$ by [the matching](BRANCHES.md#a-matching-of-endpoint-decisions).

For $j=0,3$ take any edge. Fix the other letters. The local equation implies the indicator matrix on $A\times B$ is a sum modulo two of a row function and a column function. Indeed every other edge depends on at most one of the two letters. In particular all two-by-two rectangle XORs vanish. The [finite check](../checks/branches.py) verifies $e(A)+e(B)\le3$ in each such case, enumerating the $31^2$ nonempty support pairs and checking rectangle XORs against the first row and column. For $j=1,2$ the two even supports above show why this rectangle test alone is insufficient.

Now the [conditional tie bound](BRANCHES.md#a-common-reference) on these two branches gives joint entropy budget at most $2m\log T+k\log2+o(k)$ for the sum of the two individual conditional entropies. This contradicts $2\ell>\log2$ in every case. We have used a fixed number of branches before the union bound. The proof does not establish independence of all edge patterns.

These conclusions concern the actual conditional sampling law. They do not change either capacity endpoint.
