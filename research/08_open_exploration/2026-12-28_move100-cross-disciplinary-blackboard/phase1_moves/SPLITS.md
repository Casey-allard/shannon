# Exact typical cost of delayed separation

Use [CLOSURE](CLOSURE.md)'s tree of independently translated block codes, of size $B$ per block, length $d$, $m$ levels, $n=md$, both $d,m\to\infty$, $B^{1/d}\to R\in[3.25,T]$. A bound tracking only the last pair discards information about the other nine. Weight **all** distance-two contacts by a common factor $z$.

In $L_\pi(R)$ for the five-clique replace $K(2)$ by $zt$, giving $F_\pi(R,z)$. Set $A=b^{10}$ and use the discrete partition $*$ to define
$$
 F_*(R,z_R)=A,\qquad q_R=z_R\partial_z F_*(R,z_R)/(10A).
$$
Then for the filtered statistic of [PINNING](PINNING.md),
$$
 Z_{\rm far}^{1/n}\ \longrightarrow\ A z_R^{-1/10}
 \quad\text{in probability}.
$$
At hypothetical $R=T$ this lies in $(0.011818501,0.011818502)$. This is an achievable upper estimate on the infimum, with no claim of optimality over specially chosen translations or other codes.

## Upper estimate

The discrete polynomial has positive derivative for $z>0$. The [partition check](../checks/five.py) gives $1<z_R<1.55$ by endpoint monotonicity. At $R=T$, $1.44778387<z_T<1.44778388$ and $0.116830814<q_T<0.116830818$. The tilted expected number of twos is independent of $R$ at fixed $z$ and nondecreasing in $\log z$ by the variance identity. Hence $q_R\ge q_T$. Every intermediate partition costs less than $0.928A$ even at $(T,1.55)$. The single block always costs $A$.

The history sum of [CLOSURE](CLOSURE.md) now bounds the expected tilted weight by $A^n e^{o(n)}$, including the $o(1)$ error in the block rate. Qualifying tuples have at least $n/10$ twos in total. Remove the tilt and apply Markov.

## Matching lower estimate for typical trees

Fix $0.01/q_R<s<0.09$ and a sufficiently small $\delta>0$ with $s(q_R-\delta)>0.01$. Take prefixes of $\lfloor(1-s)m\rfloor$ blocks. Within every prefix use the same five distinct compatible labels in the next block, available by the three-letter box average in [CLOSURE](CLOSURE.md). Their contribution costs only $e^{O(d)}$ in either direction including normalization, since all ten weights are at least $t$ per coordinate. After this split allow all suffixes but require the frequency of twos on each pair in the suffix to lie within $\delta$ of $q_R$. These tuples qualify for large $n$.

The normalized contribution is the average of independent subtree contributions $Y$, one per prefix, dividing each by the number of messages extending that prefix. Prefix weights are deterministic since all five words agree there. For any fixed suffix messages the five branches have fresh independent translations. In expectation under the tilt the suffix therefore has factor $F_*(B^{1/d},z_R)$ per site and iid letters under the normalized tilted law. By symmetry each pair has mean $q_R$, so the frequency restrictions retain $1-o(1)$ of this expectation. Removing the tilt gives
$$
 \mathbb E Y\ge A^n z_R^{-10(q_R+\delta)sn} e^{-o(n)}.
$$
Also $Y\le A^n\exp((4s\log R+o(1))n)$ by counting all extensions and bounding every edge by $b$. Divide this maximum by the mean and by the number of prefixes to bound the relative variance of their average. Its log per site is at most
$$
 (5s-1)\log R+10(q_R+\delta)s\log z_R+o(1)<0,
$$
even using $q_R+\delta\le1$, $s\le0.09$, $R\ge3.25$, $z_R\le1.55$. Chebyshev gives the lower estimate in probability. Let $\delta$ decrease to zero and $s$ decrease to $0.01/q_R$. The dominant contribution can come from five words sharing roughly 91% of their length at theta rate.
