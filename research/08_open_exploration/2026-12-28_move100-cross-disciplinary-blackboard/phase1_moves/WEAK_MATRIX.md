# A matrix test with a converse at the exponential scale

[Scalar transport](CUT_TRANSPORT.md) redistributes evidence between unrelated groups. Signed tests can inspect those groups separately. We also change the strength of the local phase. The following result does **not** assert sufficiency of the original fixed H.

## Statement

Use any fixed labeling of the [full schedules](FULL_SCHEDULES.md). Let G on these messages join distinct pairs with no separating common slot. The number of genuine tags for the labeling is $\chi(G)$. Write J for all ones. With physical P as in [cut law](CUT_LAW.md), choose
$$
 \epsilon=n^{-1/2},\quad K=\bigotimes_i[J+\epsilon(TP_i-J)].
$$
Evaluate on the given messages. In $[K]$ zero only the off-diagonal entries on edges of G. Say a group passes if its principal restriction satisfies
$$
 [K]\succeq J .
$$
This is just the empty-atom comparison scaled by $T^n$ with local handle piece $J/T+\epsilon(P-J/T)$. Both pieces are positive semidefinite. No other atom is tested. A genuine group passes because no entry changes. Conversely **every passing group admits a genuine partition with**
$$
 \log\chi\le O(n^{3/4}\log(n+1)).
$$
All constants are uniform in the labeling. The per-site contrast tends to zero but the diagonal grows as $\exp(\Theta(\sqrt n))$. In particular the test allows any isolated conflict pair for large n.

Consequently if $s_n$ is the minimum number of passing groups over all labelings, and $r_n$ the genuine minimum, then
$$
 s_n\le r_n\le s_n\exp(O(n^{3/4}\log(n+1))),\qquad
 \Theta(C_7)=T\lim_n s_n^{-1/n}.
$$
The limit uses the full schedule theorem. The same sandwich holds before minimizing over labelings. The largest passing group over all labelings also has nth root tending to capacity: its size is at least $N/r_n$ by the largest genuine group, and at most $A_n\exp(O(n^{3/4}\log(n+1)))$ by extraction. Here $A_n$ is the ordinary independence number. On ordinary words one can simply omit addresses, with lower bound $A_n$.

## Two forbidden structures

Restrict to any passing group. A clique of conflicts of size b has masked matrix $[1+\epsilon(T-1)]^n I_b$. Thus $b\le e^{(T-1)\sqrt n}$. Now take an **induced matching** of size m, meaning that the only conflicts among its endpoints are the m chosen edges. At a conflict every local factor of K is at least one, since at common slots $Tu>1$ and at mismatches $TP=1$. On the span of the m normalized pair sums, the removed matrix $K-[K]$ therefore has quadratic form at least the identity. So does K.

Expand K in positive semidefinite terms by selecting $\epsilon(TP-J)$ or J at each site. Through degree $k=\lceil8\sqrt n\rceil$ the total rank is at most
$$
 R=\sum_{j\le\min(k,n)}\binom nj28^j=\exp(O(\sqrt n\log(n+1))),
$$
since each local alphabet has at most 28 symbols. The remaining terms have total diagonal per vertex
$$
 \tau=\sum_{j>k}\binom nj[\epsilon(T-1)]^j
 \le\sum_{j>k}[e(T-1)/8]^j=o(1).
$$
Inside the pair-sum space at least $m-R$ dimensions annihilate the first part. The tail is positive semidefinite and its trace on the endpoints is $2m\tau$, so $m-R\le2m\tau$. Eventually $m\le2R$. This argument tolerates $[K]\succeq J-I/2$ by changing one to one half in the trace comparison and adding one half to the clique bound.

## Why these two obstructions suffice

More generally consider any graph of strings formed by requiring symmetric reflexive compatibility at **every** coordinate, with at most d symbols per coordinate. At a recursion node U let $V_i$ be the symbols still present at i and let $F=\sum_i|V_i|\le dn$. For x in U call i active if some symbol in $V_i$ is incompatible with $x_i$. Fix an integer $1\le b\le n$.

Group vertices with fewer than b active sites by those sites and their symbols. Each group is a clique: at the listed sites the symbols agree, elsewhere they are compatible with everything present. They use at most
$$
 \omega(G)\sum_{j<b}\binom nj d^j
$$
colors with disjoint palettes. On the remaining vertices take a maximal induced matching. Outside the closed neighborhoods of its endpoints the remaining vertices form an independent set, since any edge there extends the matching. Give them one color. They need not be isolated in U, as the first edge of a four-vertex path illustrates.

Assign every other remaining vertex to one covering endpoint and recurse with disjoint palettes on those parts. Each endpoint was active at at least b sites measured in U. Its closed neighborhood omits at least one symbol at every such site by reflexivity and compatibility. Thus F drops by at least b in each child. With induced matching number m, the number of nodes is at most $(1+2m)^{1+dn/b}$. Taking $d=28$ and $b=\lceil n^{3/4}\rceil$ proves the stated bound. More generally subexponential clique and induced matching numbers imply subexponential chromatic number: choose $b=o(n)$ with $\log(1+2m)=o(b)$ and use the entropy estimate on the binomial sum.

## Scope

For ordinary separated codes including pentagon and keyed pentagon controls, masking is vacuous and the original code already passes using its physical handle. The coloring lemma is purely combinatorial. It does not improve the theta bound of W32.3 or Haemers. In particular this gives an equivalent rate problem, not an evaluated exponent. A useful construction would need large passing principal sets, or an upper proof would need a uniform loss on all such sets. A large induced matching by itself cannot force many tags: it has chromatic number two. Controlling every possible partition remains essential.
