# A graph of reciprocal prefix choices

A common exterior clique bound cannot decide [independent prefix selection](PREFIX.md), even with the [small occupancies](SUFFIX.md) imposed everywhere. B71 dropped originally confusable pairs, while the [fixed-order PSD tests](../../05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md#L34) act directly on the heptagon power. Here every vertex of a new graph carries an **entire allowable neighborhood** before taking any relaxation. The graph has no dependence on the exterior dimension.

## Exact finite reduction

Fix a symmetric good-pair test as in PREFIX, $k$ and $B=2.8$. Write $G=C_7^{\boxtimes k}$. Define $H_k$ on pairs $(b,S)$ where $b$ is a prefix and $S$ is a subset of its good, nonconfusable partners with $\alpha(G[S])<B^k$. Distinct vertices $(b,S),(c,R)$ are **nonadjacent** exactly if

* $b,c$ are nonconfusable, and
* either the pair is outside the good test or both $c\in S$ and $b\in R$.

Empty sets are allowed. One can restrict to inclusion-maximal choices of $S$ since enlarging a choice preserves nonadjacencies and identified vertices have the same prefix. Put
$$
 A(k,m)=\alpha(H_k\boxtimes C_7^{\boxtimes m}).
$$
This equals the largest possible number of failing starts in **any** physical length-$(k+m)$ code with this prefix block. In one direction discard the nonfailing labels and assign each remaining word its original $S_x$. Any confusable tails require a nonadjacency in $H_k$. Conversely project any such independent set to $(b,t)$ by forgetting $S$. There are no duplicates by the nonadjacency rule. Every projected word fails, because its actual good set is contained in its assigned set. This implication needs both membership tests. In particular failure of the almost-everywhere selection assertion along any subsequence gives an equally valid sequence failing **at every start**, paying only $O(1)$ in log size.

## Zero exterior and unrestricted exterior

With $T=7/w$ and for any fixed sufficiently small tolerance, there is $c>0$ such that
$$
 \alpha(H_k)\le T^k e^{-ck}
$$
for all sufficiently large $k$. Indeed a code of size $M=A(k,0)$ has at most $B^k$ good partners per word because its whole prefix projection is independent. Its total pair mass in the all-erased tensor with uniform unit input is $M/T^k$. Good pairs contribute at most $(B/T)^k$ and the rest contribute $e^{-\Omega(k)}$ by the absolute table estimate of PREFIX, which has no size assumption. More generally an independent exterior subset gives the same bound per exterior word by slicing.

Define
$$
 F_k=\sup_{m\ge0} A(k,m)/T^m .
$$
Then the failure of the proposed selection theorem for this tolerance is **equivalent** to
$$
 \limsup_{k\to\infty} F_k^{1/k}=T. \tag{1}
$$
The forward direction uses the finite reduction and $F_k\le T^k$. Conversely choose near witnesses with total deficit $o(k)$ along a subsequence. Their projections to physical words already imply $\Theta(C_7)=T$. If necessary append a product of maximum codes of lengths growing faster than $k$ with deficit $o(k)$ by the slow diagonal argument of SUFFIX. Distinct added words have nonconfusable tails, so all failures persist. This establishes $k=o(n)$. A finite-dimensional gain over $\alpha(H_k)$ cannot alone establish (1).

## A necessary matrix test

Write $\vartheta'(H)$ for the maximum sum of entries of a trace-one, entrywise nonnegative PSD matrix zero on edges of $H$. Then
$$
 \alpha(H_k)\le F_k\le\vartheta'(H_k)\le T^k.
$$
For a physical witness take its tail Gram $K$ and sum the rows and columns by assigned vertex of $H_k$, dividing by the number of labels. This is PSD and nonnegative. Within any one vertex, distinct tails have Gram entry zero, so the trace is one. The same vanishing holds on edges, and the objective is at least $A(k,m)/T^m$ by the constant mode for a maximum witness. For the upper bound pull $P^{\otimes k}$ back by the prefix map. Its pairing with the feasible matrix is one, and it dominates $J/T^k$ in PSD order. This uses no claim of multiplicativity for $\vartheta'$.

A uniform exponential loss in the **new graph** test would settle selection. A large feasible objective need not have a physical realization. In particular the [zero exterior bound](#zero-exterior-and-unrestricted-exterior) is a bound on independence and does not imply such a loss in the matrix test.

## Common supports or information about a neighbor

There is a useful intermediate case. Let
$$
 F_k^{\rm common}=
 \max_{\alpha(G[S])<B^k}\ \sup_{m\ge0}
 \frac{\alpha(G[S]\boxtimes C_7^{\boxtimes m})}{T^m}.
$$
Clearly $F_k^{\rm common}\le F_k$. Suppose a sequence of all-failing codes with deficit $\Delta=o(k)$ exists. Sample an ordered pair $(X,Y)$ with probability proportional to $W_{xy}$ as in MIDPOINT, now **one** step. Let $\rho$ be the uniform counting law of an original prefix. Then
$$
 I(X;b_Y)\ge k\log T-\log F_k^{\rm common}-o(k). \tag{2}
$$
Indeed $\rho(S_x)\le e^\Delta F_k^{\rm common}/T^k$ by restricting the original code to prefixes in $S_x$. The conditional law of $b_Y$ given $X=x$ is supported there, so its divergence from $\rho$ is at least $-\log\rho(S_x)$. The divergence of the marginal of $b_Y$ from $\rho$ is $o(k)$. To see this before projection, the row-sum marginal has collision probability at most $T^{2k}M/(\mathbf1^\top W\mathbf1)^2=e^{o(k)}/M$ using the same norm and mass bounds as MIDPOINT. Apply Jensen, data processing and the divergence chain rule.

In fact replace $X$ on the left of (2) by any message $D$ jointly sampled with the pair such that, given $D=d$, the prefix $b_Y$ lies in some set $S(d)$ of independence below $B^k$. The proof uses only this support condition. If the condition holds with probability $1-\eta$ instead, binary data processing gives the lower bound $(1-\eta)(k\log T-\log F_k^{\rm common})-\log 2-o(k)$. Thus if a subexponential number of such sets suffices to predict almost all contacts, a **single common** support already achieves root $T$ along the subsequence. If common supports have a uniform exponential loss, every accurate such prediction carries linear information about the next prefix. This is a dichotomy and gives no upper bound on that information.

The finite reduction and Gram comparison apply with the corresponding pentagon constants and tests. They assume no new spectral point, no strict gap on the Haemers control and no capacity product rule. The proposed $2.8$ threshold belongs only to the seven-letter question.

## A one-letter check with a different threshold

For this example only, let all separated pairs be good, $k=1$ and the strict threshold be 2. Maximal lists at $a$ are $a+L,a+M,a+R$ with $L=\{2,3\}, M=\{3,4\},R=\{4,5\}$. Map a vertex to $a+1$ on list $R$ and to $a$ otherwise. Approved pairs at displacement $+2$ have lists $L,R$, while at $+3$ the lists lie in $\{L,M\},\{M,R\}$ respectively. All map to distance three. Conversely the middle lists alone realize precisely this separation rule. [Check](checks/allocation.py).

Thus the exterior optimization equals $\alpha(\overline C_7\boxtimes C_7^{\boxtimes m})$ after relabeling. Both maps preserve nonadjacency of distinct vertices, so they act on codes even when tails coincide. The theta upper bound is $w T^m$ and is attained at $m=1$ by the seven diagonal pairs after relabeling. This example uses neither the large-block tolerance nor its proposed threshold. It motivates keeping the actual assignments at each endpoint in [ALLOCATION](ALLOCATION.md).
