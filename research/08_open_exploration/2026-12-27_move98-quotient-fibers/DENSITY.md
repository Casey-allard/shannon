# Extraction with arbitrary dense fibers

The [product argument](EXTRACTION.md) uses a common check. For general [partial cosets](FIBERS.md), even deleting the low-density words can destroy the product structure. Here we retain them. The [Stage 26 entropy calculation](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_pointed_flow/ENTROPY_AND_PRIVATE_PAIRS.md#L15) shows why separate one-axis gains cannot simply be added. We measure dependence explicitly and use block pairs that admit simultaneous translation of the actual fibers. This gives an independent subset of the original support. It is a conditional result on the quotient, with no B53 deletion of mixed pairs on C7.

## A finite inequality

Use natural logarithms. For each occupied quotient word $x\in S$ write $\delta_x=|F_x|/7^n$. Put $\delta=|S|^{-1}\sum_x\delta_x$, $B=\log(1/\delta)$ and sample $X$ with probability $\delta_x/(|S|\delta)$. This is the quotient word of a uniform codeword in the lift. Then
$$
D=\log|S|-H(X)\ge0,\qquad \mathbb E\log(1/\delta_X)=B-D.
$$
Partition the axes into $m$ blocks of length at most $b$ and take any finite auxiliary variable $Z$ jointly distributed with $X$. Define
$$
T=\sum_{j=1}^m H(X_j\mid Z)-H(X\mid Z),\qquad L=(B-D+T)/\log 2.
$$
For $G=Q^{\boxtimes n}[S]$ and binary entropy $h$, we claim
$$
\log\frac{|S|}{\alpha(G)}
\le D+H(Z)+m h\!\left(\min\{1/2,L/m\}\right)+b\log(49)\min\{m,L\}.
$$

**Construct local observations.** At each value of $Z$, work separately in each marginal distribution of $X_j$. Repeatedly take two distinct confusable block words of positive remaining mass and remove the smaller mass from both. Give this portion a common edge label, with a fresh label for each step. At least one endpoint is exhausted. The remaining words are independent and get separate singleton labels. This joint marginal law gives a channel from $X_j$ to its label $U_j$. Sample all these channels independently conditional on $X,Z$. Let $p_j$ be the unconditional probability of an edge label. At such a label its two endpoints are equiprobable given $U_j,Z$, so $H(X_j\mid U_j,Z)=p_j\log 2$.

**Account for dependence.** Conditional independence of the channels gives $H(U\mid X,Z)=\sum_j H(U_j\mid X_j,Z)$. Use $H(U\mid Z)\le\sum_j H(U_j\mid Z)$ to obtain
$$
\sum_j p_j\log 2\le H(X\mid U,Z)+T.
$$
For each fixed $(U,Z)$ the possible words lie in a product of singletons and edges. Choose one endpoint of each edge as a base. For each product word let $t_x$ be the vector of shifts from this base, zero on unchanged blocks. Between any two product words the prescribed shift is $t_y-t_x$ since each block has at most two choices. Thus $F_x-t_x$ for occupied words in the product are pairwise disjoint. The base itself need not occur. Consequently $\sum_x\delta_x\le1$ over that conditional support. Comparing the posterior law to these normalized weights gives
$$
H(X\mid U,Z)\le\mathbb E\log(1/\delta_X)=B-D,
$$
so $\sum_j p_j\le L$.

**Extract.** Form a different observation $Y_j$ by revealing $X_j$ on edge labels and sending a blank on singletons. For fixed $(Y,Z)$ each projection is either fixed or confined to an independent residual set. The conditional support is therefore independent. We have $H(X\mid Y,Z)\le\log\alpha(G)$ and $H(Y_j)\le h(p_j)+p_j b\log49$. Apply the entropy chain rule and concavity of $h$ to obtain the stated inequality. In particular it is unnecessary to require the low-density survivors to form a product.

## What follows for representations

Suppose the **uniform** law on $S$ is a mixture of $K$ block product laws. Under this reference law record the component index $Z$. Under the actual law of $X$ use the same posterior for $Z$ given $X$. The joint relative entropy from the reference law equals $D$ because these posteriors agree. Expanding instead at fixed $Z$ gives the relative entropy of the component weights plus $T$ plus the mean sum of the marginal relative entropies from the corresponding product factors. Thus $T\le D$, $H(Z)\le\log K$, and $L\le B/\log 2$. This proof also works if the reference mixture puts at least $e^{-a}/|S|$ on every word of $S$. Then $T\le D+a$ and $L\le(B+a)/\log 2$.

For an unambiguous width-$W$ trellis with fixed endpoints, cut into consecutive blocks of length $b$ and a possible shorter final block. Each intermediate state trace gives a product of block languages. Unambiguity makes the products disjoint, so the uniform law is such a mixture with $K\le W^{m-1}$. If there are up to $A$ accepting paths per word, weighting the products by their cardinalities instead gives the last variant with $a=\log A$, since each word belongs to at least one and at most $A$ products.

Write $u=1+\log W$ and $v=1+B+\log A$. If $uv=o(n)$, take $b=\lceil\sqrt{nu/v}\rceil$ and $m=\lceil n/b\rceil$. The bound gives
$$
\log(|S|/\alpha(G))=O(\sqrt{nuv})=o(n)
$$
by $D\le B$, $h\le\log2$ and the trace count. Any nondeterministic trellis may alternatively be determinized with at most $2^W$ subset states per layer, merging accepting terminal states. In particular **any bounded-width support with average density $e^{-o(n)}$ reduces to an ordinary quotient code at the same root rate**, even for arbitrary varying partial fibers. For common parity checks the [direct cut proof](EXTRACTION.md) gives stronger ambiguity-independent bounds.

A sharper ambiguity cost is available. If $a_x$ counts accepting paths for $x$ and $\bar a$ is the mean under the uniform word law, take the reference distribution uniform on all accepting paths. Conditional on cut states, path segments are independent. The word law is $a_x/(|S|\bar a)$, so the relative entropy of the actual law with respect to this reference is $D+\log\bar a-\mathbb E\log a_X$. Thus in the bound on $L$ we can replace $\log A$ by $\log\bar a-\mathbb E\log a_X$. In particular, equal multiplicities cost nothing even if they are exponentially large.

**Scope.** On independent supports all marginals need not be independent sets, but the one-block choice makes the pairing cost zero. The argument uses only the shift constraint and finite entropy inequalities. It makes no claim about a new multiplicative bound, W32.3, or a strict gap on any graph. For a trivial lift of the independent pentagon controls or an independent set in the Haemers graph it leaves the full set. The missing unrestricted step is control of the conditional dependence or a different way to extract when it is large.
