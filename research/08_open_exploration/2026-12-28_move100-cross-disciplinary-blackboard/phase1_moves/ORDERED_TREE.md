# A variable-depth ordered code and its exact price

Use $G=C_7$, $H=\overline G$, $c=\Theta(G)$ and $L_n$ the lexicographic power of $G$ in $n$ positions. Two words separate when their **first** difference separates. Write $D_n=\overline{L_n}$, the lexicographic power of $H$. Products without brackets below are strong.

[G84](../G84.md#lexicographic-amplifications) used a single selected point for a fixed depth. [B172](../G88.md#adjudication) excluded universal independent-message routing into disjunctive slots. We now allow a different depth at every leaf and external letters depending jointly on the entire path. The resulting optimization is finite on each external graph. It also has an exact spectral limit.

## The finite tree

For a finite graph $X$ and $3\le r\le7/2$, let $\Phi_r(X)$ be the supremum of $\sum r^{-|w|}$ over finite lists $(x,w)$, with $x\in V(X)$ and $w$ a finite word over $G$, possibly empty. Each pair must separate in $X$ or have a first differing letter before either word ends that separates in $G$. Prefix inclusion gives no separation.

At a node the external vertices used by terminals form an independent set $E$ separated from every child. Write $S_i$ for the set used in child $i$. Consecutive sets around $C_7$ are completely separated in $X$, including disjointness. Nonconsecutive sets may overlap.

When a child is missing, partition the remaining path into three adjacent pairs. For each pair discard the leading letters of the two child lists and combine them. This works by external separation. Keep a best combined list at the node together with the old terminals. Its value is at least the previous one because $r\ge3$. The operation decreases total word length at a nonterminal node and works inside any subtree. Consequently we may require all seven children at every internal node. Each child then uses a proper subset of the available vertices by disjointness from a neighbor.

Thus the supremum is attained by the recursion taking the maximum of $\alpha(X)$ and
$$
 |E|+\frac1r\sum_i\Phi_r(X[S_i])
$$
over the full nodes described above. No extrinsic depth bound is imposed. On an edgeless graph the value is its order, since a fixed external vertex permits at most three pairwise separating children and induction bounds its total weight by one. A separation-preserving map acts on external labels. Restriction to a clique permits forgetting the external label entirely, so fractional clique cover bounds $\Phi_r$.

## B174. Exact failure of induction on all external graphs

The [earlier profile proposal](../../../07_mechanism_campaigns/operation_c7_crash/phase5/mechanism-hunter/README.md) sought a potential under adding a strong coordinate. Here all separated descendants are retained with arbitrary stopping. This still cannot give $\Phi_r(GX)\le r\Phi_r(X)$ universally for $r<7/2$.

For $B_m=\overline{G^m}$, $m\ge1$ and $0\le t<m$,
$$
 \boxed{\Phi_r(G^t B_m)=(7/2)^t\,2^{m-1}\,7/r.}
$$
In particular $7/2$ is the sharp universal factor, attained for arbitrarily many consecutive steps even on graphs realizable as induced subgraphs of ordinary powers. Indeed any finite graph embeds by one coordinate per nonedge assigning 0 and 2 to its endpoints and 1 elsewhere, plus binary identifiers to distinguish vertices without further separation.

For $t=0$ a terminal-only list has size at most $2^m$. At a full root put $k_i=\chi(G^m[S_i])$. For consecutive children every cross pair is distinct and confusable in $G^m$. In each coordinate the union of the two children and all terminals lies on an arc of three consecutive symbols. If one child uses two symbols at distance two, the other child and all terminals use their unique common neighbor. Larger distances within a child are impossible. Otherwise each child projects to a clique and the whole projection is a clique.

Color each arc by parity. Product coloring uses $2^m$ colors. The two children and each terminal require disjoint palettes, so $k_i+k_{i+1}+|E|\le2^m$. By the clique cover bound each child list after dropping its first letter has weight at most $k_i$. Thus the root has value at most
$$
 |E|+\frac{7}{2r}(2^m-|E|)\le\frac{7}{2r}2^m .
$$
Each added ordinary coordinate costs at most $7/2$ by restricting to the seven edges, forgetting that coordinate and dividing by two. For the lower bound take every ordinary $t$-tuple and every first tree letter. Copy these $t+1$ symbols into the first positions of the $B_m$ label and fill the rest from a fixed binary edge cube. This gives $7^{t+1}2^{m-t-1}$ words of tree length one by [Diagonal](DIAGONAL.md).

Independent review checked the proof and extended the upper bound to $X=\overline Y$ for a strong product $Y$ of graphs whose open neighborhoods are perfect. Replace $2^m$ by $\omega(Y)$. In each coordinate take the two projected sides, adding the terminals to the first. If they intersect, the union lies in a perfect closed neighborhood. If disjoint, the two sides are completely joined and each is in a perfect open neighborhood, so their union is perfect. Color the projections and multiply. This includes all triangle-free factors.

The reviewer also observed that padding leaves by independent triples preserves weight at $r=3$. Hence $\Phi_3(X)=\alpha(XL_n)/3^n$ for $n\ge |V(X)|-1$ by pruning. For the graphs above the depth-one optimum already gives
$$
 \alpha(G^t B_m L_n)=7^{t+1}2^{m-t-1}3^{n-1}\quad(n\ge1,\ 0\le t<m).
$$

## Price on ordinary powers

For nonempty $X$ put
$$
 a_n(X)=\alpha(X^n L_n),\qquad
 \ell_f(H)=\lim_n f(D_n)^{1/n}.
$$
The first sequence is supermultiplicative by concatenation. In the first differing block either an external letter separates or the first differing tree letter separates. The second limit is an infimum by submultiplicativity before roots since $D_{n+t}=D_n[D_t]$ contains the strong product.

For the comparison-preserving points $\mathcal F$ of [Common Factor](COMMON_FACTOR.md),
$$
 V(X)=\lim_n a_n(X)^{1/n}=7\min_{f\in\mathcal F}\frac{f(X)}{\ell_f(H)} .
$$
Indeed in that notation
$$
 a_n(X)/7^n=u(X^n,D_n)\le P(X^n,D_n)\le(V(X)/7)^n .
$$
The equality uses transitivity of $D_n$. For the final inequality take strong powers of the two arguments in the formula for $P$. The complement of $D_n^t$ is the disjunctive power of $L_n$, containing $L_{nt}$ as a spanning subgraph. Thus the corresponding independence number is at most $a_{nt}(X)$. Take roots. Taking $n$th roots now squeezes the spectral minima of $f(X)/f(D_n)^{1/n}$ to $V(X)/7$. Along factorial lengths these continuous functions increase to the claimed ratio. Nested compact sublevel sets justify taking the minimum after the limit.

Define the ordinary external price
$$
 \lambda=\sup_{d\ge1,m\ge0}
 \left(\frac{\alpha(G^m L_d)}{c^m}\right)^{1/d}.
$$
Then
$$
 3\le\lambda=\lim_{k\to\infty}V(G^k)/c^k
 =\frac7{\max_{f\in\mathcal F,\ f(G)=c}\ell_f(H)}\le c .
$$
The finite expressions are at most $c$ by forgetting the first-difference requirement. For any fixed $d,m$ append a code on $kd-m$ ordinary positions to the finite witness when $kd\ge m$. The normalized loss from this padding need not vanish. Instead repeat the witness $t$ times and fill all $(kd-m)t$ positions jointly. Fekete and taking $dt$th roots give the desired lower bound for each such $k$. The spectral formula follows by minimizing $7(f(G)/c)^k/\ell_f(H)$. Minimizers approach the face $f(G)=c$ by boundedness, and $\ell_f$ is upper semicontinuous as an infimum.

**Stopping test.** $\lambda\le r$ iff $\Phi_r(G^m)\le c^m$ for every $m$. Necessity for constant lengths follows from the definition. For a finite variable-length witness with $N_i$ leaves of length $i$, concatenate $t$ copies, keeping all external blocks and concatenating the tree words. At the first changed constituent either the external labels separate or both words already differ at a separating site before either ends. Thus words of the same total tree length $d$ give a code in $G^{mt} L_d$. If $\lambda\le r$ each total length contributes at most $c^{mt}$ after weighting, including length zero. Hence
$$
 \left(\sum_i N_i r^{-i}\right)^t\le (1+t\max\{i:N_i>0\})c^{mt}.
$$
Take roots. The converse uses just the constant lengths. In particular any finite tree with weight above $r^m$ on $G^m$ proves $c>r$. A universal induction would need to distinguish these powers from the induced subgraphs in B174.

## Reading the price

With the notation of [G88](../G88.md#the-two-orders-of-limits) we have
$$
 u=7/h_+\le\lambda\le 7/h_0\le7/h_*\le7/s\cdot c .
$$
Indeed $\ell_f(H)\le f(H)$ and equality holds on the closure of the selected points by [substitution](TRANSFER.md#substitution-is-multiplicative-at-the-selected-point) at each finite depth. Independent review also checked the following criterion. Equality $\lambda=u$ holds iff **some** maximizer for $h_+$ satisfies $f(D_n)=f(H)^n$ at every depth. This follows by attainment and the infimum formula. Strict improvement would force an exponential failure of this instance of [Vrana's property (L)](https://arxiv.org/abs/1903.01857) at every such maximizer. No such failure is assumed.

Thus $\lambda=c$ suffices for the conversion $s=7$ but cannot establish theta equality by itself, as the [G88 control](../G88.md#adjudication) already attains capacity in one letter. The pentagon analogue uses two instead of three for pruning and its square gives full price, with no linearity assumption on competing codes. The possible W32.3 complement cost remains explicit.

## Equal independence numbers can hide an exponential difference

Set $p=\log_2(7/r)\ge1$. Then $\Phi_r(X)\le\alpha(X)^p$. Indeed the child independence numbers obey $\alpha_i+\alpha_{i+1}\le A=\alpha(X)-|E|$. When $A>0$, scaling them by $A$ gives a point in the nonnegative polytope $z_i+z_{i+1}\le1$. With a zero entry the sum of $p$th powers is at most three by pairing along the remaining path. At an all-positive vertex all seven inequalities must be tight, hence all entries are $1/2$. By convexity the sum is at most $\max(3,7/2^p)=r$. The recursion gives at most $|E|+A^p\le\alpha(X)^p$ by induction, also when $A=0$.

For $D_m$ the bound is attained. Its independence number is $2^m$ by lexicographic composition, and all $7^m$ words with identical labels in $D_m$ and $L_m$ attain $(7/r)^m$. In contrast $B_m$ has the same independence number and $\Phi_r(B_m)=2^{m-1}7/r$. Thus replacing the strong input power by an ordered input power changes the price exponentially at $r<7/2$.
