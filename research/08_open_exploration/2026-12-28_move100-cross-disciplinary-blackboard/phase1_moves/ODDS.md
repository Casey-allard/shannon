# Sharp cost of replacing a shared letter by an edge

[B92](SPLIT.md) rules out unconditional projection packing on a prescribed sublinear scale. Here every test keeps a common letter. [G36](../G36.md) asks whether one can reuse it across many blocks for the cost of observing an edge. The proposed inequality fails even for **every randomized partial revelation that ever leaves two neighbors possible**, on a single family of examples with clique outputs. We determine the sharp loss for a class of joint graphs. A second application concerns [actual assignments](ASSIGNED.md).

## Accounting

Use [FACTOR](FACTOR.md) notation for the log optimum $F$. For uniform letter $U$ and arbitrary graph-valued block $J$ put
$$
 A=F(U)+\mathbb E_u F(J\mid u)-F(U,J)\ge0,\qquad F(U)=-\log T.
$$
Tensor optimal complementary vectors of $U$ with conditional complementary vectors of $J$ chosen separately for each $u$. They are orthogonal on distinct confusable pairs. Their log upper bound on $F(U,J)$ is exactly the sum of the two optima.

In a separated full code with prefix $U$ and disjoint remaining blocks $J_i$, the sum of $|J_i|\log T+F(U,J_i)-F(U)$ is at most $\Delta+H(U)-\log T$. Condition on $U$ once, apply disjoint packing to the remaining code and drop the nonnegative $A_i$. Fill in omitted sites as singletons with nonnegative increments.

For $Z$ revealing a uniformly chosen incident edge, conditioning preserves separation on the remaining sites and costs only $\log(7/(2T))$ by [PREDICTION](PREDICTION.md). To replace the conditional bound separately for each block one would like
$$
 F(U,J)-F(U)\le \mathbb E_z F(J\mid z).
$$
Equivalently $A$ must pay the average over edges of
$$
 B_{uv}=\tfrac12[F(J\mid u)+F(J\mid v)]-F(J\mid U\in\{u,v\}).
$$
This convexity gap can be positive even at $A=0$. The counterexample concerns this termwise comparison. It leaves open using full separation in a joint estimate.

## Sharp result

Assume $A=0$ and each conditional support of $J$ is independent. Set $\gamma=1/(2\cos(\pi/7))$ and define
$$
 f_g(t)=\frac{t}{g^2+(1-g^2)t},\qquad
 \Psi(g)=\int_0^1\frac12\left[f'_g(t)\log\frac{2f'_g(t)}{1+f'_g(t)}
                  +\log\frac2{1+f'_g(t)}\right]dt .
$$
Each $B_{uv}\le\Psi(\gamma)$, and the supremum of the **minimum** over all seven edges equals the same constant, about $0.05462$ nats. A finite example gives over $0.05379$, exceeding the single edge observation charge $\log(7/(2T))<0.05355$. The comparison concerns two different terms and does not itself imply a bound on capacity.

### Why a signed contraction appears

Write $p_{ui}$ for the law of label $i$ **conditional** on row $u$. In an optimal joint representation $a_{ui}$ the vectors within each row are orthonormal. Use positive handle overlaps with $h$. Put $c_u=\sum_i\sqrt{p_{ui}}a_{ui}$. These unit vectors are orthogonal at nonadjacent distinct letters. Jensen gives
$$
 F(U,J)-\mathbb E_u F(J\mid u)
 \le \tfrac17\sum_u\log\langle h,c_u\rangle^2\le-\log T.
$$
Equality gives $\langle h,c_u\rangle=1/\sqrt T$ by uniqueness of the log maximum and symmetry. Their Gram is $K=I+\gamma A(C_7)$ by [ORDERS](ORDERS.md#prefix-geometry). In particular the linear combinations at frequencies $\pm3$ vanish. Take their inner products with any $a_{ui}$. Only rows $u-1,u,u+1$ occur. The two real equations fix both neighbor overlaps to $\gamma\sqrt{p_{ui}}$.

For neighbors $u,v$ let $p,q$ be the conditional laws. The cross Gram $R$ of their orthonormal families has operator norm at most one and
$$
 R\sqrt q=\gamma\sqrt p,\qquad R^\top\sqrt p=\gamma\sqrt q .
$$
It vanishes on pairs separated in $J$. No entrywise positivity is assumed.

### A sharp bound on every empty rectangle

If a rectangle of $R$ is zero and its sides have probabilities $a,b$, then
$$
 \gamma^2 ab\le(1-a)(1-b) . \tag{1}
$$
Apply the contraction to the two square-root weighted indicators after subtracting their components along $\sqrt p,\sqrt q$. The centered pairing equals $-\gamma ab$ and the norms are $\sqrt{a(1-a)},\sqrt{b(1-b)}$. Zero masses are harmless. This keeps the two sizes separately, unlike optimizing only their sum in a matching estimate.

### From cuts to entropy

For an edge $u,v$, distinguish the two copies of any shared label. This leaves the log optimum unchanged. Copies can use one vector, and conversely the best-overlap copy can represent both because their closed neighborhoods coincide in the two-row graph. Let $P=(p/2,q/2)$. The edge graph is bipartite. Its complementary body consists exactly of weights $0\le b_i\le1$ with $b_i+b_j\le1$ on confusable cross pairs, by the threshold decomposition in [SPLIT](SPLIT.md). Theta duality gives
$$
 B_{uv}=\max_b\sum_i P_i\log(2b_i).
$$
Indeed $F(J\mid\text{edge})=-H(P)-\max\sum_i P_i\log b_i$.

More generally replace $\gamma$ in (1) by $0<g\le1$. Let $X$ be $b$ on the left and $Y$ be $1-b$ on the right. For every $s$, the rectangle $X>s,\ Y\le s$ has no edge. Hence
$$
 \Pr(X>s)\le f_g(\Pr(Y>s)).
$$
Write $y(t)$ for the decreasing quantile of $Y$ on $(0,1)$. Under density $f'_g$ its upper tails dominate those of $X$. The objective is therefore at most
$$
 \tfrac12\int_0^1\left[f'_g(t)\log(2y(t))+\log(2(1-y(t)))\right]dt\le\Psi(g).
$$
Maximize pointwise at $y=f'_g/(1+f'_g)$. Use truncated logs and take limits at endpoints. Substituting $g^2+(1-g^2)t$ gives
$$
 \Psi(g)=\log\frac{2}{1+g^2}-
 \frac{2g^2\log g+2g(\pi/2-2\arctan g)}{1-g^2}
$$
for $g<1$, with $\Psi(1)=0$.

### Simultaneous sharpness with actual confusability graphs

Choose a partition $0=t_0<\dots<t_d=1$, $g\in[\gamma,1)$, and let $q_i=t_i-t_{i-1}$, $p_i=f_g(t_i)-f_g(t_{i-1})$. A row has two independent indices, outgoing with law $p$ and incoming with law $q$. Across the oriented edge $u\to u+1$ allow confusability exactly when the outgoing index on the left is **at least** the incoming index on the right. Within each row distinct labels separate. Labels include the row name. Take all nonneighbor rows separated. Any such finite graph is physically realizable by heptagon tuples, using one coordinate per nonedge with 0 and 2 at the endpoints and 1 elsewhere, and binary digits for distinct labels. A separating suffix may be appended. This construction witnesses a prefix, with no claim of a good global rate.

For law $p$ form centered normalized prefix vectors
$$
 e_i^p=\frac{\mathbf1_{[1,i]}\sqrt p-P_i\sqrt p}{\sqrt{P_i(1-P_i)}},\qquad P_i=f_g(t_i),\quad i<d .
$$
Use $Q_i=t_i$ for $q$. The two bases of the respective centered spaces have identical Gram matrices. For $i\le j$ the inner product is the square root of the ratio of the odds at $i$ and $j$, and all odds are rescaled by the same $1/g^2$. Let $W$ map the $q$ basis to the $p$ basis isometrically and kill $\sqrt q$. Then
$$
 R=\gamma\sqrt p\sqrt q^\top+(\gamma/g)W
$$
is a contraction, zero for $i<j$. For $k\le l$ the weighted rectangle of rows $\le k$ and columns $>l$ has sum
$$
 \gamma P_k(1-Q_l)-(\gamma/g)\sqrt{P_k(1-P_k)Q_l(1-Q_l)}
       \langle e_k^p,e_l^p\rangle=0 .
$$
Use successive differences to obtain the individual zeros.

In the row space $\mathbb R^d\otimes\mathbb R^d$, send the constant unit vector $\sqrt p\otimes\sqrt q$ to the cycle vector $c_u$ of Gram $K$. The centered outgoing space tensored with the incoming constant and the incoming centered space tensored with the outgoing constant go to separate edge spaces, perpendicular to the cycle. In each edge space realize the two incident centered families with cross Gram $(\gamma/g)W$ on their centered domains. This is possible by the contraction bound, using a fresh orthogonal complement for the residual. Put doubly centered spaces in private orthogonal directions. Thus the images of standard basis vectors are orthonormal in each row. For neighboring rows $(i,j)$ and $(k,l)$ the inner product is $\sqrt{q_j p_k}\,R_{il}$, as required. The cycle handle gives squared overlaps $p_i q_j/T$, proving $A=0$.

Set the left weights to $p_i/(p_i+q_i)$ and the right weights to $q_l/(p_l+q_l)$. The ratios $p_i/q_i$ decrease, so every edge constraint holds. The value is the Jensen–Shannon divergence of $p,q$. As the mesh tends to zero with $g=\gamma$ this approaches $\Psi(\gamma)$. For $g=111/200$ and the eight-bin partition in [the checker](../checks/odds.py) rational interval arithmetic gives the advertised strict comparison.

Finally for any clique channel depending only on $U$ that sometimes leaves an adjacent pair possible, the conditional gap there is strictly positive for any nontrivial partition above with $g<1$. Equality of the convexity inequality would require one common optimizer on both rows. Its entries would have to be the conditional probabilities on each independent row. But the union of the left prefix through $i$ and right suffix after $i$ is independent and has required total $P_i+1-Q_i>1$. This also defeats asymmetric edge probabilities and arbitrary mixtures with exact letter revelations. The pentagon has the same construction at its own $\gamma$ and null frequencies $\pm2$. No statement equating the two cycle rates or giving a new spectrum value on W32.3 or the Haemers graph follows.
