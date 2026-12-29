# A common auxiliary graph for a relative comparison

[Stage 18](../../../02_discovery_stages/stage18/round1/spectrum_r1.md) maximized a ratio over the external graph. Here the encoder chooses one common factor **before** the external graph is chosen adversarially. This generalizes the one-sided [binomial construction](BINOMIAL.md). It distinguishes a finite replacement that works in every context from the restricted first increment in [Ratios](RATIOS.md).

For nonempty graphs put
$$
 u(X,Y)=\inf_U\frac{\alpha(XU)}{\alpha(YU)},\qquad
 P(X,Y)=\sup_W u(XW,YW),\qquad B=X\sqcup Y .
$$
All auxiliary graphs are finite nonempty. Every $u$ is computable by the [finite minimax](BINOMIAL.md#a-finite-optimization-and-an-ordinary-code). Then
$$
 u(X B^n,Y B^n)\nearrow P(X,Y)
 =\lim_{k\to\infty} u(X^k,Y^k)^{1/k}\le q(X,Y).
$$

## Constructive proof

The terms inside the root are supermultiplicative by replacing factors successively, and bounded by $|X|^k$. Call the limit $p$. If $W$ guarantees ratio $r$, then
$$
 |W|\alpha(X^k U)\ge\alpha(X^k WU)\ge r^k\alpha(Y^k WU)\ge r^k\alpha(Y^k U).
$$
Thus $P\le p$. Taking $U=V^k$ in the definition at powers also gives $p\le q$.

For the reverse, take $0<r<p$ and fix $k$ with $u(X^k,Y^k)>r^k$. Give $i\in[0,N]$ weight
$$
 w_i=\binom Ni\alpha(X^i Y^{N-i}U).
$$
For any $0<a<a'<r/(1+r)$ there is $\eta>0$ so for large $N$ and $i\le a'N$,
$$
 w_{i+k}/w_i\ge r^k\binom N{i+k}/\binom Ni\ge1+\eta .
$$
Indeed the limiting lower bound is $(r(1-a')/a')^k>1$. Shift every index $i\le aN$ by the same $k\lfloor(a'-a)N/k\rfloor$. This injection shows exponentially small normalized lower-tail mass uniformly in $U$. The normalized mean of $i/N$ is
$$
 \frac{\alpha(X B^{N-1}U)}{\alpha(X B^{N-1}U)+\alpha(Y B^{N-1}U)}
$$
by binomial expansion. Its uniform limit inferior is at least $r/(1+r)$ by letting $a$ increase. Take odds and let $r$ increase to $p$. The finite ratios increase weakly by restricting the auxiliary graph. This proves the formula without exchanging an infimum and a pointwise limit.

## Which spectral points are tested?

Let $\mathcal F$ be graph spectral points preserving every comparison $U\preceq V$ defined by $\alpha(UW)\le\alpha(VW)$ for all $W$. Then
$$
 P(X,Y)=\min_{f\in\mathcal F} f(X)/f(Y).
$$
Indeed this is a Strassen preorder. It agrees with ordinary comparison on edgeless graphs, is compatible with disjoint union and strong product by the universal quantifier, and $U\preceq |U|V$ for nonempty $V$. It contains separation-preserving maps. The [asymptotic spectrum theorem](https://arxiv.org/abs/1807.00169) therefore applies. If a positive rational $a/b$ is below the minimum, then $(aY)^k\preceq m_k(bX)^k$ with $m_k^{1/k}\to1$, using integer coefficients for disjoint copies. This implies $p\ge a/b$. Conversely clearing denominators at every power bounds the root by each spectral ratio. Compactness follows from closed comparisons. By [G86](../G86.md#comparison-and-finite-tests), homogeneity under constant independent blowups suffices for membership, so the selected points of Transfer qualify. We do not require that every spectral point qualify.

## A precise cost for replacing complement letters

For $G=C_7$, $H=\overline G$, $c=\Theta(G)$ and integer $d\ge0$, transitivity of $H^k$ gives
$$
 J_d=7 P(G^d,H)
 =\lim_k\alpha(G^{dk}G^{\vee k})^{1/k}.
$$
Here $G^{\vee k}=\overline{H^k}$ uses strict adjacency in any slot. The finite identity follows by the translated join and the diagonal as in [Diagonal](DIAGONAL.md). This asks how much ordinary rate survives strengthening one group of coordinates to a disjunctive power.

Put $h_+=\max_{f\in\mathcal F, f(G)=c} f(H)$ and $h_-=\min_{f\in\mathcal F, f(G)=c} f(H)$. Then
$$
 3\le J_d/c^d\nearrow 7/h_+\le7/h_-\le c .
$$
The lower bound uses the independent triple on every disjunctive coordinate. For the limit minimize $7(f(G)/c)^d/f(H)$ on the compact set. Minimizers approach the face $f(G)=c$ since $f(H)$ is bounded, and the factor raised to $d$ is at least one. The diagonal gives $f(G)f(H)\ge7$. Finally $c h_-=s$ of Transfer since the order $G,A$ attains that minimum.

Consequently recovering the full price $c$ in this limit would imply $s=7$. A shortfall would only establish that **some** comparison-preserving minimizing point has $f(H)>7/c$. The conversion question asks whether **every** minimizing point does. This quantifier matters. At $d=0$ the value is exactly three since each coordinate projection must be independent. At $d=1$ fractional clique cover gives $J_1\le 3(7/2)=10.5<c^2$, using a clique cover on the ordinary factor and then projection. Thus one ordinary coordinate per strengthened coordinate has strict loss even allowing arbitrary common factors.

For the pentagon $d=1$ already gives five by taking independent five-word squares on the pairs. If any ordinary coordinate fails to separate a differing pair of square words, its corresponding disjunctive coordinate separates, and no disjunctive coordinate has strict adjacency when all ordinary coordinates are confusable. The upper bound follows from the ordinary capacity. The proof assumes no linearity of the words and no equality of general capacity with theta.

For general $d$ the same product construction gives $J_d\ge\alpha(G^{d+1})$. Indeed if ordinary outputs are confusable in every block, each differing constituent codeword must separate in its single distinguished letter while identical constituents have equal distinguished letters. The fractional cover argument gives $J_d\le3(7/2)^d$. This is the W32.3 complement constraint in the direction of replacing $H$; it cannot be applied with the opposite inequality. For general graphs including Haemers examples the spectral statement uses the full comparison preorder, with no identification of its minimizing point with theta.
