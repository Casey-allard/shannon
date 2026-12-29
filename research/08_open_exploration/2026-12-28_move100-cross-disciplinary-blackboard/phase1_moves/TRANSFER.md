# Removing matched coordinates with lists

Use [G82 notation](../G82.md#mixed-capacity-and-the-diagonal). Let $c=\Theta(G)$ denote ordinary Shannon capacity, $G=C_7$, $H=\overline G$, $A=GH$ and $Z_b=\overline{A^b}$.

### One fixed graph detects a rate change

Equivalent conditions are

1. $R_G=c$,
2. $\Theta(GA)=7c$,
3. $\Theta(G\sqcup A)=c+7$,
4. $\alpha(G^n A^n)\le(7c)^n$ for every $n$.

Indeed 1 says there is a common spectral minimizer by G82. This is exactly 2 or 3 by compactness, duality and the individual lower bounds on both factors. Powering gives 4 and the converse. Compare [Schrijver's elementary sum/product theorem](https://arxiv.org/abs/2204.06853). Thus it suffices to strip along the ray $k=b$, allowing subexponential losses. G82 checks its first term. A single finite excess over $7^n\alpha(G^n)$ would not contradict 4.

### B169. One replacement per label loses exponentially

B168 priced weighted energies. Now start with a genuine mixed code in $G^k A^b$ of size $M$. Retain a subset $S$ of auxiliary labels after a uniform translation. Replace each retained label by a single word in $G^q$, preserving separation on **all** separated pairs of labels, and keep the external letters. The expected number of surviving words is $M|S|/49^b$. To prove $M\le 7^b c^k$ from this average and the ordinary capacity bound requires $|S|\ge 7^b c^q$ up to subexponential loss.

Every clique of $G^q$ pulls back to a clique of size at most $6^b$. Averaging translates of an edge cube gives
$$
 \frac{|S|}{7^b c^q}\le \min\{7^b/c^q,(6/7)^b(3.5/c)^q\}.
$$
For $q\ge5b/3$ the first bound decays exponentially since $(13/4)^5>7^3$. For $q\le5b/3$ the second does too since $(6/7)^3(14/13)^5<1$ and $c>13/4$. This applies to arbitrary subsets and joint encoders. It leaves open a tailored selection exploiting the external words, or lists of multiple outputs per label. For the pentagon the numerical separation fails as it should since $\omega(C_5\overline{C_5})=4$ and the two thresholds coincide at $q=2b$.

### A spectral point with exact regularized complement values

**Theorem.** Order all nonempty finite graphs up to isomorphism, starting with any prescribed finite list. Successively minimize each graph value over the compact set of graph spectral points left by previous minimizations. The unique point $f$ in the nested intersection satisfies, for every nonempty graph $X$ and every nonempty vertex-transitive $Y$,
$$
 \alpha(XY) f(\overline Y)\le |Y| f(X),\qquad
 \lim_{n\to\infty} f(\overline{Y^n})^{1/n}=|Y|/f(Y).
$$

The independent reviewer verified the list construction and derived the two-stage version. The following iterated limit gives the simultaneous result without selecting weights on a disjoint union.

**Join.** Take a code of size $M$ in $XY$ and a second code in $\overline Y W$. Apply a uniform automorphism to the latter's $\overline Y$ labels and join the codes on equal labels, keeping both external words. If the first external words are confusable, the first occurrences are identical or their labels separated in $Y$. In either case the matching labels are confusable in $\overline Y$. Thus confusability of the second external words would force identical second occurrences, hence equal labels and identical first occurrences too. The join is injective and separated. Each label now has a **list** of replacements, possibly empty.

Take $t$ copies of the first code and one second code in $(\overline Y)^t W^t$ with independent automorphisms in each position. When all first external letters are confusable the auxiliary pairs are confusable in the complementary graphs **in every block**. Thus
$$
 M^t\alpha((\overline Y)^t W^t)\le |Y|^t\alpha(X^tW^t).
$$
Taking roots gives $\alpha(XY)\Theta(\overline Y W)\le |Y|\Theta(XW)$ for arbitrary nonempty $W$.

**Selection.** Write $B_i$ for the enumeration, $c_i=f(B_i)$, and $m_j(U)$ for the minimum value of $U$ on the face after $j$ minimizations. By [Zuiddam duality](https://arxiv.org/abs/1807.00169), $m_0(U)=\Theta(U)$. Compactness gives
$$
 m_j(U)=\lim_{h\to\infty} m_{j-1}(B_j^h U)/c_j^h.
$$
Indeed the normalized minimum is bounded above by the next minimum, and any limit point of minimizers has value $c_j$ on $B_j$ since their values on $U$ are at least one. The normalized objective dominates their value on $U$. Substituting $B_j^h W$ for $W$ therefore propagates the join inequality from $m_{j-1}$ to $m_j$. Once $X,\overline Y$ have both been minimized, take $W$ to be the unit graph. This proves the first inequality.

**Rate.** For any fixed $W$, apply the first inequality to $W^n,Y^n$ and take roots. The diagonal gives the other direction, hence
$$
 |Y|/f(Y)\le\liminf_n f(\overline{Y^n})^{1/n}
 \le\limsup_n f(\overline{Y^n})^{1/n}
 \le |Y| f(W)/\Theta(WY).
$$
The supremum of $\Theta(WY)/f(W)$ equals $f(Y)$. The upper bound follows from multiplicativity. For the lower bound take $W=\prod_{i=1}^j B_i^{h_i}$, with $B_j=Y$, and send $h_1,\ldots,h_j$ to infinity in that order by the selection identity. This proves the theorem.

### What the two orders measure

Order $G,A$ first. Then $f(G)=c$, $f(A)=s=\min_{g(G)=c}g(A)$, and
$$
 \lim_b f(\overline{G^b})^{1/b}=7/c,\qquad
 \lim_b f(Z_b)^{1/b}=49/s.
$$
A catalytic gain occurs precisely when $s>7$, equivalently when the second limit is below seven. Reverse the order to obtain a point with $f(A)=7$ and $f(G)=R_G$. The two orders need not agree by compactness alone. In particular the theorem does not identify the value on a disjunctive power with the corresponding strong power. A proof that the first point obeys $f(H)\le7/c$ would suffice for conversion. The regularized identity only gives $f(H)\ge7/c$.

### Substitution is multiplicative at the selected point

The reviewer identified a further consequence. For arbitrary nonempty $Y,Z$ and their lexicographic product $Y[Z]$,
$$
 f(Y[Z])=f(Y)f(Z).
$$
Indeed combine an outer code on $(YW)^n$ and an inner code on $(ZU)^n$ in $(Y[Z]WU)^n$. Distinct outer codewords are separated in $W$ or by distinct nonadjacent first symbols in $Y$, which separate all pairs in the two corresponding fibers. Identical outer words allow the inner separation to work. Therefore
$$
 \Theta(YW)\Theta(ZU)\le\Theta(Y[Z]WU)\le f(Y[Z]) f(W) f(U).
$$
Take independent suprema in $W,U$ using the selection identity. The opposite inequality follows because the strong product is a spanning subgraph of the lexicographic product. This establishes [Vrana's property (L)](https://arxiv.org/abs/1903.01857) for this choice of minimizing point. It does not imply multiplicativity for the disjunctive product, which introduces edges even between distinct nonadjacent outer fibers.

### Delaying the second component

**Lexicographic products.** The reviewer gave a direct proof of the capacity equality implicit above. It answers the [comparison in Sason's paper](https://www.mdpi.com/1099-4300/28/9/994) without requiring spectral theory. We make no priority claim.

Choose $t$ words independently from a code in $(Y Z W)^k$, writing each as $(y_i,z_i,w_i)$. Send $t+1$ blocks $(y_i,z_{i-1},w_i)$ in $(Y[Z]W)^k$, fixing the missing boundary components. At the **last** differing message index $i$, separation in $Y$ or $W$ works immediately. Separation in $Z$ works in block $i+1$ because its outer words agree. Therefore
$$
 \alpha((Y[Z]W)^{k(t+1)})\ge\alpha((Y Z W)^k)^t.
$$
Send $t$ to infinity and optimize $k$. Edge inclusion gives the reverse capacity inequality. Thus either order of substitution preserves strong product capacity, even with an arbitrary external factor.

**Disjunctive products.** We can also handle a *single-letter* code in the stronger output graph $Y\vee Z$ where adjacency in either factor suffices. Use the same delay with $k=1$ and no external factor. At the first difference, if the two $y$ values are separated we are done since the preceding $z$ values agree. Otherwise the two $z$ values must be separated. Whenever the preceding $z$ values are separated, the only way to avoid output separation is for the current $y$ values to be adjacent. This forces another differing message and hence another separated $z$ pair. The fixed final $y$ values make this impossible. Consequently
$$
 \Theta(Y\vee Z)\ge\alpha(Y Z).
$$

Apply this to $G,H$ using the seven diagonal pairs. The complement $Z_1=H\vee G$ has capacity at least seven, and theta at most seven by vertex transitivity of $A$ and $\vartheta(A)=7$. Thus [universal stripping](../G82.md#what-universal-stripping-costs) gives
$$
 \alpha(X A)\le7\Theta(X)\qquad\text{for every nonempty }X.
$$
This works equally with the five-cycle and its complement. In particular $\alpha(G^{k+1}H)\le7c^k$ for every $k$. A strict catalytic excess needs at least two matched coordinates.

**Why parallel copies need work.** With two parallel lanes and just one message block, compare the diagonal input symbol vectors $(0,0)$ and $(1,2)$. In the first output block one lane has a $G$ edge and in the second one lane has an $H$ edge. Thus neither block separates in $Z_2$. Repeating this same pair at every message position gives the same failure for arbitrary length. Independent per-lane shifts cannot simply be declared simultaneous. Nor does the one-copy estimate iterate, since its right side already involves capacity.

### Two obstructions to extending the delay

Independent review supplied both reductions. The first changes parallel copies to arbitrary wiring. Suppose each free symbol appears once in a $G$ slot and once in an $H$ slot, with unused slots fixed. Represent output times as vertices and free symbols as edges joining their two placements. For a pair of messages delete unchanged edges and orient changed edges toward the placement witnessing separation. Every such partial orientation occurs by choosing differences zero, one or two independently. A row separates precisely at a nonisolated sink. This works for all messages iff the multigraph is a forest. A cycle can be oriented cyclically with everything else unchanged, including a loop or two parallel edges forming a cycle. Conversely a nonempty oriented forest has a nonisolated sink. Thus $t$ rows can carry at most $t-1$ unrestricted symbols this way. Correlated message sets change the premise.

The second allows arbitrary inputs to the two-factor delay after grouping the $2b$ factors of $Z_b$ into two disjunctive products $Y,Z$. For $b\ge2$ no such grouping has $\alpha(YZ)=7^b$. Let $Y$ contain $s$ factors $H$ and $t$ factors $G$, with $s\ge t$ after exchanging groups. Then $\omega(Y)=\alpha(G^s H^t)\ge 7^t 3^{s-t}$. Restrict a code to a translate of a maximum clique in $Y$ and project to $Z$. Averaging gives
$$
 \alpha(YZ)\le \frac{7^{s+t} 2^{b-s}3^{b-t}}{\alpha(G^s H^t)}
 \le 7^b(6/7)^{b-s}.
$$
In the opposite direction $\omega(Z)\ge7^{b-s}2^{s-t}$ gives $7^b(6/7)^t$. The remaining case $s=b,t=0$ improves strictly since $\alpha(G^b)\ge10\cdot3^{b-2}>3^b$. These are obstructions to obtaining the target from the single-letter lower estimate. They give no upper bound below seven per pair on the actual capacity.
