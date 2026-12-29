# When extra input lengths stop helping

Use $G=C_7$, $c=\Theta(G)$ and the [least scaling extension](../G85.md#least-extension-of-the-proposed-partition-inequality). B169 excluded one replacement per matched label. Here we keep lists and optimize the price without assuming every spectral point respects list comparisons.

For every nonempty graph $X$ put
$$
 R_X^*=\min_{f(X)=\Theta(X)} f(G),\qquad D_r(X)=\lim_b E_r(X^b)^{1/b}
$$
over the graph spectrum. The limit exists by supermultiplicativity and fractional clique cover. For $c\le r<7/2$ with $r\le R_X^*$,
$$
 D_r(X)=\sup_{k\ge0,\ b\ge1}\left(\alpha(G^k X^b)/r^k\right)^{1/b}.
$$
Thus regularization eliminates all auxiliary input lengths on this interval, including at $c$ for **every** $X$.

## Proof

The lower bound follows from scaling, domination of independence and Fekete. Let $P(u)$ be the log of the right side at $u=\log r$. Taking all multiples of $(k,b)$ permits replacing independence by capacity. By [spectral duality](https://arxiv.org/abs/1807.00169),
$$
 P(u)=\sup_{s\ge0}\min_{(v,w)\in K}\{w+s(v-u)\},\qquad
 K=\{(\log f(G),\log f(X))\}.
$$
Rational $s=k/b$ suffice by continuity. This is the lower boundary of the convex hull of $K$ up to its leftmost minimum. Indeed the boundary there is convex and nonincreasing, with supporting slopes $-s\le0$ in the interior. Use zero slope at the right endpoint and $s\to\infty$ at the left by compactness.

For a spectral point $f$ selected by [successive minimization](TRANSFER.md#a-spectral-point-with-exact-regularized-complement-values), every rule on $Y$ satisfies
$$
 \sum_i M_i (f(G)/7)^i\le f(Y).
$$
On the induced graph $Y_i$ of labels used at length $i$, the join inequality of Transfer with auxiliary $\overline{G^i}$ gives $M_i f(G)^i\le7^i f(Y_i)$. Sum by separation of classes, additivity and monotonicity.

Independent review suggested a supporting tangent. Apply it to each fixed nonempty rule on $Y=G^n X^a$, $a\ge1$. The function
$$
 h(z)=a^{-1}\log\left(\sum_i M_i 7^{-i} e^{(i-n)z}\right)
$$
is convex by Hölder and satisfies $h(v)\le w$ at every selected pair. If $h'(u)\ge0$, select in order $(X,G)$ to obtain $h(u)\le h(\log R_X^*)\le\log\Theta(X)\le P(u)$. Otherwise put $s=-h'(u)$. At each selected pair the tangent gives $h(u)\le w+s(v-u)$. Select first $G^k X^b$ for rational $k/b$ tending to $s$. These pairs minimize $w+(k/b)(v-u)$ and $v$ is bounded, so $h(u)\le P(u)$ again. Supremizing proves the upper bound.

## The complement

Take $H=\overline G$, $A=GH$. Then $R_A^*=R_G$ in [G82 notation](../G82.md#mixed-capacity-and-the-diagonal). For $c\le r\le T$,
$$
 D_r(A)=rD_r(H)=\sup_{k\ge0,\ b\ge1}\left(\alpha(G^k A^b)/r^k\right)^{1/b}.
$$
Indeed for $R_G\le r\le T$ G82 supplies a spectral point with $f(G)=r$, $f(H)=7/r$. Here $f(\overline{G^i})\le f(H)^i$ since the complement after powering contains $H^i$ as a spanning subgraph. Thus each length contributes at most $f(Y_i)$ directly by multiplicativity. The diagonal gives the reverse on powers of $A$, so $E_r(A^b)=7^b$. The right side is seven there by definition of $R_G$.

Consequently $D_r(H)$ first reaches $7/r$ exactly at $R_G$. At $c$ the value $D_c(A)$ equals the second minimum from Transfer. A strict excess requires an ordinary mixed code with $\alpha(G^k A^b)>7^b c^k$. Arbitrary length partitions alone cannot bypass the conversion problem. Neither $R_G=c$ nor a numerical value follows.

The argument uses no independence formula for $X^b$, allowing nonlinear keyed codes and graphs with a Haemers gap. For the pentagon as base, the diagonal and square force the analogous complement interval up to theta to be a singleton.

## Finite conversion by cyclic shifts

The tangent has an operational interpretation. For a fixed rule on $G^n X^a$ put $d=n-i$, $h_d=M_i/7^i$, $F=\sum_d h_d r^{-d}>0$ and $p_d=h_dr^{-d}/F$. Then $\mu=\sum d p_d=-a h'(\log r)$. Choose any counts $b_d$ on this support summing to $B\ge1$. Write $S=\sum d b_d$, $S_+=\max(S,0)$ and $S_-=\max(-S,0)$. There is a finite lower bound
$$
 \alpha(G^{n+S_+} X^{aB})\ge
 \frac1B\binom{B}{(b_d)_d}\prod_d h_d^{b_d}\ \alpha(G^{n+S_-}).
$$

Indeed for $j\ge n$ the translated join after lifting gives
$$
 \alpha(G^j X^{a l})\ge\sum_d h_d\alpha(G^{j-d} X^{a(l-1)})\qquad(l\ge1).
$$
The auxiliary graph in the join is $X^{a(l-1)}$. Iterate retaining only paths with each partial sum at most $S_+$. Every ordering of the multiset admits a cyclic shift of this kind, starting immediately after a maximal partial sum including the empty prefix. Before wrapping, differences are nonpositive, and after wrapping they are at most $S$. Thus at least a fraction $1/B$ of the distinct orderings work, including for periodic words. The residual length is $n+S_-$. This is a code construction by averaging, since at each join some translation achieves at least the mean.

For $\mu>0$ choose counts within bounded rounding error of $Bp_d$. Then $S>0$ eventually. Dividing the displayed bound by $r^{n+S}$ gives $F^B$ times $\alpha(G^n)r^{-n}/B$ times the multinomial probability of those counts under $p$. This probability decays at most polynomially by Stirling for the fixed support. At zero mean both residual lengths stay bounded, with the same exponential conclusion. For negative mean at $r=c$, Fekete gives $\alpha(G^{n+S_-})/c^{n+S_-}=\exp(o(B))$, again sufficient. Thus the endpoint formula at $c$ also follows without spectrum selection.

In particular for $X=A$ and $r\le T$, every rule with $F>7^a$ has $\mu>0$ by convexity and the theta price at $T$ (such a rule requires $r<T$). Consequently one obtains an ordinary mixed excess for sufficiently large finite $B$, even using one word at the residual length. The construction still outputs $A^{aB}$ factors. It does not remove the complementary symbols from the code.
