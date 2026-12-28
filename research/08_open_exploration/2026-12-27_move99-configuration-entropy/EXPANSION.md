# A stronger normalization and a restriction on translations

[M99.29](CLIQUES.md) permits transitive output sets. Can one search only translation orbits? B12 rules out estimating the additive energy of a putative optimal code against the full ternary cube by a fourth moment. Here the fourth moment belongs to an actual **binary clique**, and we measure how much the output set changes under differences inside that clique. This is a restriction on a sufficient witness.

## One may require the degree and clique size to agree in log rate

In (3) of M99.29 we may additionally require
$$
 D/\omega(S)=e^{o(n)}.
$$
Indeed pass through (4). Use the law on the disjoint retained lists with $\ell$ labels and $L$ options each. It has $H(Z)=\log(\ell L)$, $H(Z\mid B)=\log L$ and $J(Z)\ge\log\ell-\log(1+\rho)$ if other-list degree is at most $\rho L$. Take the type class in the proof of (2) to (3) on $N$ copies. Its degree is at most
$$
 \exp(N(\log L+\log(1+\rho))+O(\log N))
$$
and it contains a clique of size $\exp(N\log L+O(\log N))$. Choose $N$ after each list system to make all normalized type errors vanish. The excess rate $\log(1+\rho)/n$ vanishes as well. This may replace the original transitive set by a different set in a different dimension.

Equivalently seek **one block law at each length of a subsequence** with conditional clique supports,
$$
 J(Z)=nP-o(n),\quad H(Z\mid B)\ge cn,\quad
 H(Z)-J(Z)-H(Z\mid B)=o(n)
$$
for some fixed $c>0$. The last difference is nonnegative by sampling two conditionally independent words given $B$ and applying data processing. The same list law just proved necessity for positivity, and sufficiency follows from M99.29. Neither formulation requires a value of $P$ as input if $nP$ is replaced by $\log A_n$.

## A finite expansion estimate

Let $S$ be any nonempty word set of average closed degree $D$ and $C$ any nonempty clique of size $L$. If $a,b$ are independent uniform members of $C$, then
$$
 \mathbb E\frac{|S\cap(S+a-b)|}{|S|}\le \frac{\sqrt D}{L^{2/3}},
 \qquad
 |S+C|\ge |S| L^{2/3}/\sqrt D.
$$
Write $r_X(v)$ for the number of ordered differences equal to $v$ in $X$ and $E(X)=\sum_v r_X(v)^2$. A clique fits in a translated binary box. For every binary subset,
$$
 E(C)\le L^{8/3}.
$$
To prove this, split on the last bit into slices of energy $E_0,E_1$. Zero last difference contributes at most $E_0+E_1+2\sqrt{E_0E_1}$. Each other last difference contributes $\sum_v r_0(v)r_1(v)\le\sqrt{E_0E_1}$, by rearranging equal cross differences. Thus induction from dimension zero needs only
$$
 a^{8/3}+b^{8/3}+4(ab)^{4/3}\le1,\quad a+b=1,\quad a,b\ge0
$$
for slice proportions. The tangent bound $a^{2/3}\le1-2b/3$ and its reverse-index counterpart give $1-8ab/3$ for the first two terms together. Use $4(ab)^{1/3}\le4^{2/3}<8/3$ for the rest.

All differences in $C$ are ternary. Since $r_S(v)\le|S|$ and $\sum_{v\ \mathrm{ternary}} r_S(v)=|S|D$, Cauchy gives
$$
 \sum_v r_S(v)r_C(v)\le |S|\sqrt D\,L^{4/3}.
$$
The left side divided by $|S|L^2$ gives the mean overlap. It also counts equal sums in $S+C$ before division. A second Cauchy inequality proves the sumset estimate.

## Consequences for the normalized target

Take a maximum clique inside a normalized witness. Mean overlap is at most $L^{-1/6}e^{o(n)}$ and expansion at least $L^{1/6}e^{-o(n)}$. The bound applies to every such clique. In particular let $H=\{h:S+h=S\}$. Each coset of $H$ contains at most $D^{3/4}$ members of the clique. Indeed a nonempty intersection $C'$ satisfies $|C'-C'|\ge |C'|^{4/3}$ by the energy estimate and Cauchy. Every one of these differences preserves $S$ and contributes a distinct closed neighbor to every point. Thus $S$ occupies at least $L/D^{3/4}=L^{1/4}e^{-o(n)}$ distinct cosets. A translation orbit or subexponentially many orbits under a translation subgroup cannot serve **in this normalization** at positive list rate.

This says nothing against arbitrary linear codes attaining capacity or transitive sets before normalization. In particular the type-class replacement uses coordinate permutations. The same local calculation holds on the pentagon, where M99.29 already precludes a positive rate. No general multiplicative invariant is asserted.
