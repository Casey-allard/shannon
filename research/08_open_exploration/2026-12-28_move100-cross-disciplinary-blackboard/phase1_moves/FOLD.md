# B135 · When can distinct spectral peaks be counted separately?

[Moment inequality](LOOPS.md#recovering-the-full-rank-term-on-the-positive-side) · [Perturbations](NOISE.md) · [Checker](../checks/loop_mass.py)

B134 averages collisions between frequency labels under a random matrix. One might hope a careful estimate also makes the overlap negligible for the original pooled maps. Here is an exact obstruction, even if some correlations have already been accounted for.

Use ambient labels $z=(x,j)$, weights $p_z=U^{\otimes m}(x)W^{\otimes k}(j)$ and kernel $F=\ker\pi=\{(-H^\top j,j)\}$. Weight counts one per nonzero board pair and one per nonzero output coordinate. For fixed $q\ge2$, $r=q/(q-1)$ and any subspace $E\le F$, define
$$
 D(E)=\sum_{z+E}\left(\sum_{v\in E}p_{z+v}^{q-1}\right)^r .
$$
The outer sum uses one representative per coset. Thus $D(0)=Y_{q,m}$ and $D(F)$ is the cost in Young's inequality.

**Increment.** There is a constant $0<\eta_q<1$ independent of the matrix and the dimensions such that, for $v\in F\setminus E$ of weight $w$,
$$
 D(E+\langle v\rangle)\ge(1+\eta_q^w)D(E).
$$

To prove it, lift the inner sum to the full space as $b(z)$. Group seven old cosets into one new coset. For any two summands $u,t$, the excess of the new $r$th power over the sum of the seven old powers is at least $(2^r-2)\min(u,t)^r$, by monotonicity in each argument. Average over the seven adjacent pairs in direction $v$. Consequently the relative increase is at least
$$
 \frac{2^r-2}{7}\frac{\sum_z\min(b(z),b(z+v))^r}{\sum_z b(z)^r}.
$$

Fix the coordinates outside the support of $v$. On the remaining product space of size $n\le49^w$, $b$ is a nonnegative mixture of translates of the product of local weights to power $q-1$. Group equal translates, writing $M$ for the largest coefficient. Then $b\le nM$. The support of each local weight has full difference set in its alphabet, by the checker. Every translate of their product therefore contains two points separated by $v$. For the largest term both values of $b$ are at least $M c^{w(q-1)}$ for the smallest positive local weight $c$. The ratio on this slice is at least $c^{wq}/n^{r+1}$ whenever $M>0$. Sum over slices. One may take $\eta_q=(2^r-2)c^q/(7\cdot49^{r+1})$.

**Converse for linear distance.** For $k=O(m)$, having $D(F)/D(0)=1+O(e^{-\Omega(m)})$ for some fixed even $q$ is equivalent to minimum nonzero weight in $F$ being $\Omega(m)$, with the trivial kernel allowed. Necessity follows by taking one shortest vector first. For sufficiency, square the inner sum and apply subadditivity at exponent $r/2$. This bounds the relative excess by
$$
 \sum_{v\in F\setminus0}\prod_{i:v_i\ne0}
 \frac{\sum_x P_i(x)^{q/2}P_i(x+v_i)^{q/2}}{\sum_x P_i(x)^q}
$$
where $P_i$ is $U$ or $W$. Each is at most one with a unique maximum at zero. Every displayed local ratio therefore tends uniformly to zero as $q$ grows. Choose fixed even $q$ large enough to beat $|F|=7^k$ at the given relative distance. This equivalence concerns the overlap term only. It does not control the other two moment estimates.

**Application to B131.** Each output supplies a basis vector of $F$ of weight at most four. Starting at any subspace $E$, extend by such vectors to get
$$
 D(F)/D(E)\ge (1+\eta_q^4)^{k-\dim E}.
$$
For every fixed order, omitting a linear dimension of relations incurs an exponential multiplicative change. Even a single omitted direction forces a fixed relative error. This is a failure of the separate-peak estimate on the actual pooled networks. It does not exclude them as codes. The next comparison must use the folded mass itself or a different positive witness, and control the centered moment after removing the diagonal.
