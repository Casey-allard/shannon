# Collision energy after discarding a fixed fraction

The [uniform overlap calculation](../../2026-12-28_move100-cross-disciplinary-blackboard/G104.md#uniform-overlap-after-translation)
retains the entire noise law and charges its collision entropy.
Here discard any prescribed fraction of mass. The transition
then depends on Shannon entropy. This yields a finite variant
of [singular output](SINGULAR_OUTPUT.md) with unread letters.

Use $P=I+uA_{C_7}$, $s=1+2u$ and $T=7/s$. Choose a deterministic
schedule of queried sites A with $k_t=\rho t+O(1)$ queried in
each prefix, $0<\rho\le1$, and let B be its complement.
Take X uniform on a separated code. With independent iid noise
of law q on A, let $\mu$ be the law of $(Y,X_B)=(X_A+Z,X_B)$.
For $0<\alpha<1$ put
$$
 K=(7I)^{\otimes A}\otimes(TP)^{\otimes B},\qquad
 E_\alpha=\min_{0\le\nu\le\mu,\ \|\nu\|_1\ge\alpha}\nu^T K\nu,
 \qquad D=T\exp[-\rho(H(q)-\log s)].
$$
The variables in the minimization are subprobabilities. Assume
$\operatorname{Var}(\log q(Z_1))>0$. For any $\alpha>1/2$,
$$
 \Theta(C_7)>D
 \quad\Longleftrightarrow\quad
 \text{some codes of unbounded lengths have bounded }E_\alpha.
$$
The right side can use schedules chosen in advance. The obstruction
below holds for arbitrary schedules with the same count at n.

## Below or at the threshold

Lift any retained submeasure to the pair (X,Z) by retaining the
fraction $\nu/\mu$ at each output, zero on zero atoms. The kernel
is entrywise nonnegative. Each latent atom of probability w
contributes at least its squared retained mass times $T^n s^{k_n}$
from its own diagonal term. For any collection of atoms satisfying
$T^n s^{k_n}w\ge e^b$, the sum is at least $e^b$ times the square
of the total retained mass there, by Cauchy–Schwarz against w.

If $\Theta\le D$, the code size is at most $D^n$, so on a random
atom the log of the left side is at least
$$
 \sum_{i\in A}(\log q(Z_i)+H(q))-O(1).
$$
For some fixed $c>0$ the probability of exceeding $c\sqrt n$
is greater than $1-\alpha$ by a fixed margin for large n by the
central limit theorem. Thus $E_\alpha\ge c'\exp(c\sqrt n)$.
For $\Theta<D$ the linear slack gives exponential growth for
every positive retained fraction by the law of large numbers.

## Above the threshold

Fix a separated base of length d and rate $R>D$, use random
translated trees of depth m, and put $g=\log(T/R)$. Retain only
noise paths satisfying at all block boundaries t
$$
 W_t=gt+k_t\log s+\log q^{\otimes k_t}(Z_{A\cap[1,t]})
 \le b-\epsilon t.
$$
Here $\epsilon>0$ is smaller than $\log(R/D)$ and a finite b
works uniformly in m. Indeed for small positive h,
$\mathbb E\exp(h(W_t+\epsilon t))$ decays geometrically since
the derivative at zero of the log moment per letter in the
limit is $\log(D/R)+\epsilon<0$. Apply Markov and sum over t,
increasing b to give retained probability at least $\alpha$.

For two uniform paths sharing t complete letters before the
fork block, the fraction of such pairs is at most $R^{-t}$.
The prefix kernel vanishes unless the two noise prefixes coincide.
Given the first noise this costs the second its prefix probability,
and the nonzero prefix factor is $T^t s^{k_t}$. The fork block
costs at most $7^d$ and each later coordinate averages to one
by independent uniform translations off the path. Discard the
second retention test for an upper bound. Thus the expected
contribution is at most $7^d e^{b-\epsilon t}$, also valid for
identical paths at $t=n$. Summation bounds the expected retained
energy uniformly in m, and hence gives the required codes.

## Arbitrarily small retained fractions on trees

On trees of a fixed base with $R\le D$ one can strengthen the
endpoint to **every** fixed $\alpha>0$. Stop at the first block
boundary with $W_t\ge b$ for fixed positive b. The hitting
probability tends to one by positive drift or, at zero drift,
by the disjoint-block centered fluctuation argument of
[singular output](SINGULAR_OUTPUT.md#the-endpoint-obstruction).
For changing schedules with uniformly bounded discrepancy, index
the centered walk by query number. Consecutive block samples skip
at most d trials and the deterministic drift error is bounded.

Group stopped paths by t, input prefix and noise prefix. The
untrimmed mass of each group G is $w_G=R^{-t}q^{\otimes k_t}(z)$.
Its prefix kernel factor satisfies $T^t s^{k_t}w_G\ge e^b$.
On the suffix the kernel dominates the all-ones matrix in PSD
order, by the constant eigenvector, row sums and positivity of
all other eigenvalues in the weak sense. Thus a group retaining
mass $m_G$ contributes at least $e^b m_G^2/w_G$. Drop cross terms
by entrywise nonnegativity. For large m the retained stopped
mass is at least $\alpha/2$, giving $E_\alpha\ge e^b\alpha^2/4$.
Now send b to infinity. For arbitrary finite codes the prefix
fiber sizes need not match the tree, hence the separate
$\alpha>1/2$ condition at equality above.

This characterization does not supply an independent divergence
proof for any $D<T$. The diagonal argument used a cardinality
bound. To improve that bound one must obtain divergence without
assuming it, for example from unavoidable off-diagonal mass.
