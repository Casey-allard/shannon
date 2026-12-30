# All exterior fields, inverse moments and private targets

[Earlier covering radius](DEEPEST_HOLE.md) · [G228](../G228.md) · [Checks](../checks/private_radius.py)

The [Keller example](KELLER_CLOSURE.md) misses a whole translate.
Here the code is maximal by inclusion and **every** ambient word
has a contributor. [Move 7b](../../2026-12-23_move7b-s4-jammed-core-d6-packing/README.md)
counted singletons in direct products. [G218](../G218.md) used
independent trees with terminal tags under a strictly positive
output kernel. A zero in the present kernel can erase an entire
tagged tree. We use no tags. The premise we change is that a
weak field must repeat at each depth. Independent continuations
let several branches compensate. A sole contributor can force the
weakness to persist.

## Results

Use $u=1/(2\cos(\pi/7))\le s\le1$, $T=7/(1+2u)$,
$k=(1+2s)/7$, $W=(I+sA)^{\otimes n}$. For a separated code C put
$F_C(z)=\sum_{x\in C}W(z,x)$. This is exactly $Wp/E$ for its
uniform law p. Expectation over z is uniform. Write
$$
 L_t(C)=(\mathbb E_z F_C(z)^{-t})^{-1/t}\quad(0<t<\infty),
 \qquad L_\infty(C)=\min_z F_C(z).
$$
A zero field sets all these means to zero. Define
$P_t(s)=\lim_n\max_C L_t(C)^{1/n}$. Products give supermultiplicativity,
maximal codes give positivity, and the arithmetic mean is $|C|k^n$.
The limit equals the supremum over n.

For maximal B of length d let N count contributors at a target.
Call the target private if N is one, write w for that sole weight,
and let h(B) be the largest distance from a private target to its
contributor. Centers count. Put
$$
 D_t(B)=\left(7^{-d}\sum_{z:\,N(z)=1}w(z)^{-t}\right)^{-1/t},
 \qquad D_\infty(B)=s^{h(B)}.
$$
Then
$$
 \boxed{P_t(s)=\sup_{d,B}\min\{k|B|^{1/d},D_t(B)^{1/d}\}},
 \qquad \boxed{P_{1/8}(s)=k\Theta(C_7)}.
$$
In particular for $s<1$, $P_\infty(s)=1$ exactly when maximal
codes exist with $h(B)/d\to0$ and liminf root at least $1/k$.
At u this needs theta rate as well as sublinear private distance.
The second formula recovers capacity at any s in the interval,
without evaluating the exponent independently.

The first right side bounds the left by the arithmetic mean and
the private contributions. Extending to a maximal code increases
fields weakly. The reverse bound constructs longer codes.

## Translated branches

Take a maximal d-block B of size M. At each node use an independent
uniform translate of B for the next block. At depth m there are
$M^m$ separated words by first divergence. Every target has a path
by maximality. For a fixed target the field $Z_m$ has a law independent
of the target, with $Z_0=1$ and
$$
 Z_m=\sum_{j=1}^{N} w_j Z_{m-1,j}.
$$
The first block target relative to the translation is uniform.
Conditional on its positive weights $w_j\in[s^d,1]$, the indicated
subtree variables are independent copies. Set $\mu=Mk^d$ and
$X_m=Z_m/\mu^m$. Then $\mathbb E X_m=1$ and
$$
 \mathbb E X_m^2=A\mathbb E X_{m-1}^2+
 \mu^{-2}\mathbb E\sum_{j\ne l}w_j w_l,\qquad
 A=\frac1M\left(\frac{7(1+2s^2)}{(1+2s)^2}\right)^d .
$$
First suppose $A<1$. Thus $\Pr(X_m\le1/2)\le c<1$ uniformly
in m by Cauchy–Schwarz. Also $p_1=\Pr(N=1)<1$ since $A<1$
requires mean unweighted count $M(3/7)^d>1$.

## Worst target, with polynomial loss

Put $\rho=\min(\mu,s^{h(B)})$, $Y_m=Z_m/\rho^m$,
$a=\min(1/2,s^d/\rho)$ and $G(v)=\sup_m\Pr(Y_m\le v)$.
Then $Y_m\ge X_m$. A single child has coefficient at least one
in the recursion for Y. With two or more children, both of the
first two must be small for their sum to be small. Thus for $0<v<1$
$$
 G(v)\le p_1G(v)+(1-p_1)G(v/a)^2,\qquad
 G(a^j/2)\le c^{2^j}.
$$
The depth-zero term is zero here. Choose $2^j$ just above
$(md\log7+1)/(-\log c)$. A union bound over all $7^{dm}$ targets
gives a tree with minimum field at least $\rho^m a^j/2$, a loss
of only a polynomial in m for fixed B. Conversely every such tree
has mean $\mu^m$ and a target following the worst private choice
at every node, of field $s^{mh(B)}$. This proves the exact
fixed-base tree exponent.

## Finite inverse moments

For comparison see [branching-process harmonic moments](https://arxiv.org/abs/1007.1738).
We need a finite-depth estimate with distinct weights on siblings.
The proof below derives it directly.

Fix finite t positive and $0<\rho\le\mu$ with
$\lambda=\mathbb E[1_{N=1}(\rho/w)^t]<1$. Use Y, a and G
as above for this new scale. Now $G(v)\le f(G(v/a))$ for $v<1$,
where $f(y)=p_1y+(1-p_1)y^2$. Since $f^j(c)\to0$, we can choose
$0<\delta<1$ with $G(\delta)\le\eta$ and
$\lambda+\eta a^{-t}<1$.

A sole child contributes exactly $\lambda\mathbb E Y_{m-1}^{-t}$
to the negative moment. With several children and $Y_m\le a\delta$
use the first child to bound the negative power and the second
child to pay the probability of being at most $\delta$. Independence
gives
$$
 \mathbb E Y_m^{-t}\le
 (\lambda+\eta a^{-t})\mathbb E Y_{m-1}^{-t}+(a\delta)^{-t}.
$$
This is bounded uniformly in depth. Average over targets and trees
to get a deterministic tree with $L_t\ge c_t\rho^m$, $c_t>0$
independent of m. Take $\rho$ up to $\min(\mu,D_t(B))$.
Private paths contribute exactly $D_t(B)^{-mt}$ to the mean
inverse power, since the next relative target is uniform even given
the preceding path. Thus the fixed-base exponent is sharp here too.

## Passing to all codes

For $A\ge1$, $M^{1/d}k\le (1+2s^2)/(1+2s)\le1$ and
$M^{1/d}\le7(1+2s^2)/(1+2s)^2<3$ (the fraction decreases,
and $u>0.55$). The archived 33-word orbit 467 in three coordinates
has $h=0$ and $A<1$, so it already gives
$P_\infty\ge\min(1,33^{1/3}k)$, which dominates this entire
exceptional range for every t. This proves the first formula.

For the second, take B of **maximum** size. All private targets
belonging to a given word x must be mutually confusable: otherwise
replace x with two of them. They include x, so in each coordinate
they use x's letter and at most one neighbor. Hence their total
inverse t-weight is at most $(1+s^{-t})^d$ for each x. At
$\rho=\mu$ it follows that
$$
 \lambda\le\left[\frac{T}{7}(1+s^{-t})(Tk)^t\right]^d<1
 \quad(t=1/8).
$$
The strict inequality follows by log convexity in $\log s$ and
the [rational checks](../checks/private_radius.py) at 0.55 and 1
using $T<3.318$. Thus $D_{1/8}(B)>\mu$. Taking maximum codes
through all lengths and using the arithmetic upper bound proves
the identity. When $\mu>1$ this also gives trees with at most
$O_B(\mu^{-m/8})$ of ambient targets below field one by Markov.

## What survives the worst target

The two [archived cube codes](../../../../search/upper/c7_cube_33_orbits.txt)
467 and 928 each have 33 centers, 310 multiply covered outside
targets and minimum field $72/125$ at $s=3/5$. Direct powers give
$(72/125)^m$. Since $33(2.2/7)^3>1$, translated trees instead
achieve at least inverse polynomial minimum. More generally
$P_\infty=1$ throughout $s\ge(7/33^{1/3}-1)/2$.
The stronger [343-word example](VACANCY_SPAN.md) gives the same
conclusion from $s\ge(7/343^{1/5}-1)/2$.

Exact stationarity still fails for **every** translated tree on
either 33-word base at 0.60. Choose a target copying any path
until the last block. Only that prefix contributes, so a last
target of value $72/125$ remains available. At the other extreme,
the pentagon diagonal and keyed codes have field one everywhere
at their own threshold. The checker verifies this in the quadratic
ring. The tree calculation uses transitivity, the closed-neighborhood
weights and an explicit moment threshold. The private clique
estimate uses seven-cycle geometry. No new assertion about other
graphs is needed.

Thus a strict upper improvement via $P_{1/8}$ needs a uniform
exponential loss in this finite inverse mean at u. The worst
field alone could instead lose through private distance, without
a rate loss. Neither the existence of a vanishing relative private
distance at theta rate under equality nor the S1 extension to
positive mismatch has been established.

## Preventing repeated private losses by switching

The [stage 22 code](../../../02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json)
has 367 words in five coordinates. The full list check finds
exactly one private target outside the code: 15130, blocked by
15120. Repeated use alone allows one private change per block.

Use this code until the emitted word is 15120. After that, use
the 343-word code above at all remaining levels. In a tree of
maximal alphabets every prefix has a confusable continuation for
every target suffix. Thus the full code is maximal and a private
target must be private at each step. Its total distance is at most
one, independently of depth. Meanwhile the paths avoiding 15120
already number $366^m$ at length $5m$. Applying the worst-field
formula with these trees as **bases**, then taking m to infinity,
gives
$$
 P_\infty(s)\ge\min(1,366^{1/5} k).
$$
In particular $P_\infty=1$ from $s=(7/366^{1/5}-1)/2$
(about 0.57491), which remains above the active interval.
This is a statement about exponential rate. A final 367-block
still has a deficient private target. The two limits are ordered:
first translate a fixed base through growing depth, then increase
the base length.

The argument generalizes to any maximal alphabet with a large
subset of centers having no private targets except themselves.
After the first other center, use a maximal alphabet with h zero
on a common multiple of the lengths (or pad the remaining suffix
by a bounded number of sites). The open issue is whether one can
retain the full rate while limiting accumulated private distance.
