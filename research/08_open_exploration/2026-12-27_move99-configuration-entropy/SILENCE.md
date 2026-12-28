# An exponential norm gap for every correlated path test

The [product theorem](PRODUCT_TESTS.md) restricts the test and allows the whole cycle. Here the test is arbitrary. Unlike the [terminal theorem](TERMINAL.md), the input prior and the conditional report law may both change. The new input is a second moment of the posterior endpoint probability on **silent** sites. It can be measured using two words sharing the same report, even though [pair cost alone](PHASES.md) need not control the single-word cost.

## Statement

Let $E$ be any code on $D$ observed coordinates and $d$ additional unobserved heptagon coordinates. Write $u=1/(2\cos(\pi/7))$, $v=1-u$, $T=7/(1+2u)$, $s=T-1$. Use the [binary report channel](PIVOT.md) $W$ on the observed coordinates, with fixed pivots rotated to zero. If every observed letter avoids zero, there is an absolute $\gamma>0$ such that for **every** nonnegative function $f$,
$$
 \boxed{\sum_{x\in E}(W f(x))^2\le
 e^{-\gamma D} T^d\sum_y s^{D-|y|} f(y)^2.} \tag{1}
$$
The sum on the left counts full words including multiplicities of observed strings. No independence of the observed projections is required.

For the general case allowing zeros, let $Q$ be any joint law of a full codeword $X$ and reports $Y$, supported on the channel. Set
$$
 K=\mathbb E D(Q_{Y\mid X}\Vert W(\cdot\mid X)),\quad
 G=(D+d)\log T-H(X)-D(Q_Y\Vert\mu_D)+2K .
$$
Write $n$ for the expected number of nonzero observed letters, $b$ for the expected number of endpoints, $t$ for the expected number of reporting endpoints. Sample $X,X'$ independently given the same $Y$. Let $M$ be the expected number of observed coordinates with $X_i$ an endpoint and $X'_i=0$. This is half the expected symmetric difference of their zero sets by compatibility and symmetry.

**Mismatch bound.** Along any sequence with $n>0$ and $G=o(n)$,
$$
 K+0.097 b\le 1.206 M+o(b). \tag{2}
$$
In particular $M/b$ must be at least $0.0804-o(1)$. The estimate is relative to the number of nonzeros, even if the length grows much faster.

## 1. Mass identities for arbitrary priors

The joint tilt proof in [JOINT_TILT](JOINT_TILT.md) applies unchanged with fixed handle on the unobserved sites. Under $G=o(n)$, grouping the conditional marginal divergences and applying Pinsker gives
$$
 b=n/3+o(n),\qquad t=ub+o(n).
$$
From the definitions,
$$
 H(X\mid Y)=d\log T+(n-t)\log s-t\log u-(b-t)\log v+K-G . \tag{3}
$$

For the two-word experiment compare its probability law with the measure
$$
 R(x,x',y)=
 \frac{\sqrt{Q_X(x)Q_X(x')}\,W(y\mid x)W(y\mid x')}
 {T^d s^{D-|y|}} .
$$
Its total mass is at most one by projecting the sum of the orthogonal word vectors with coefficients $\sqrt{Q_X}$ onto the report directions and the exterior handle. Expanding the log ratio gives **exactly**
$$
 D(Q_Y Q_{X\mid Y}Q_{X'\mid Y}\Vert R)=G .
$$
Here divergence from a subprobability includes the negative log of its mass. Given a pair with positive mass under $R$, the output is forced except on shared endpoints, where it has independent bits with probability $\beta=u^2/(u^2+v^2/s)$. By the chain rule the mean divergence of the conditional report laws from these products is at most $G$. By Pinsker on the marginals and Cauchy–Schwarz (at most $b$ shared endpoints in expectation), the expected number of silent shared endpoints is
$$
 \frac{1-\beta}{\beta}(t-M)+o(b)=\frac{v^2}{su^2}(t-M)+o(b). \tag{4}
$$
Indeed $t-M$ is exactly the expected number of reporting shared endpoints, since a reported bit requires a zero or an endpoint in either word.

## 2. A line of conditional distributions at silence

Take the original letter vectors $v_a$ of Gram $I+u\,\mathrm{Adj}(C_7)$ with handle $h$. Set $k=(\sqrt T h-v_0)/\sqrt s$ and $w_a=\Pr_W(1\mid a)$. For a silent site $i$ and a complete output $y$ put $q_a=\Pr_Q(X_i=a\mid Y=y)$ and
$$
 d_{i,y}=\operatorname{proj}_{\{v_0,k\}^\perp}
 \sum_{a=1}^6\frac{q_a v_a}{1-w_a}.
$$
Replace the silence direction in this output tensor at this site by the normalization of $k+\epsilon d_{i,y}$. These choices may use **the entire output** simultaneously. Any two different outputs have a coordinate where one uses $v_0$ and the other a vector orthogonal to it. All originally zero coefficients stay zero. On the path the original silence overlaps are bounded below by $v/\sqrt s$, so all others stay positive for sufficiently small fixed $\epsilon$.

As in JOINT_TILT, $G$ bounds twice the expected log gain in overlap. Conditioned on $y$, the gain per silent site before doubling is
$\epsilon\sqrt s\|d_{i,y}\|^2+O(\epsilon^2\|d_{i,y}\|^2)$ uniformly, by Taylor expansion. Hence
$$
 \mathbb E\sum_{i:Y_i=0}\|d_{i,Y}\|^2=o(b).
$$
Let $\langle\cdot\rangle_0$ denote averaging with respect to the measure of silent sites divided by $n-t$. We can symmetrize $q$ under reflection for all calculations below. Projection commutes with reflection and this only decreases the residual norm. Put $r=q_1+q_6$ and $\xi=su r/v$.

At zero residual the vector sum inside the projection is $k/\sqrt s+\xi v_0/s$ by its two inner products. By the complementary expansion of [ALLOCATION](ALLOCATION.md) and the frequency-three null relation, the symmetric coefficients in the path vectors are
$$
 \frac{q_a}{1-w_a}=\frac{R_{a0}-\xi\cos(6\pi a/7)}s,\qquad
 R_{a0}=\frac{1+2u\cos(6\pi a/7)}{1+2u}.
$$
Here $R_{a0}$ denotes the fixed letter kernel, distinct from the measure in (4). The symmetric coefficients are unique since the only path null vector is antisymmetric. Thus by a bounded left inverse on the symmetric subspace the three reflected class masses differ in mean absolute error $o(1)$ from
$$
 x=\frac v{su}\xi,\qquad
 y=\frac2s(1/u-1-\xi\cos(2\pi/7)),\qquad z=1-x-y .
$$
The first is exact. Nonnegativity of the second allows clipping $\xi$ to $[0,1.29]$ at mean cost $o(1)$, since $(1/u-1)/\cos(2\pi/7)<1.29$ and $\xi$ is bounded.

Two moments now suffice. Summing $r$ gives $b-t$. Summing $r^2$ gives the silent overlap in (4) by conditional independence. Thus
$$
 (n-t)\langle \xi\rangle_0=su b+o(b),\qquad
 (n-t)\langle \xi^2\rangle_0=s(t-M)+o(b). \tag{5}
$$

## 3. A quadratic bound for clique costs

For a fixed output cover each silent letter by a random incident edge of the path. Use reference edge probabilities $(p,q,1-2p-2q,q,p)$ in path order and sample conditional on containing the letter. Its divergence from the reference is the negative log of the reference mass covering that letter. The expected cost on class masses $x,y,z$ is
$$
 L_{p,q}=-x\log p-y\log(p+q)-z\log(1-2p-q).
$$
The following four choices, suggested by independent review, give
$$
 L_{p,q}\le 0.735+0.88\xi-0.52\xi^2
$$
on the indicated intervals. The difference is concave, so only endpoints need checking. See [rational bounds](checks/silence.py).

| Interval | $p$ | $q$ |
|---|---:|---:|
| $[0,.20]$ | .05 | .45 |
| $[.20,.44]$ | .12 | .38 |
| $[.44,.70]$ | .18 | .23 |
| $[.70,1.29]$ | .24 | 0 |

Use the clipped parameter to select the probabilities. The mean error in the cost is $o(1)$ since the covering masses are bounded below. On a reporting site use the two edges joining zero to its two neighbors, each with reference probability $1/2$. This costs $\log2$ only at an endpoint.

Given $Y$, take the product of these reference laws and sample an edge label independently at each site conditional on containing its letter. The mutual information with $X$ given $Y$ is at most the expected divergence from this reference. Given all labels and $Y$, the remaining words project injectively to an exterior code, with at most $T^d$ words. There is no observed exterior channel to reuse after labeling. Hence by (5),
$$
 H(X\mid Y)\le d\log T+t\log2+0.735(n-t)
 +0.88su b-0.52s(t-M)+o(b).
$$
Comparing to (3) gives (2), since
$$
 (3-u)(\log s-0.735)+h_2(u)-u\log 2-0.36su>0.097,
 \qquad 0.52s<1.206 .
$$

## 4. Uniform consequences

For a path-only observed block we have $M=0$ and $n=D$. If the infimum of $G/D$ were zero over all $D>0,d,E,Q$, a sequence would contradict (2). This proves an absolute positive lower bound without a compactness assumption on dimension. The variational formula of [EXPONENT](EXPONENT.md) at two gives (1), including the factor $T^d$ from unobserved positions. Equivalently for a test with nonzero numerator use $Q_X(x)\propto (Wf(x))^2$ and $Q(y\mid x)\propto W(y\mid x)f(y)$. The log test ratio (before the exponential improvement) is $-G-D(Q_Y\Vert \mu_D f^2/\mathbb E_{\mu_D} f^2)$.

Let $Z$ be the complete set of observed zeros in an arbitrary code. Conditioning $Q$ on $Z$ and deleting forced bits gives
$$
 G+H(Z\mid Y)=\mathbb E G_{Z}\ge\gamma n.
$$
Indeed the forced bits pay exactly $\log T$ each in divergence, and $K$ is unchanged on average. Thus even changing the observation law at the squared-channel charge cannot avoid a linear ambiguity requirement without a gap. This is stronger than the unaltered-law conclusion of TERMINAL.

More generally if $a=D-n$ is the expected number of observed zeros, Cauchy–Schwarz gives $M\le at/(a+t)$ by averaging the posterior probability of zero times its complement over reporting sites. Therefore if $G=o(n)$, then $a/b>0.09$ eventually. Any family with $a\le0.09 b$ and $n>0$ has $G\ge c n$ for an absolute positive $c$. Since $K\le b\log(1/v)$, this also improves the coefficient two in the channel inequality for these laws. It does not do so for arbitrary mixtures with many changing zero positions.

The constants $\gamma,c$ are existential. The [pentagon controls](checks/allocation.py) do not use this heptagon-specific line of three classes or its numerical clique bound. No improved multiplicative invariant for W32.3 or the Haemers graph is asserted.

## 5. A positive range with observed exterior

Allow $m>0$ path positions and $e$ arbitrary **observed** heptagon positions, with $D=m+e$. Keep any $d$ unobserved positions in addition. Then (1) still holds with a possibly smaller absolute exponent whenever
$$
 e\le 0.37m.
$$
In particular this proves the corresponding range of the [observed exterior question](ACTIVITY_FLAGS.md) by using the unaltered law. The broken assumption in applying a single global mismatch estimate is that a reporting endpoint on the path can be paired with a zero. Only the exterior can supply such a pair.

Indeed, suppose $G=o(m)$. Use subscripts $P,E$ for the two observed groups. Since $D=O(m)$, [JOINT_TILT](JOINT_TILT.md) applied to the marginal sums on each group gives
$$
 b_P=m/3+o(m),\quad e=a+3b_E+o(m),\quad t_E=u b_E+o(m).
$$
Here $a$ is the expected total zero count. By (2) and the exterior-only Cauchy–Schwarz estimate,
$$
 0.097(m/3+b_E)\le1.206\,\frac{a t_E}{a+t_E}+o(m).
$$
The fraction is zero if the denominator vanishes. Since it is at most $t_E$, we have $b_E=\Omega(m)$. Write $x=a/b_E$. This is bounded, and $m/(3b_E)\ge (x+3)/1.11+o(1)$. Increasing $u$ to $w=0.555$ on the right yields
$$
 0.097(x+3+1.11)(x+w)-1.206\cdot 1.11 w x\le o(1).
$$
This quadratic has positive leading coefficient and strictly negative discriminant, checked in [silence.py](checks/silence.py). Hence $G\ge c' m$ uniformly. As $D\le1.37m$, the test formula gives the assertion. The ratio 0.37 is a sufficient range from these constants. No optimality or extension to arbitrary observed length is implied.
