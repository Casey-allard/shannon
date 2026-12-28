# One consistent family survives sublinear positive and negative conditioning

[TRACIAL](TRACIAL.md) addresses six specific blocks. B27 concerns conditioning without a common family, B44 supplies three-point inequalities, and the [Stage 26 four-point construction](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_incidence/RESULT.md) enforces local cardinality. Here a **single** family satisfies cardinality, local Boolean probabilities and every test below simultaneously. We use the same flat pair kernel at every edge of a random tuple.

Let $2\le r=o(d)$ be integral. Use $q,N,G,\eta$ from TRACIAL and $k=\lfloor q/4^{r+2}\rfloor$. For all sufficiently large $d$ there are moments $y_A$ indexed by subsets of at most $r$ vertices of $C_7^{\boxtimes d}$. Interpret $y_A$ as the formal expectation of $X_A=\prod_{x\in A}X_x$ with $X_x^2=X_x$. They have the following properties.

* $y_\emptyset=1$ and $y_A=0$ for nonseparated $A$. Every specification of at most $r$ bits has nonnegative probability.
* $\sum_x y_{A\cup\{x\}}=k y_A$ for $|A|<r$.
* For disjoint $A,B$ with $|A|+|B|\le r-2$ and **every** affine linear form $\ell$ in all the bits,
$$
 \mathcal E[X_A\prod_{b\in B}(1-X_b)\ell^2]\ge0. \tag{1}
$$

Here $\mathcal E$ denotes linear evaluation on the moments. The objective $k$ has root tending to $T$. The theorem does **not** assert PSD for squares of sums of arbitrary monomials. Those mix different histories in one quadratic form.

## Construction and marginals

Draw $r$ exchangeable ordered vertices with density proportional to $\prod_{i<j}(1-G(x_i-x_j))$ relative to uniform product measure. Only separated tuples occur. Set $y_A=(k)_{|A|}$ times the probability of one prescribed ordering of $A$ as a prefix, using falling factorials. Marginalization gives the cardinality equation including the $|A|$ repeated vertices.

Write $E$ for uniform average on the $N$ vertices, $W_H(x)=\prod_{z\in H}(1-G(x-z))$. For any fixed list of at most $r$ anchors,
$$
 0\le W_H\le 2^r,\quad
 \|W_H-1\|_{L^2(E)}\le r2^r\eta^{d/2}.
$$
Telescope the product and use $\|G\|_2=\eta^{d/2}$. Integrating the last free variable of the tuple thus contributes $1\pm r2^r\eta^{d/2}$ uniformly, with fixed-anchor internal factors excluded. Iterating gives every completion integral $1+O(r^2 2^r\eta^{d/2})$. This also proves positivity of the normalization. Below $e^{o(d)}$ factors are uniform in lists and forms, absorbing polynomials in $r$ and fixed powers of $2^r$.

Given a positive prefix $H$ the next marginal $\mu_H$ satisfies
$$
 N\mu_H(x)=W_H(x)(1+O(e^{o(d)}\eta^{d/2})).
$$
In particular $y_{A\cup C}/y_A\le(2^{r+1} k/N)^{|C|}$ for disjoint sets with $y_A>0$. The absolute sum of all nonempty inclusion-exclusion corrections for $B$ is at most $e^{o(d)} k/N$ relative to $y_A$. This proves positivity of all specifications. Zero prefixes have only zero extensions.

## Conditioning on an arbitrary bit pattern

Assume $y_A>0$. Write $L=k-|A|$. With only the positives pinned, the remaining linear and distinct-pair moments divided by $y_A$ are $L\mu_A$ and $L(L-1)P_A$, where $P_A$ is the ordered joint probability matrix of the next two vertices. It has zero diagonal. Its lower bound is
$$
 P_A\succeq -(1+o(1))\,2^{r}/q\ \operatorname{diag}(\mu_A).
$$
Indeed also condition on the other free vertices, leaving two. With $H$ the full list of $r-2$ pins the ordered pair has entries
$$
 W_H(x)(1-G(x-y))W_H(y)/(N^2 Z_H),\qquad Z_H=1+o(1).
$$
Drop the rank-one term and use the convolution norm $N/q$ and $W_H^2\le 2^r W_H$. Compare with the corresponding marginal and average. Thus the positive-only second moment of $\sum f(x)X_x$ after normalization is at least $\tfrac12 L E[W_A f^2]$ eventually for $f$ zero on $A$.

For the signed condition in (1), remove pinned variables by their prescribed values. The cardinality equation makes the sum of remaining bits equal to $L$ in every constant and linear pairing. Therefore split off the constant using the **actual signed-condition normalized first moments** divided by $L$ as a probability $\nu$. It suffices to check a linear form with $\sum\nu(x)f(x)=0$ and $f=0$ on $A\cup B$. For unpinned $x$,
$$
 N\nu(x)=W_A(x)(1+O(e^{o(d)}(\eta^{d/2}+k/N))).
$$
Apply the same relative inclusion-exclusion estimate to $A\cup\{x\}$ and $A$ separately. With $V=E[W_A f^2]$ this gives $|E[W_A f]|\le e^{o(d)}(\eta^{d/2}+k/N)\sqrt V$.

For a nonempty inclusion-exclusion term $C\subseteq B$, the single diagonal contribution normalized by $y_{A\cup C}$ is at most $e^{o(d)} k V$. For its pair term again fix all but two free vertices. Write $W_H=W_A W_{H\setminus A}$. Cauchy–Schwarz and the product estimate give
$$
 |E[W_H f]|^2\le e^{o(d)}(\eta^d+(k/N)^2)V,\qquad E[W_H^2 f^2]\le e^{o(d)}V .
$$
The pair formula and the operator norm therefore bound the absolute quadratic pairing by $e^{o(d)}(\eta^d+(k/N)^2+1/q)V$ before the falling factorial. Averaging preserves this. Multiply by at most $k^2$ and sum all corrections including their prefix ratios. Relative to $k V$ their total, including the diagonal, is at most
$$
 e^{o(d)}\left[\frac kN+\frac{k^2}{N}\left(\eta^d+(k/N)^2+1/q\right)\right]=o(1).
$$
Indeed $(T^2/7)\eta<.917$ by the [interval check](../checks/council.py), $T^4<7^3$ and $T<7$. If $V=0$ every pairing vanishes. Otherwise the positive-only bound dominates. This proves (1).

**Scope.** At the pentagon diagonal or the keyed fourth power true sets satisfy the same identities at their own sizes. The flat construction works asymptotically on the pentagon as well, with $(T_5^2/5)\eta_5=\eta_5<1$. The failed $G_{27}$ contraction and W32.3 scope are as in TRACIAL. To distinguish this witness one needs an inequality outside (1) and the stated marginal tests, for instance a square coupling different pairs of vertices. Failure of one witness would still leave the optimum to bound.
