# Which way does a distinguishing step go?

The [two-ended forecast](../G131.md#predicting-the-distinguishing-positions-from-both-ends) prices the mask and its signed refinement separately. Subtracting two entropy lower bounds would not force errors in predicting signs. [SHIFT](SHIFT.md) uses translations with a prescribed three-point law. Here each entire starting word may change its own vector at every site. The unused Fourier modes of the cross matrix permit a perturbation with a linear gain and quadratic normalization cost.

## A test on the exact degree witness

Take any component in the [narrowed degree equivalence](DEGREE.md#a-narrower-exact-equality-test), with $D$ its minimum degree and $\omega=a^{n-i-j}b^i t^j$ the weight of an edge for the endpoint $Q$. Thus $\omega D=e^{-o(n)}$, $i\le .483435n$ and no edge has a distance three. Draw a uniform oriented edge $(X,Y)$. Allow a prediction of either $+2$ or $-2$ at every site, using $X$ and the entire code, before seeing $Y$. Count errors only where $Y-X$ has magnitude two.

**At most $\exp(-8\cdot10^{-9} n)/(\omega D)$ of the edges have at most $.021n$ errors.** In particular lists of $e^{o(n)}$ forecasts per center cannot avoid a linear number of errors. The bound allows any deterministic forecasts and hence independent randomization conditional on the center. It does not give the predictor the actual mask.

## An orthogonal realization

Write $P=I+uA$ and $Q$ as in [DEGREE](DEGREE.md), and let $L_m$ have Gram $P$ for $m\in\mathbb Z_7$. In their span realize the projection of the seven right vectors with prescribed overlaps $Q$ against the left vectors by using coefficients $P^\dagger Q$. This is possible since $Q$ vanishes on the nullspace of $P$. To make their full Gram $P$ we have remaining Gram
$$
 R=P-QP^\dagger Q.
$$
It is zero on frequencies $0,\pm3$ and exceeds $.75 I$ on the real span $E$ of modes $\pm1,\pm2$. Let
$$
 r=10^{-7}(1203769,-908259,-311421,1948046,80092,-2092260,80033),\qquad f=Pr.
$$
Since $r$ sums to zero, $f\in E$. For a letter $m$ and direction $\sigma=\pm1$ use $f_{m,\sigma}(y)=f(\sigma(y-m))$. These fourteen rows lie in $E$. The [exact checks](../checks/directions.py) give $7\|f\|^2<.75$, hence
$$
 \frac12\sum_{m,\sigma} f_{m,\sigma}f_{m,\sigma}^{\mathsf T}\preceq R
$$
by the trace bound. Allocate a distinct unit axis $e_{m,\sigma}$ orthogonal to all left vectors and to all other such axes. Give the right vector $V_y$ component $f_{m,\sigma}(y)/\sqrt2$ there. Realize the remaining positive semidefinite difference in further orthogonal dimensions. The right Gram is now exactly $P$.

At a site of the starting word with letter $m$ and prediction $2\sigma$, use
$$
 (L_m+\epsilon\sqrt2 e_{m,\sigma})/\sqrt{1+2\epsilon^2},\qquad \epsilon=1/20000 .
$$
Regardless of the forecasts, separated letters give orthogonal vectors. Consequently the full left tensor family is orthonormal, as is the unmodified right family. The rectangular matrix of their overlaps is a contraction. This is why predictions depending on the entire starting word are permitted.

## Counting errors

For offset $s=\sigma(y-m)$ write $\ell(s)=.198$ at $\pm1$, $1$ at $-2$ and zero elsewhere. The rational checker verifies
$$
 f(s)> Q_{0s}(.117-\ell(s)).
$$
The perturbed overlaps are nonnegative **including at both former zeros**. Thus even when we drop pairs outside the specified type the sum cannot increase. For a tested edge the log overlap relative to its old weight is at least
$$
 \epsilon(.117n-.198i-\text{errors})-2\epsilon^2 n
$$
by $\log(1+x)\ge x-x^2$ for $|x|\le1/2$ and the normalization. For at most $.021n$ errors this exceeds $8\cdot10^{-9}n$. The sum of the new overlaps on the component is at most its order by testing the two all-ones vectors. Divide by the number of oriented edges, at least the order times $D$, to get the claim.

Run from the campaign with Python assertions enabled.

~~~bash
python3 -I -B checks/directions.py
~~~

## What else the perturbation forces

For the same edge sample let $\pi_{x,k}$ be the law of $Y_k-X_k$ conditional on $X=x$. In expected average over the starting vertex and a uniform site, its distance in total variation to the convex hull of the following **seven** laws tends to zero:
$$
 p^{(j)}(s)=\frac{Q_{0s}}w\left(1+2u\cos(6\pi(s-j)/7)\right),\qquad  j\in\mathbb Z_7.
$$
The same conclusion holds after conditioning the edge sample on any event of probability $\exp(-o(n))$.

Indeed allow any fixed finite menu of test vectors $f\in E$ nonnegative at $\pm3$, including the zero test. Replace the two axes per letter above by one per test per letter. Scale the projections onto those axes by a sufficiently small fixed constant, so their Gram fits below $R$, and compensate in the left perturbation. For every small fixed positive step the overlaps stay nonnegative and the cost of normalization is quadratic in the step. Choose the test maximizing
$$
 \sum_{s=-2}^2\pi_{x,k}(s)f(s)/Q_{0s}
$$
at each word and site using the conditional law under consideration. On the conditioned event the average perturbed weight divided by $\omega$ is at most $\exp(o(n))$, since the number of event edges is at least $|V|D\exp(-o(n))$. Jensen on its logarithm, followed by sending the step down to zero, forces expected average maximum zero in the limit.

The polar condition says that the vector of ratios $\pi(s)/Q_{0s}$ on the five offsets extends to a vector in $E^\perp$ with nonnegative values at both missing sites. Indeed extend by zero initially. The polar of the test cone is $E^\perp$ plus the negative orthant on those two sites, by finite-dimensional linear programming duality. One finite menu suffices by polyhedral generation, including both signs of a basis for the lineality space. Compactness of the probability simplex converts vanishing violation to vanishing distance.

Since $E^\perp$ uses modes $0,\pm3$, normalization fixes its constant term at $1/w$. The seven nonnegativity inequalities cut out a regular heptagon in the two remaining coefficients. Its vertices have neighboring angular constraints tight, giving exactly the seven displayed laws. The near-unit degree premise, the spectral zeros and the two new projections all matter here. The calculation makes no claim about an arbitrary kernel on the calibration graphs.

## A missed direction in the older test

For the endpoint use the translation probabilities $v=t/u$ and $1-2v$ in the [SHIFT equations](SHIFT.md#five-possible-extreme-laws), with the same notation $s,q_+,q_-$ for conditional ratios. Set
$$
 s=1/w,\qquad q_+=1-us,\qquad q_-=(1-s)/u-q_+ .
$$
Then $p_0=a s,\ p_{\pm1}=bq_\pm,\ p_{\pm2}=v(1-us-q_\pm)$ form a probability law satisfying those equations. Its one-step frequency is $2b/w<.483435$, its two-step frequency is $2t/w$, but $p_{+2}=0$. It predicts all distinguishing directions perfectly. This is a local law, not an actual code. The new test excludes it even if the preferred orientation varies with every starting word and coordinate.

Conversely the ambient law $Q_{0s}/w$, the average of the seven vertices, survives. A one-coordinate feasibility argument by itself cannot exclude equality. The next issue is simultaneous consistency when the same code supplies all the translated projections.

## No fixed block size predicts the partner distribution

Fix $m\ge1$. Partition the sites into blocks of size at most $m$. Consider **any** probability law on pairs with arbitrary first marginal and, given the whole first word, independent second-word blocks. Even mixtures of $\exp(o(n))$ such laws, with different partitions, have overlap $\sum_{x,y}\min(\mu(x,y),\nu(x,y))\le e^{-\Omega_m(n)}$ with the uniform oriented edge law $\mu$ of a near-unit component as above. In particular this allows the mixture probabilities to depend on the first word by absorbing them into the first marginals. Each component uses a fixed partition. There is no uniformity in growing $m$.

Two ingredients matter. The [six-clue argument](DIAMOND.md) detects exact integral readings but has no dimension-independent tolerance. Here we use integrality **only in fixed blocks**. To pass to the whole graph we need the nonnegative completion on *all* shifts, including positions where the endpoint weight is zero.

### Nonnegative completion

Suppose a probability law $\rho$ on oriented edges is dominated pointwise by $e^{o(n)}\mu$. Write $P_b=P^{\otimes b}$, $Q_b=Q^{\otimes b}$, $q_b(s)=Q_b(0,s)$. For each block of size $b$ let $p$ be its conditional offset law given the full starting word under $\rho$. In expected average over blocks these laws approach the compact set
$$
 \mathcal L_b=\{p(s)=q_b(s)h(s):\ h\ge0,\ P_b h=\mathbf1\}.
$$
Here offsets outside the support of $q_b$ always have probability zero.

Indeed the remaining Gram $P_b-Q_bP_b^\dagger Q_b$ is positive definite on the nonconstant part of the range of $P_b$. On its Fourier support the multipliers of $Q_b$ relative to $P_b$ are products of the single-site multipliers, strictly below one on every nonconstant mode. Use the previous finite menu argument with this subspace in place of $E$ and tests nonnegative off the support of $q_b$. One orthogonal axis per block letter and test suffices, with a fixed positive scale depending on the finite menu and $b$. Distinct full codewords have a separated block, where the left vectors remain orthogonal regardless of the choices. The same product overlap bound holds under $\rho$ by domination. The polar condition extends the ratios to a nonnegative $h$ with only a constant and frequencies in the nullspace of $P_b$. Since $Q_b$ has the same constant eigenvalue $w^b$ and kills the nullspace, normalization fixes the constant term at $w^{-b}$. Thus $P_bh=\mathbf1$. Finitely many block sizes permit a common sufficiently small step and the same limiting argument. Conversely every such $h$ gives a normalized law. Since $P_b$ has unit diagonal and nonnegative entries, $0\le h\le1$.

### Strict entropy cost

For every $p\in\mathcal L_b$,
$$
 H(p)+\sum_{s:q_b(s)>0}p(s)\log q_b(s)
 =-\sum_{s:q_b(s)>0}q_b(s)h(s)\log h(s)>0.
$$
Equality would force $h$ to be binary wherever $q_b$ is positive. At every $z\in\{0,\pm1\}^b$, the equation $(P_bh)(z)=1$ sees only such entries. If $h(z)=0$, a positive-degree polynomial in $u$ with nonnegative integer coefficients and no constant term equals one. The irreducible cubic $x^3-2x^2-x+1$ has a conjugate above two, which makes that impossible. Hence every such $z$ has $h(z)=1$, contradicting the equation at zero. By compactness there is a positive minimum $\delta_m$ over all sizes through $m$.

It follows by continuity that
$$
 \sum_B H_\rho(Y_B\mid X)\ \ge\ -\log\omega+(\delta_m/m)n-o(n).
$$
The entry costs sum to exactly $-\log\omega$ on each edge. No assumption of nearly equal degrees is needed. With ordinary degree $d_x$, apply the contraction of the restricted tensor $Q_n$ to the vector $\sqrt{d_x}$. Keeping the oriented edges gives $\mathbb E_\mu\sqrt{d_X d_Y}\le1/\omega$. By domination, Jensen and $d_Y\ge D$,
$$
 H_\rho(Y\mid X)\le\mathbb E_\rho\log d_X
 \le -2\log\omega-\log D+o(n)=-\log\omega+o(n).
$$
The difference of the two entropy bounds is a lower bound on relative entropy from $\rho$ to any proposed conditional product law for that partition, by the chain rule.

If the overlap were $e^{-o(n)}$ on a subsequence, normalize the pointwise minimum to get a law $\rho$ dominated by $e^{o(n)}$ times each of the two laws. Its relative entropy to the proposed product law would be $o(n)$, a contradiction. For mixtures sum the individual overlap bounds, uniform over all fixed partitions by the same subsequence argument.

This rules out independent block predictions even with sublinear shared information in the form of a subexponential menu. A persistent hidden state or long-range constraints may still correlate the blocks. The argument does not exclude a code from having such dependencies.

For single sites the conditional total correlation therefore satisfies
$$
 \sum_k H_\mu(Y_k\mid X)-H_\mu(Y\mid X)\ge .0803n-o(n)
$$
in nats. Indeed the local cost is concave, so check the seven vertices. The [checker](../checks/directions.py) bounds $h_j(s)=T Q_{0,3(s-j)}/w$ from both sides and uses the first twelve positive terms of $2\operatorname{atanh}((1-h)/(1+h))$ for $-\log h$, skipping zero contributions. This measures how much the notes must depend on one another even given the entire first melody.
