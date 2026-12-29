# Six-step loops and simultaneous zero outputs

[Signed spectral test](SPECTRAL_MASS.md) · [Partial folds](PARTIAL.md) · [One-site intervals](../checks/loop_mass.py)

B138 allowed a large correction to the cost of one remaining triple pool. Here we retain the true fractional cost. We first give a test independent of the choice of positive witness. We then sharpen it strictly for the proposed witness on the original sparse pool. All averages on frequencies use uniform probability.

## The observable

Let $a$ be any nonzero symmetric nonnegative weight on nonzero conflicts, $G=\widehat a$, $M=\mathbb E G^6$, and $h_i$ output rows. For a subset $S$ of $s$ outputs define
$$
 P_S u(\xi)=7^{-s}\sum_{z\in\mathbb F_7^S} u(\xi+\sum_{i\in S}z_i h_i).
$$
No independence of the rows is required. Sample a loop of six differences summing to zero with probability proportional to $\prod_i a(d_i)$. By orthogonality, the probability of simultaneous zeros on the **first step** is
$$
 p(S)=\Pr[h_i d_1=0\ \forall i\in S]=\mathbb E[(P_S G)G^5]/M .
$$
In particular this ratio involves only positive sums in physical space. Write $W$ for the normalized heptagon spectrum of B133 and
$$
 p_*=\frac{(\sum W)(\sum W^5)}{7\sum W^6}=0.51678761549\ldots .
$$

## Any sixth-moment sign test

With $\epsilon=\|G_-\|_6/\|G\|_6$,
$$
 p(S)\ge p_*^s-64\cdot7^{s/6}\epsilon. \tag{1}
$$
In particular exponential sign imbalance requires the lower bound $p_*^s(1-e^{-\Omega(m)})$ simultaneously for every subset of at most a sufficiently small positive fraction of the rows.

On each translated output grid the function $g(z)=G(\xi+\sum z_i h_i)$ is a trigonometric polynomial with frequencies $0,\pm1$ in each coordinate because $a$ is supported on conflicts. For a nonnegative one-dimensional such polynomial $f$,
$$
 \|f\|_6\le(\|W\|_6/\|W\|_j)\|f\|_j,\qquad j=1,5 .
$$
Indeed normalize the mean to one and write $f=1+v\cos(2\pi z/7+\phi)$. We have $0\le v\le1/\cos(\pi/7)$ since one sample lies within $\pi/7$ of the trough. The moments through six are independent of phase by orthogonality. At fixed phase zero the norm ratio is nondecreasing up to that endpoint, which gives a multiple of $W$. To see monotonicity in the open interval, the derivative of $\log\|f\|_j$ is the expectation of $\cos/f$ under weights $f^j$. Both $\cos/f$ and $f$ are increasing in the cosine, so increasing $j$ increases that expectation.

The norm inequality tensorizes with constant raised to $s$. Apply it in the last variable, exchange outer $L^6$ and inner $L^j$ by Minkowski to upper bound by outer $L^j$ and inner $L^6$, then apply induction on the remaining variables at each fixed last coordinate. Thus for $g\ge0$ the product of its first and fifth moments is at least $p_*^s$ times its sixth moment. Products of $W$ attain this local constant.

In general add the constant $c=\max_z g_-(z)$ on each grid. View $c$ as a function of $\xi$, invariant under the averaging group. Then $\|c\|_6\le7^{s/6}\|G_-\|_6$. Normalize $\|G\|_6=1$. For $\|c\|_6>1$ (1) is trivial. Otherwise replacing $G$ by $G+c$ in $\mathbb E[(P_S G)G^5]$ changes it by at most $63\|c\|_6$ upon expanding the 63 nonempty subsets and applying Hölder. Also $\mathbb E(G+c)^6\ge1-\epsilon^6$. Average the grid inequality and use $\epsilon^6\le\|c\|_6$ to prove (1).

## The true cost of the one-pool witness

Leave either global triple pool outside the fold on B131. Use $b=b_E$ from B138 with $t=5$, $r=6/5$, and take $S$ inside this pool. Here $a$ is the original off-diagonal kernel. Write $w=W^5/\mathbb E W^5$ on seven points. The following estimate uses the actual fractional cost, including every overlap:
$$
 \mathbb E b^r\le [(1-\eta)\mathbb E w^r]^s\,\mathbb E(P_S b)^r,\qquad \eta=10^{-19}. \tag{2}
$$
The constant is conservative. Even this small fixed gain changes the exponential rate for linear $s$.

Fix one remaining row $h$. Before or after averaging over other rows of $S$, the current function has the form
$$
 b'(\xi)=7^{-1}\sum_j w(j)c(\xi-jh).
$$
Indeed a group weight fixes all remaining output labels, so its dependence on the label of $h$ is a factor $W(j)$ and a shift. On a slice varying just the three incident board frequencies, $c$ is a sum of fifth powers of nonnegative mixtures of translates of $V=U^{\otimes3}$, where $U$ is the **one-board** normalized spectrum of B133. This follows by expanding the folded labels before powering, then summing over the other remaining labels. Averaging over other rows only adds translates with positive coefficients.

On a line parallel to $h$, $b'$ is a mixture of translates of $w$ times the mean of $c$ on that line. For mixture probabilities $\alpha_i=c_i/\sum c_i$, pairing locations $i,i+3$ and using convexity on the residual mass gives a fractional saving of at least
$$
 2\min(\alpha_i,\alpha_{i+3})\,\Delta,\qquad
 \Delta=1-\frac{\mathbb E\left[((w+w(\cdot+3))/2)^r\right]}{\mathbb E w^r}
$$
relative to the pure upper bound $(P_h c)^r\mathbb E w^r$. Zero lines contribute nothing. Average over $i$ and use $\min\alpha\ge(\min\alpha)^r$. Since $P_h c=P_h b'$ and $\mathbb E(P_h c)^r\le\mathbb E c^r$, the fractional saving over all lines is at least
$$
 \frac{2\Delta}{7^r}\frac{\mathbb E\min(c,c(\cdot+3h))^r}{\mathbb E c^r}.
$$

On each three-board slice write $c=\sum_l(V*z_l)^5$ with $z_l\ge0$ and convolution by sums. Put $J=\min(V,V(\cdot+3h))$ on the slice. Both $c$ and its translate dominate $\sum_l(J*z_l)^5$. The sum over the slice of the $r$th power of this lower bound is at least
$$
 (\sum J^6)\sum_x(\sum_l z_l(x)^5)^r
$$
by dropping nonnegative cross terms first at power five, then by superadditivity at power $r$. The sum of $c^r$ is at most $(\sum V)^6\sum_x(\sum_l z_l(x)^5)^r$ by triangle inequality in outer $\ell_6$ and inner $\ell_5$. The ratio is therefore bounded below by the product over the three signed ports $v$ of
$$
 \frac{\sum_x\min(U(x),U(x+3v))^6}{(\sum U)^6}.
$$
The [checker](../checks/loop_mass.py) includes both pools and either sign. With the factor $2\Delta/7^r$ this exceeds $\eta$. Iterate over $S$ to obtain (2).

## Consequence for the pairing

Set $f=b^{1/5}/\|b\|_r^{1/5}$, $g=G/\|G\|_6$ and $R=\mathbb E g f^5$. On each $S$ grid, $b$ is a mixture of translates of $w^{\otimes s}$ times its grid mean, by expanding the remaining labels together. Concavity gives $P_S b^{1/5}\ge(\mathbb E w^{1/5})^s(P_S b)^{1/5}$. Thus (2) yields
$$
 \mathbb E(P_S f) f^5\ge [p_* /(1-\eta)]^s
$$
since $\mathbb E w^{1/5}/\mathbb E w^r=p_*$. By the scalar sixth-power expansion, $\|(g-f)/2\|_6^6+\|(g+f)/2\|_6^6\le1$. Testing the second norm against $f^5$ gives $\|g-f\|_6\le2[3(1-R)]^{1/6}$. Telescoping the six factors gives
$$
 p(S)\ge [p_* /(1-\eta)]^s-12[3(1-R)]^{1/6}. \tag{3}
$$
The exponent in (3) retains the cost correction even when no separate-label approximation is valid.

A deficit below the right baseline by a fixed amount for one row, or by $e^{-o(m)}$ on sublinear sets, would exclude exponential accuracy for this witness. A deficit against (1) at that scale excludes the sixth-moment sign test itself. Neither bound asserts such a deficit exists. The remaining calculation is a weighted loop marginal on the original wiring. The Bernoulli probability at a single random input is not the loop marginal.

## A threshold valid at every even order

Let $\ell(d)$ be the fraction of active outputs, or any weighted average of their nonzero indicators with fixed probability weights. Put $B=1+1/\cos(\pi/7)$ and $\ell_*=1-1/B=0.5260\ldots$. For **every** fixed even $q\ge2$ there exists $c_q>0$ such that a successful exponential sign test requires the first step of the analogous weighted $q$-loop to have
$$
 \mathbb E_{\rm loop}\ell(d_1)\le\ell_*-c_q+o(1).
$$
For $q=6$ one can use $1-p_*=0.48321238450\ldots$ for the main upper bound by (1).

Indeed on a single output line a nonnegative first harmonic $f$ with mean one has maximum at most $B$. Thus $\mathbb E f^q/\mathbb E f^{q-1}\le B$, strictly since equality would force all entries to be zero or $B$, contrary to $7/B$ not being an integer. Compactness gives a uniform maximum $B_q<B$. Apply the grid shift proof of (1) on one line with power $q$, losing at most $2^q7^{1/q}\|G_-\|_q/\|G\|_q$. This gives zero probability at least $1/B_q$ up to this error, proving the assertion by averaging. Orders above six need no phase-independence claim.

Consequently **no symmetric probability supported entirely on $\ell(d)\ge\ell_*-o(1)$ can have an exponentially small negative spectral minimum**, even if its weights vary with the wiring. Otherwise $G(0)=1$ and $\|G_-\|_\infty\le e^{-cm}$ imply $\|G_-\|_q/\|G\|_q\le49^{m/q}e^{-cm}$, a contradiction for large fixed even $q$. The threshold includes the boundary where averaging the cosines at frequency three alone gives no strict obstruction.

The argument also requires a constant loop probability on $\ell(d)\le\ell_*-c_q/2$ for any successful fixed even order, since $\ell\ge0$. It does not assert that the original conflict law and its loop marginal have comparable probabilities. This restriction applies to positive conflict weights. It does not bound independent density from below.
