# A binary observation and the cost of identifying one letter

**Update.** [M99.83](TERMINAL.md) proves the uniform path gap. [G18](G18-REVIEW.md) separates the earlier necessary conditions from the full entropy estimate.

[B77](PALETTE.md) preserves the rate of an inner code, so rearranging its independent symbols cannot supply a rate increase. Try using confusable letters inside palettes. Distinguish zero at each coordinate, rotating first if desired. In a first model, words with different zero sets must be separated somewhere **by a zero**. Within each fixed zero set use any code on the remaining six-letter path. Here is a restriction on that model and an exact correction for arbitrary codes.

## Projection inequality

Use natural logs. Let $X$ be uniform on a physical code $C$ of size $M$ in length $n$, with $A=\{i:X_i=0\}$ and $W=\{i:X_i\in\{1,6\}\}$. Put $u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$ and $p=1/T$. Observe $Y$ consisting of $A$ and an independent $u$-thinning of $W$. Write $\mu_n$ for product Bernoulli $p$ on sets. Then
$$
 D(\mathcal L(Y)\Vert\mu_n)\ \le\
 \log\sum_y\frac{\Pr(Y=y)^2}{\mu_n(y)}
 \ \le\ \Delta=n\log T-\log M . \tag{1}
$$

Use the [standard Gram matrix](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_upper/README.md) $I+u\,\mathrm{Adj}(C_7)$ with unit vectors $v_j$ and unit handle $h$ having all overlaps $\sqrt p$. Project $h$ onto the line through $v_0$ or its orthogonal complement. Take products of the two components, using the line on $y$ and its complement elsewhere. These vectors $h_y$ are orthogonal with squared norms $\mu_n(y)$. For a product word vector $v_x$ the ratio $\langle v_x,h_y\rangle/p^{n/2}$ is exactly $\Pr(Y=y\mid X=x)$ by the three single-site cases. The sum of the word vectors has squared norm $M$ by independence. Bessel's inequality against the normalized $h_y$ gives (1), with Jensen for the first inequality.

## Six-letter problem

For an independent family $B\subseteq\{1,\ldots,6\}^m$ define
$$
 g(B)=m\log T-\log|B|-D(\mathcal L(Y_B)\Vert\mu_m)\ge0
$$
using the same observation, with no forced zeros. For $m=0$ take $g=0$. Fixing $A=a$ and deleting those sites gives a path code $B_a$. The divergence chain rule gives **exactly**
$$
 \Delta=\mathbb E\,g(B_A)+D(\mathcal L(Y)\Vert\mu_n)-H(A\mid Y). \tag{2}
$$
Indeed the conditional output divergence averages to $\mathbb E[|A|\log T+D(\mathcal L(Y_{B_A})\Vert\mu_{n-|A|})]$, also equal to the marginal divergence plus $I(A;Y)$. Use $H(X)=H(A)+\mathbb E\log|B_A|$.

Two words have overlapping output supports precisely when neither has a zero opposite one of $2,3,4,5$ in the other. The smallest common observation, if possible, is the union of their zero sets. Therefore the first model is exactly $H(A\mid Y)=0$. On an unrestricted theta-rate sequence (2) forces
$$
 H(A\mid Y)=\mathbb E\,g(B_A)+o(n).
$$
This applies separately to every choice of distinguished letters. One cannot omit the ambiguity term.

### What would constitute progress?

Does $\inf_{m\ge1,B} g(B)/m>0$ hold on the path? Equivalently, with $Z$ the $u$-thinning of the endpoint set of a uniform path word, is there a uniform linear saving in
$$
 \log|B|-H(Z)\ \le\ (m-\mathbb E|Z|)\log(T-1) \ ? \tag{3}
$$
The displayed inequality follows by expanding the product cross entropy. A positive answer would force **linear ambiguity** on all near-theta codes even when selecting the pivots adaptively before sampling $X$. Indeed $\mathbb E(n-|A|)$ is linear by $H(X)\le n h_2(b)+nb\log6$ with $b=1-\mathbb E|A|/n$. For example $b\le1/4$ gives an exponent below $\log T$. This would rule out the first model. An unrestricted contradiction would still need a separate comparison of ambiguity to the saving. If the infimum vanishes, an explicit sequence saturating (3) would help test whether the different zero sets could coexist.

The clique partition $12,34,56$ gives $|B|\le3^m$. Thus near saturation requires output divergence at least $m\log(T/3)-o(m)$, even though the unrestricted output has divergence $o(n)$. Both $\log |B|$ and the divergence are additive on products. A small ratio at a fixed length alone gives no vanishing ratio.

## A failed stronger count

Write $\mathcal D$ for the downward closure of all endpoint sets of $B$. The observation is supported on $\mathcal D$, so (1) implies $|B|\le T^m\mu_m(\mathcal D)$. Simply replacing $T$ by $3$ throughout this last bound is false. Take
$$
 B=\{12,14,26,31,33,45,51,53,65\}.
$$
This is an independent set of size nine with no word using endpoints twice. Its downward closure excludes just the doubleton. At parameter $1/3$ the proposed count gives eight. Adding $00$ produces a ten-word square in the first model. See [checks](checks/pivot.py).

The orthogonal decomposition works with the pentagon's own constants on both calibration families and requires no multiplicative inequality on other graphs. A strict saving for the path is a question specific to six letters. Neither (1) nor (2) implies a strict bound on the heptagon or on the Haemers graph.
