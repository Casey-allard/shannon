# Marginal rigidity and a necessary prediction gain

**Update.** [M99.83](TERMINAL.md) proves the uniform path gap. [G18](G18-REVIEW.md) separates the earlier necessary conditions from the full entropy estimate.

Use [PIVOT](PIVOT.md) notation. Suppose path codes $B$ have $m\to\infty$ and $g(B)=o(m)$. For $X$ uniform on $B$, let $Z$ report each endpoint independently with probability $u$. The two tests below separate unconditional and conditional information. All logs are natural.

## Fixed coordinates

There is a constant $c>0$ independent of the code such that
$$
 g(B)\ge c\sum_i\|\mathcal L(X_i)-U_6\|_2^2 . \tag{4}
$$
Here is the perturbation argument supplied by independent review. Set $w_j=u\mathbf1_{j\in\{1,6\}}$, $G=I+u\,\mathrm{Adj}(P_6)$ and
$$
 R=ww^\top+(\mathbf1-w)(\mathbf1-w)^\top/(T-1).
$$
This is the projected Gram on the two directions $v_0$ and $k=(\sqrt T h-v_0)/\sqrt{T-1}$. The space $N=\ker(G-R)$ is spanned by the restrictions of $1,\cos(6\pi j/7),\sin(6\pi j/7)$ to $j=1,\dots,6$. Indeed the three sums of letter vectors belong to the span of $h,v_0$ by the whole-cycle Fourier decomposition. The six vectors span the original five-dimensional space (the cosine relation expresses $v_0$), so the residual has rank three. The three functions are independent. Write $\Pi$ for projection onto $N$.

The symmetric matrices supported only on the five path edges compress onto a hyperplane of symmetric forms on $N$. Any annihilator supported on $N$ has entries $J_{ij}=f_i^\top Q f_j$, with $f_j$ the column of the three displayed functions and $Q$ symmetric. The five entries $J_{i,i+1}$ vanish. As a function of the angular midpoint these are samples at five distinct points of a trigonometric polynomial of degree at most two. It is identically zero by the degree-four polynomial root bound. The first harmonic forces the two constant-to-linear coefficients to vanish since $\cos(3\pi/7)\ne0$. The second forces the last two diagonal entries equal and their cross entry zero. The constant term gives $Q$ proportional to $\mathrm{diag}(\cos(\pi/7),1,1)$. Choose the positive multiple. Thus $J$ has constant positive diagonal and $RJ=GJ$, with $(RJ)_{jj}=J_{jj}$.

For a real mean-zero six-vector $d$ of norm at most one, put $E=\mathrm{diag}(d)$. Choose symmetric edge matrices $L_1,L_2$ with
$$
 \Pi L_1\Pi=\Pi(ER+RE)\Pi,\qquad
 \Pi L_2\Pi=2C\Pi(I-R)\Pi .
$$
Both right sides annihilate $J$ under trace pairing by the diagonal identities. Use a fixed linear right inverse to bound their norms by $O(1)$ and $O(C)$. With $D=I+tE-Ct^2I$ one has
$$
 G+tL_1+t^2L_2\succeq DRD
$$
for large fixed $C$ and all sufficiently small positive $t$, uniformly in $d$. Indeed the difference on $N^\perp$ starts positive definite, the cross block is order $t$ with leading coefficient bounded independently of $C$, and the $N$ block starts at $t^2\Pi(2CI-ERE)\Pi+O_C(t^3)$. Take the Schur complement, choosing $C$ before reducing $t$.

At each position the left side is a Gram matrix with diagonal one and zeros on separated letters. Realize its vectors with the two specified projected coordinates multiplied by $D_{jj}$, adding orthogonal dimensions for the residual Gram. Products on $B$ are still orthonormal. For any choice of the perturbations across positions, the projected sum of word vectors in direction $z$ is its old coefficient times $\mathbb E[\prod_i D^{(i)}_{X_iX_i}\mid Z=z]$, since all initial contributions are nonnegative. Bessel and Jensen thus give
$$
 g(B)\ge 2\sum_i\mathbb E\log D^{(i)}_{X_iX_i}.
$$
Indeed divide the sum of squared coefficients by $|B|$, take logs and apply Jensen first under the original output law, then inside each conditional expectation. Take $d$ in the direction of the marginal deviation, and $t$ a sufficiently small constant times its norm, using $t=0$ at zero deviation. The linear gain in $t$ dominates the uniform quadratic cost, proving (4).

## Adaptive measurement with the original vectors

Choose any fixed ordering and let $q_i=\mathcal L(X_i\mid Z_{<i})$ be the random conditional six-vector. Then for another uniform constant $c'>0$,
$$
 g(B)\ge c'\sum_i\mathbb E\,\mathrm{dist}(q_i,N)^2. \tag{5}
$$
Keep the original word vectors. At each history keep the outcome-one direction $v_0$, but replace the outcome-zero direction by
$$
 k'=(k+t b)/\sqrt{1+t^2\|b\|^2},\qquad
 b=\mathrm{proj}_{\{v_0,k\}^\perp}\sum_j q_i(j)v_j.
$$
Use $b=0$ on null histories. The resulting tensor for each output string uses the direction chosen along its own history. These tensors are orthonormal by the first differing bit. For small fixed $t$ all outcome-zero coefficients stay positive since $\langle k,v_j\rangle=(1-w_j)/\sqrt{T-1}$ is bounded below. The same Bessel and Jensen argument gives a lower bound by twice the expected sum of log coefficient ratios. Given the history, the mean contribution before doubling is
$$
 \sum_j q_i(j)(1-w_j)\log\frac{\langle k',v_j\rangle}{\langle k,v_j\rangle}
 = t\sqrt{T-1}\|b\|^2+O(t^2\|b\|^2).
$$
Now $\|b\|^2=q_i^\top(G-R)q_i$ controls squared distance to its kernel. This proves (5). A change to the word Gram itself depending on the observed history would require a different justification.

## A nonzero amount of prediction is compulsory

Write $a=u/3$, $h_2$ for binary entropy in nats and $d$ for binary relative entropy. By (4), the mean absolute deviation of $\Pr(Z_i=1)$ from $a$ vanishes. Since $|B|\le3^m$, the divergence in [PIVOT](PIVOT.md) is at least $m\log(T/3)-o(m)$. Separating marginal divergences from the divergence to the product of the marginals yields
$$
 \sum_i I(Z_i;Z_{<i})\ge m[\log(T/3)-d(a\Vert p)]-o(m)>0.06m-o(m). \tag{6}
$$
The bracket lies in $(0.06532723,0.06532724)$ by the [rational enclosure](checks/pivot.py). This sum is invariant under the ordering. By (5) the conditional probabilities $u(q_i(1)+q_i(6))$ must fluctuate within the restrictions of the three-dimensional space $N$ up to vanishing mean error. Only its cosine coefficient can change the endpoint probability after normalization, since the sine terms cancel. An estimate ruling out this much prediction would give a strict path gap. For example, proving $\sum_i\mathbb E\,\|q_i-U_6\|^2=o(m)$ under near saturation for even one ordering suffices by continuity of binary entropy. The fixed-coordinate result (4) does not establish this.

The calculations concern the heptagon with one letter deleted. In particular the five-edge argument uses all five midpoint phases. No strictness for the pentagon, its nonlinear codes, the W32.3 complement, or the Haemers control follows from it.
