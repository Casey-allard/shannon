# Exactly which information can the matched gain pay for?

[B96](PLANTED.md) pays four times a small label rate by choosing it after finding the gain. Here the label rate can be forced by the observation. We distinguish the observation from the [five-role simulation](ROLES.md) and the observation factoring the **pair marginal**. Their higher Fourier responses differ, and this difference amplifies on long blocks.

For any block length use $\Pi=\pi^{\otimes k}$ as in [ADAPT](ADAPT.md), uniform word law $U$ and pair transition $T=\Pi(X_2\mid X_1)$ (local notation, not theta). For an input law $p$ let
$$
 G(p)=5D(p\Vert U)-\min_{Q_i=p}D(Q\Vert\Pi).
$$
This is exactly the matched gain of ADAPT since its optimal scaling minimizes divergence by the chain rule for the log density. Define $G_2(T,p)$ similarly with two marginals and reference $U(x)T(x,y)$.

## A dimension-free comparison

For any channel $V$ with reference output $m=UV$ such that two independent posterior words given that output have law $U(x)T(x,y)$,
$$
 G(p)\ge 4G_2(T,p)\ge 4D(pV\Vert m). \tag{1}
$$
This includes the explicit three-letter window channel in [HISTORY](HISTORY.md). It also holds with $V=T$ in the last divergence by data processing through the posterior channel. In particular for any label $L$ with conditional inputs $p_l$ the mean gain is at least
$$
 4I(L;Y)+4D(P_Y\Vert m),\quad Y\mid X\sim V.
$$
A decodable label on an exponential alphabet thus costs at most the mean gain up to sublinear error by Fano. This bound by itself does not certify the output overlap or separations in ADAPT.

**Proof.** Put $s=q/U$ for a positive probability $q$. The conditional four-variable form
$$
 F_x(s)=\mathbb E_\Pi[\prod_{j=2}^5 s(X_j)\mid X_1=x]
$$
is convex on the nonnegative cone. Indeed fixing three of the five vertices leaves a pair matrix proportional to the product kernel $K^{\otimes k}$ scaled on both sides by the same nonnegative diagonal. Thus the Hessian is PSD by summing nonnegative multiples of these matrices. By homogeneity $F_x^{1/4}$ is convex as the gauge of the convex unit sublevel set. Its tangent at one gives $F_x(s)\ge(Ts(x))^4$. Write $Z_s=\mathbb E_q F_X(s)$. The log-sum inequality yields
$$
 5D(p\Vert q)+\log Z_s\ge4[D(p\Vert q)+\mathbb E_p\log(Ts)].
$$
The bracket dominates $G_2(T,p)$. Indeed any coupling with both marginals $p$ pays at least $D(p\Vert U)$ on its first marginal and at least $\mathbb E_p\log s-\mathbb E_p\log(Ts)$ on the conditional second marginal by testing with $\log s$. Minimize the left over $q$ by ADAPT, taking positive approximations at support boundaries.

For the second inequality draw a frame from $pV$ and two independent words from the $p$-posterior. Their joint law with the frame has divergence $2D(p\Vert U)-D(pV\Vert m)$ from the analogous reference by the chain rule. Forget the frame. This proves (1) without assuming that the five-word law is a mixture of identical redraws, which [B94](CEILING.md) precludes.

## Failure for the original detector

For $V$ now the original single-role channel $Z$ or its coarse version $B$ with no reveals, **no positive constant** replaces 4 in the final comparison uniformly over block sizes. Take $p_t/U=1+t f$ with $f(x)=\cos(6\pi\sum_i x_i/7)$. Let $\kappa$ be the third eigenvalue in absolute frequency indexing of the one-site pair transition. Let $\mu_V$ be the mean squared absolute third Fourier coefficient of the one-site posterior under uniform input. [The rational checks](../checks/five.py) give
$$
 .05537<\kappa<.05539,\quad \mu_Z>.1196,\quad
 \mu_B=(4\kappa+\mu_Z)/5>.0682 .
$$
The identity expands the squared modulus of the mean of the five template coefficients. Distinct roles give $\kappa$ and the diagonal gives $\mu_Z$.

The output divergence has second derivative at zero $\mu_V^k\mathbb E_U f^2$ by tensoring the channel and uniform centers. For the input scaling use a mean-zero log tilt $b$ applied identically to all five words. The derivative of its marginal density at zero is $(I+4T)b$, invertible on mean-zero directions since $T$ is PSD. Thus $b'(0)=f/(1+4\kappa^k)$ along this family. The derivative of the minimum divergence is $5\langle f,b(t)\rangle_U$ by differentiating the log partition formula. Hence
$$
 G''(0)=\frac{20\kappa^k}{1+4\kappa^k}\mathbb E_U f^2,\qquad
 \lim_{t\to0}\frac{G(p_t)}{4D(p_t V^{\otimes k}\Vert (U V^{\otimes k}))}
 =\frac{5(\kappa/\mu_V)^k}{1+4\kappa^k}.
$$
Here $V$ in the last display is one-site and $U$ is uniform on the block. The ratio is already below one at $k=3$ for the role and $k=8$ for the coarse frame. Small tilts preserve the mean twos margin by continuity.

Translate one input position by a uniform phase. Averaging these seven inputs gives $U$ and the phase information equals the displayed output divergence by covariance. Taking iid blocks gives a memoryless phase channel. For clarity, choose a random codebook of independent uniform phase strings at any rate strictly between $G/4$ and this information. Test whether each output information density against the reference exceeds a threshold strictly between code rate and information, times the block count. The true word passes with probability tending to one by independence. Each independent rival passes with probability at most the exponential of minus the threshold by Markov. The union bound gives a deterministic decodable codebook. The matched gain is additive on product inputs by the divergence chain rule and product optimizers. This makes the label cost obstruction operational for probability laws. These examples do not assert a separated extremal code or a failed five-word count.
