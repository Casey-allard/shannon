# B134 · Independent random perturbations obstruct repair

[Dense case and notation](LOOPS.md) · [One-site checks](../checks/loop_mass.py) · [Unperturbed family](POOLS.md)

**Theorem.** Start with any deterministic matrix $H_0$ of the same size as in B133. Independently for each output and board, add a uniform pair of coefficients over $\mathbb F_7$ with probability $\beta$, adding zero otherwise. Suppose $s=\beta m$ satisfies $s/\log m\to\infty$, allowing $\beta=1$. With probability tending to one the resulting map satisfies
$$
 \alpha/49^m\le\exp(-\Omega(s)).
$$
In particular every fixed positive density gives exponential loss, uniformly in the initial choice. For vanishing density the displayed estimate alone is compatible with sublinear repair. No conclusion follows for $\beta=0$, fixed degree, or dependence between the added pairs. This changes the independent uniform row hypothesis of B133. We compare errors **relative** to the full-rank term at order six, where the actual heptagon weights first give the strict inequalities used here.

Use $Y_{j,m}=\sum_z p_z^j=Y_j^{m+o(m)}$ and $M=C^6Y_{6,m}$. In the proof $\epsilon$ denotes a quantity bounded by $e^{-c s}$ for some constant $c>0$ that may decrease between lines. Polynomial losses are absorbed since $s\gg\log m$.

## Short inputs and approximate uniformity

Discard inputs of board weight below $\delta m$ with $\delta>0$ fixed sufficiently small. Denote the truncated transform by $G'$. Even without showing that the discarded weights vanish, this is a valid obstruction since it uses only conflicting differences. In fact with high probability no nonzero conflict is discarded. For weight $j>0$ the probability of confusable outputs is at most
$$
 (1-\tfrac47(1-(1-\beta)^j))^k\le\exp(-c m\min(\beta j,1)).
$$
Sum over at most $\binom mj22^j$ candidates. When $\beta j<1$ the exponent dominates $O(j\log m)$, and otherwise choose $\delta$ small enough for the entropy of this ball to be below $c$.

For a tuple $d_1,\ldots,d_q$ the transform of one row's output law at $b\in\mathbb F_7^q$ has magnitude $(1-\beta)^{\mathrm{wt}(\sum b_i d_i)}$. The fixed matrix contributes only phases. Let $W_0$ be the span of the coefficients giving combinations of weight below $\tau m$, and $V=W_0^\perp$. Convolving the output law with uniform measure on $V$ changes each entry by at most $e^{-\tau s}$ by inversion. Thus the expected one-row product of the $L$ weights is at most $B_V+O(e^{-\tau s})$, since its average on a coset of $V$ is maximal at zero. Here $B_V\ge7^{-q}$ for fixed $q$. Over all rows this costs a factor at most $1+\epsilon$.

## Sixth moment upper bound

Use $q=6$, $\sum_i d_i=0$, $6\tau<\delta$. Take a basis of $W_0$ from the short combinations. Off a set of at most $6\tau m$ boards all scalar columns belong to $V$. Thus $V$ has no zero projection by truncation and lies in the zero-sum hyperplane. For each proper subspace $V$ of that hyperplane the input sum is at most
$$
 A_V^m\sum_{i\le6\tau m}\binom mi A^{6i}
$$
by allowing all values on the exceptional set and using $A_V\ge1$. The additional exponential rate tends to zero with $\tau$.

For rank one, Hölder over the six nonzero multiples of the parametrizing variable (multipliers may repeat) gives $A_V B_V^\rho\le T_6$. For all other proper spans the partition bound of B133 applies. The checker verifies
$$\max(T_6,C_2C_4,C_2^3)<R_6.$$
Choose $\tau$ small enough to preserve this gap. When $V=\mathbf1^\perp$, every column belongs to $V$ without exceptions by the exact loop relation. Therefore (1) of B133 gives
$$
 \mathbb E\sum_\xi G'(\xi)^6\le(1+\epsilon)M .
$$

## Positive peaks and their overlaps

Put $b_\xi=\sum_{\pi z=\xi}p_z^5$ and $D=\sum_\xi b_\xi^{6/5}$. As in B133, $D$ is between $Y_{6,m}$ and that same quantity plus a sum over distinct colliding labels with weights $(p_zp_{z'})^3$. To bound the latter, group by output frequency difference $h=j-j'\ne0$, of weight $i$. The board frequency difference must be $-H^\top h$, with independent blocks distributed as a fixed shift plus a mixture of a point at zero of weight $v=(1-\beta)^i$ and uniform law. Cauchy-Schwarz bounds the shifted correlation of $U^3$ by its squared norm. Averaging the uniform component gives the ratio
$$
 c_*=\frac{(\sum U^3)^2}{49\sum U^6}<1 .
$$
Thus the board correlation relative to its value at zero is at most $(v+(1-v)c_*)^m$ in expectation. For $i\le\eta m$ bound the output correlation by its value at zero as well. Sum over $\binom ki6^i$ differences exactly as for short inputs, choosing $\eta>0$ small. The relative cost is at most $\epsilon$. For $i>\eta m$ use $v\le e^{-\eta s}$ and sum the output correlations unrestricted. The limiting relative exponential base is
$$c_* \left((\sum W^3)^2/\sum W^6\right)^\rho=Y_3^2/(49Y_6)<1.$$
Hence $\mathbb E D\le(1+\epsilon)Y_{6,m}$.

## Positive pairing and concentration

Define $S_K=\widehat{U^5}$ and $S_L=\widehat{W^5}$, both nonnegative by convolution. Then
$$
 X=\sum_\xi G'(\xi)b_\xi
   =\sum_{\mathrm{wt}(d)\ge\delta m}(KS_K)^{\otimes m}(d)(LS_L)^{\otimes k}(Hd).
$$
For retained $d$ the law of $Hd$ is within relative $\epsilon$ of uniform at every point. Under uniform outputs and without the cut the sum of expectations is exactly $C Y_{6,m}$ by Fourier inversion. The cut loses an exponentially small fraction since $(KS_K)(0)<\sum KS_K$ (the fifth convolution includes every original positive entry). Reduce $\delta$ if needed before choosing $\tau$. Thus $\mathbb E X=(1+O(\epsilon))C Y_{6,m}$. Young's inequality (2) in B133 now implies
$$\mathbb E\sum_\xi (G'_-(\xi))^6\le O(\epsilon)M.$$

We need the positive moment to be large on typical matrices. In $\mathbb E X^2$, pairs without a nontrivial combination of weight below $\tau m$ give at most $(1+\epsilon)(C Y_{6,m})^2$ by relative uniformity. The other pairs obey $e=bd+r$, $b\ne0$, $\mathrm{wt}(r)<\tau m$. For each $b,r$, sum the input products by Cauchy-Schwarz, giving at most $(\sum (KS_K)^2)^m$. The output pair per row is within additive $O(e^{-\tau s})$ of a mixture of cosets of the line $(t,bt)$, since two independent short relations would force each word to have weight below $2\tau m$. On each coset use Cauchy-Schwarz again, giving at most $\sum (LS_L)^2/7$ before the small error. Using $S_K\le\sum U^5$ and $S_L\le\sum W^5$, the relative base before counting $r$ is at most
$$
 T_2Y_5^2/Y_6^2<1.
$$
The checker verifies this strict inequality. Reduce $\tau$ so the $\sum_{j\le\tau m}\binom mj48^j$ possibilities preserve the gap. This proves concentration by the second moment bound.

Consequently with high probability $X\ge C Y_{6,m}/2$, $D\le 2Y_{6,m}$ (apply Markov to the nonnegative excess), and the negative sixth moment is at most $e^{-\Omega(s)} M$. Hölder gives $\sum (G'_+)^6\ge X^6/D^5\ge M/2^{11}$. Apply the [global spectral ratio](SPECTRAL_MASS.md) to finish.

**Boundary.** In the original pooled model even one output row has a fixed short representation, so the overlap estimate cannot be imported unchanged. Similarly, the row law for a fixed high-support input need not be close to uniform when all coefficients are confined to its original sparse neighborhood.
