# Conditional balance when two diffuse selections agree

[JOINT_TILT](JOINT_TILT.md) tests fixed coordinates. [B85](G25-REVIEW.md) hides a large exceptional block by randomizing its address. We test a block visible to both sides even when they agree only on selected outcomes. There is no conditioning cost for the event on which they agree.

Work in the setting of [WITNESS_MOMENTS](WITNESS_MOMENTS.md). Choose any two admissible arrays $x_i(X),y_i(U)$ there, dropping all support, class and activity restrictions. Let $i$ be a uniform sampled row. Consider any event $E$ in this experiment on which the expected deficit vanishes in the sense
$$
 \mathbb E[\mathbf1_E(1-\langle x_i,y_i\rangle)]=o(1).
$$
For every supported nonzero letter and report pair $(a,z)$,
$$
 \mathbb E\mathbf1_E\left|
 \sum_{j\in J^c} x_{ij}^2
  \left(\mathbf1_{\{X_j=a,U_j=z\}}-
    \mathbf1_{\{X_j\ne0\}}\pi_*(a,z)\right)\right|=o(1), \tag{1}
$$
where $\pi_*$ is the uniform nonzero letter followed by the usual report. This holds also with $y_{ij}^2$. Thus where they agree on a large block of nonzero sites, the **realized** weighted letter and report frequencies must balance. No assumption on the probability of agreement elsewhere is required. The assertion gives absolute errors, so it is vacuous for vanishing events.

## Proof

Use the [matching construction](MATCHING_LIFT.md) with each row index as an anchor only. Leave all path factors unchanged. At each matched outside site use the same admissible local projection with nonnegative overlap ratio $D(X_j,U_j)$ bounded on the original support. Take the amplitudes $\sqrt{r!}\prod_{j\in H}x_{ij}$ and $\sqrt{r!}\prod_{j\in H}y_{ij}$. No endpoint or interior restriction is needed for a replacement defined on the whole alphabet. On each matched edge the ratio is the product of its $r$ ratios. For fixed $r$ this preserves the uniform estimate on the logarithmic error.

Dividing the bilinear inequality by $2k$ and removing repeated indices as in WITNESS_MOMENTS gives
$$
 \mathbb E\left(\sum_j x_{ij}y_{ij}D(X_j,U_j)\right)^r\le 1+o(1).
$$
The repeated-index error is multiplied by at most $\|D\|_\infty^r$. Therefore the positive part of the sum minus one tends to zero in mean by Markov's inequality for all fixed orders followed by boundedness.

For any fixed centered $|f|\le1$ on the nonzero pairs, use the projections of JOINT_TILT with ratios $1\pm\delta f-C\delta^2$ there and 1 at zero. Extend $f$ by zero at zero. For either sign the preceding estimate gives
$$
 \delta\,\mathbb E\mathbf1_E\left(\pm\sum_j x_{ij}y_{ij}f(X_j,U_j)\right)_+
 \le o(1)+\mathbb E[\mathbf1_E(1-\langle x_i,y_i\rangle)]+C\delta^2 .
$$
Take the limit for each fixed small $\delta$, then send $\delta$ to zero. On $E$ one can replace the product by either square in mean by Cauchy–Schwarz and $\|x_i-y_i\|^2\le2(1-\langle x_i,y_i\rangle)$. Centering the indicator gives (1).

For uniform weights, equality of the selected address sets on $E$ suffices. For example on a positive fraction of rows the two sides cannot agree on growing sets consisting only of silent sites with bounded fractional loads. Every silence is nonzero and the uniform nonzero channel reports with probability $u/3$. This argument also excludes mixed sets where only the report rate among nonzeros is wrong. All uses of the tangent calculation are specific to the heptagon. No estimate on the pentagon, W32.3 or the Haemers graph is needed or implied.
