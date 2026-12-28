# G22 · A fresh exterior report can increase the slack

[Gemini's brief](G22.md) tested the conditional exterior cost of [EXPONENT](EXPONENT.md). Its four-word example disproves a comparison that would remove the label dependence by resampling.

Let $U'$ be an independent draw from the unaltered exterior channel given $X$, independent of $(U,L)$ there. Keep the joint law of $(X,L)$. Write $G_L$ for the average slack on the exterior code given $L$, and $G'_L$ for the same quantity using $U'$ and hence zero changed-channel cost. Since $U$ also has the unaltered law before conditioning on $L$,
$$
 G_L-G'_L=2I(U;L\mid X)+H(L\mid U)-H(L\mid U').
$$
Expand the two output divergences using identical unconditional report marginals. The difference can be negative even when no inactive flag sees a path endpoint.

Use the uniform code
$$
 (1;02),\quad (2;14),\quad (2;32),\quad (2;54).
$$
All six pairs separate in the exterior. Only the first exterior site can report. Its bit $F$ is the activity flag, with success probabilities $1,u,0,0$ on the four words. The path label is the edge 12 on letter 1, and on letter 2 it is 12 with probability $u$ for $F=1$ or $u(1-u)$ for $F=0$, otherwise 23. This is the kernel in [CLIQUE_COST](CLIQUE_COST.md) since $v_1$ is the unit vector of edge 12 and $v_2$ has first coordinate $u$.

[Enumeration](checks/split.py) gives in nats
$$
 K\approx0.01237996,\quad G_L\approx0.72346558,\quad G'_L\approx0.74682368.
$$
The check also certifies $K>0.01237$ and $G_L-G'_L<-0.02335$ with rational log bounds. Replacing $u$ by a rational within $10^{-9}$ moves the joint law in variation by at most $3\cdot10^{-9}$ by coupling both bits and the edge coin. Each coin probability is 1-Lipschitz at fixed earlier outcomes. The mismatch indicator and a 32-element alphabet bound the entropy change of every marginal. Cartesian powers multiply all three by the number of copies.

For the unnormalized squared mass
$$
 S_l(y)=\frac{(\sum_x\sqrt{P(x\mid l)}W(y\mid E(x)))^2}{T^D\mu_D(y)},
$$
both slacks include the same mean projection loss $\mathbb E[-\log\sum_y S_L(y)]\approx0.714878$. For either law the remaining terms are the output divergence to normalized $S_l$ and twice the posterior divergence to the word weights proportional to $\sqrt{P(x\mid l)}W(y\mid E(x))$. Expand the logs or use the pair divergence in SILENCE.

The stronger cancellation claim in the response is unsupported. Even when the label laws agree with their reference products and the inner posterior ratio is constant, the normalized squared output still depends on the original exterior report probabilities. In the exact case without exceptions $P(l\mid y)=h_{F(y)}(l)^2$ gives
$$
 \sum_x W(y\mid E(x))v_{A(x)}(l)
 = |C|P(y)h_{F(y)}(l)/\sqrt{\prod_i T_{F_i(y)}}
$$
under uniform input on $C$, using product vector notation. Squaring leaves a factor proportional to $P(y)/(\mu_D(y)\prod_i T_{F_i(y)})$ in the ratio to $P(y\mid l)$. Constancy needs a separate argument. Small forward KL alone also gives no exact pointwise cancellation. The example excludes the monotonicity shortcut and has a large positive slack. The lower bound by a fraction of $K$ remains open.
