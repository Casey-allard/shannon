# A local certificate with a converse independent of prefix size

[TRANSPORT](TRANSPORT.md) measures the squared Frobenius norm of a matrix. A high value need not by itself supply a good pair of handles. Use the top singular value and then eliminate the handles from the certificate. This overcomes the false inference in [ORDERS](ORDERS.md) from a vanishing one-sided predictor to a small step loss.

Write $G,G'$ for the actual prefix graphs before and after one letter. On positive support, $v=(u,i)$ has mass $p_v$ and $u$ has mass $\pi_u$. Write $\mathcal T(G)$ for the body of squared overlaps of unit vectors orthogonal on separated pairs, as in [SWITCH](SWITCH.md). An explicit witness is a PSD Gram with handle entry 1, vertex diagonal equal to the handle row, and zeros at distinct nonedges. Let $T=\vartheta(C_7)$.

**Certificate.** Give $s\in\mathcal T(G')$, positive, and $t\in\mathcal T(\overline G)$ such that
$$
 \sum_{i:p_{ui}>0}\frac{p_{ui}}{s_{ui}}\ \le\ M t_u\qquad\text{at every }u. \tag{1}
$$
The letter costs at least $\log(T/M)$ in log deficit. Only feasibility is required. Uncertified steps can be omitted. The local minimum $M_*$ is attained, and
$$
 0\le\log(T/M_*)\le L\le 2\log\!\left(1+\sqrt{2T(1-\sqrt{M_*/T})}\right). \tag{2}
$$
Thus $M_*\le T$ and for **every** order, with $D=\sum\log(T/M_*)$,
$$
 D\le \Delta=n\log T-H(X)\le 2\sqrt{TnD}.
$$
An extensive loss cannot be hidden from the optimal local certificates by increasing the width, changing the order or distributing it among many tiny losses. This equivalence does not show that the loss is extensive on arbitrary codes. The useful direction for a strict upper bound is to exhibit witnesses on a positive fraction of steps with $M$ uniformly below $T$.

## A matrix and its largest singular value

Put
$$
 \rho=\max_{z\in\mathcal T(G),\,w\in\mathcal T(\overline{G'})}
 \sum_v\sqrt{p_v z_u w_v/T}.
$$
Equivalently maximize the operator norm of $T^{-1/2}\sum\sqrt{p_v}a_u b_v^\top$ over admissible unit representations before and complementary representations after. The two singular vectors can be the handles. Individual signs may be chosen to make overlaps nonnegative. For given representations this squared operator norm is at most $S$ of TRANSPORT.

Let $x,x'$ maximize the two primal log objectives, $y=p/x'$ and $r_v^2=x_u/(T x'_v)$. Thus $L=-\mathbb E\log r^2$. The optimal pair $x,y$ gives $\rho\ge\mathbb E r\ge e^{-L/2}$. For maximizing $z,w$ put $m_v^2=z_u w_v/(T p_v)$. Bessel on the orthonormal tensors of TRANSPORT gives $\mathbb E m^2\le1$, so $\mathbb E(1-m)^2\le2(1-\rho)$. Also
$$
 \mathbb E(m/r)=\mathbb E\sqrt{(z_u/x_u)(w_v/y_v)}\le1 .
$$
Indeed the first ratio has mean at most one by the supporting derivative and the second by $\sum x'_v w_v\le1$. The crucial uniform bound is
$$
 \mathbb E r^{-2}\le T\sum_u \pi_u\frac{\max_i x'_{ui}}{x_u}\le T.
$$
Picking a maximizing child independently at each prefix gives a feasible old representation, since separated parents stay separated. Cauchy–Schwarz now gives
$$
 e^{L/2}\le\mathbb E(1/r)\le1+\sqrt{2T(1-\rho)} .
$$
This proves (2) once $M_*=T\rho^2$. The summed estimate follows from $1-\rho\le-\log\rho$.

## Eliminating the maximization

The body of the complement is precisely the nonnegative set of linear functionals at most one on the original body. This is the PSD completion proof in [TRANSPORT](TRANSPORT.md), which uses only the supporting inequality for the proposed functional.

For any certificate, Cauchy–Schwarz bounds $\sum_v\sqrt{p_v z_u w_v}$ by
$$
 \sqrt{\sum_v z_u p_v/s_v}\sqrt{\sum_v s_v w_v}\le\sqrt M .
$$
Conversely maximize the same sum with the additional term $\epsilon(\sum_u\sqrt{z_u}+\sum_v\sqrt{w_v})$ on the product of the two bodies. Write $A$ for the resulting value. All coordinates are positive, since mixing toward strictly positive points gains order $\sqrt{\delta}$ at a zero and loses at most order $\delta$ elsewhere. Taking supporting derivatives in each variable separately shows that the following vectors belong to the indicated bodies,
$$
 t_u=\frac1A\sum_i\sqrt{p_{ui} w_{ui}/z_u}\quad(t\in\mathcal T(\overline G)),\qquad
 s_v=\frac1A\sqrt{p_v z_u/w_v}\quad(s\in\mathcal T(G')).
$$
Twice the derivative paired with the current point is at most $A$ in each variable. Dropping the nonnegative regularizer derivatives preserves the inequalities. Now (1) holds at equality with $M=A^2$. Let $\epsilon$ decrease to zero and take a compact subsequence. Since $t_u\le1$, each $s_v\ge p_v/A^2$ stays positive. This proves the claimed minimum.

## Checks that discriminate the tests

- For a deterministic separation of a uniform cycle by $i=2u$, the new graph is edgeless. Use $s_v=1/7$, $t_u=T/7$ to obtain $M=7/T$ and the full loss $\log(T^2/7)$. The pentagon version gives $M=5/\sqrt5=\sqrt5$ and no gain. The nonlinear keyed pentagon has zero loss at every step by telescoping.
- For the [masked family](MASKED.md), the counted deficit and (2) force $D\ge\Delta^2/(4Tn)$ **in every order**, with no dual slack. The pullback in MASKED gives the sharper leading term with charged slack. These are different claims.
- A cheap attempt uses $s_{ui}=x_u/T$ from a product with one cycle vector per letter, and $t_u=\pi_u/x_u$. This gives $M=T$ with equality in every row. Changing only $t$ cannot improve it because $\sum x_u t_u\le1$. A new representation has to exploit which prefix pairs actually separate after the step.
- The same proof works on other graphs with their own Lovász representation of constant handle overlap. It makes no prediction of equality on the Haemers graph or of a complementary spectrum value in W32.3. The width-free converse uses actual unmerged prefixes.
