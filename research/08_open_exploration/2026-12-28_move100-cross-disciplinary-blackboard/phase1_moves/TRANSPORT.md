# A two-sided test at each revealed letter

[Prediction](PREDICTION.md) used only the old prefix representation to score letters. [The masked family](ORDERS.md) hides a linear loss from that test. Here the old vectors are paired with complementary vectors of the **new** prefix. [On the masked family](MASKED.md) this recovers the leading term in every order, allowing explicitly charged dual slack. [B53](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) ruled out deleting too few words to remove mixed pairs. We keep all words, use signed inner products, and require confusability on the past only. A pair need not remain confusable on its suffix.

## The score

Take any distribution on a separated full code, and any fixed coordinate order. Omit zero masses. Before a step write $u$ for a prefix, $\pi$ for its law. After the step write $v=(u,i)$ with law $p$. Use the confusability graphs and log maxima $F,F'$ of [OCCUPIED](OCCUPIED.md), without merging prefixes. Thus the nonnegative losses $L=\log T+F'-F$ sum to $\Delta=n\log T-H(X)$, where $T=\vartheta(C_7)$ and $X$ is the full word.

Choose optimal old unit vectors $a_u$ with handle $h$, orthogonal on separated prefixes, and overlaps $\sqrt{x_u}$. Choose any new unit vectors $b_v$ orthogonal on distinct **confusable** new prefixes, with handle $g$ and positive overlaps $\sqrt{y_v}$. Set
$$
 \sigma=\sum_v p_v\log(p_v/y_v)-F',\qquad d_v=a_u\otimes b_v,\qquad
 S=\frac{1}{T}\left\|\sum_v\sqrt{p_v}d_v\right\|^2 .
$$
Then
$$
 0<S\le1,\qquad 0\le-\log S\le L+\sigma,\qquad
 \sum_{\rm steps}(-\log S-\sigma)\le\Delta. \tag{1}
$$
Here $\sigma\ge0$ and **zero slack is always available**. Different representations may be chosen at different steps. The score $-\log S$ uses no handle. A constant times $n$ on the left for some choice on every putative theta-rate sequence would prove strictness. No such universal lower bound is known.

**Dual justification.** Pairing any primal and complementary family on the same graph gives orthonormal tensor products, so Bessel gives $\sum x'_v y_v\le1$ and Jensen gives $\sigma\ge0$. For an optimizer $x'$ set $y_v=p_v/x'_v$. The supporting derivative gives $\sum y_v z_v\le1$ on the primal body. To realize the complementary family put $s_v=\sqrt{y_v}$. Complete the diagonal and confusable entries of $I-ss^\top$ to a PSD matrix. Indeed the cone of such partial PSD matrices is closed because all diagonal entries are specified, bounding every entry of convergent-data completions. By separation it suffices that $s^\top M s\le\operatorname{tr} M$ for every PSD $M$ vanishing on separated pairs. Factor $M$ as the Gram of vectors $m_v$. For unit $f$ apply Cauchy–Schwarz to $\sum s_v\|m_v\|\langle f,m_v/\|m_v\|\rangle$ and use the supporting inequality for the normalized vectors, omitting zeros. Take the supremum over $f$. Adding $s_v g$ to the completion vectors in a fresh handle direction gives the required $b_v$.

**Proof of (1).** Write $\ell_i$ for unit cycle vectors of Gram $K=I+\gamma A(C_7)$, $\gamma=1/(2\cos(\pi/7))$, with handle $H$ giving overlaps $1/\sqrt T$. The $d_v$ are orthonormal within a letter and orthogonal between neighboring letters. Thus $d_v\otimes\ell_i$ are orthonormal. Projecting their square-root weighted sum onto the letter handle gives squared norm $S\le1$. Its overlap with $h\otimes g\otimes H$ is
$$
 \sum_v p_v\sqrt{x_u y_v/(Tp_v)}\ge \exp(-(L+\sigma)/2).
$$
This proves the lower bound on $S$.

## Four signed equations per prefix

Write $c_2=1/\gamma-1$, $c_3=(1-c_2)/\gamma$, $c_{-j}=c_j$. For $j=i\pm2,i\pm3$ put
$$
 E_{v,j}=\left\langle d_v,\sum_{w:\,\text{letter }j}\sqrt{p_w}d_w\right\rangle
                  -c_{j-i}\sqrt{p_v}.
$$
Only confusable or identical old prefixes can contribute. In **every** order
$$
 \sum_{\rm steps}\sum_{v,j} E_{v,j}^2\le
 \frac{T^2}{1-2\gamma\cos(\pi/5)}\sum_{\rm steps}(1-S)
 \le \frac{T^2}{1-2\gamma\cos(\pi/5)}\left(\Delta+\sum_{\rm steps}\sigma\right). \tag{2}
$$
This uses two directions at each of the two distances. Cancellation between different directions cannot conceal a missing supplier.

To see this, $\sqrt T H=\ell_i+\sum_{j=i\pm2,i\pm3} c_{j-i}\ell_j$. Take inner products at $i,i\pm1,i\pm2$ and use the cubic for $\cos(\pi/7)$ at $i\pm3$, or use the five independent columns at $i,i\pm2,i\pm3$ (their Gram is $1\oplus K[P_4]$ and $K$ has rank five). Put $z_j=\ell_j-H/\sqrt T$. Then
$$
 R=\sum_{v=(u,i)}\sqrt{p_v}d_v\otimes z_i,\qquad \|R\|^2=1-S.
$$
Contracting $R$ against $d_v$ gives exactly $\sum_j E_{v,j}z_j$. On these four columns the uncentered Gram has least eigenvalue $1-2\gamma\cos(\pi/5)$. Their span is perpendicular to $\ell_i$, so removing $H$ retains at least $1/T$ of squared norm. Finally $\sum_v d_v d_v^\top\preceq TI$ by Bessel against the orthonormal tensors with the letter handle. Combining proves (2).

## What the entropy of an actual code forces

At a fixed step and old prefix define for $j=i\pm2,i\pm3$
$$
 J_{u,i,j}=\sqrt{p_{ui}}\sum_{u'\ne u}\sqrt{p_{u'j}}\langle d_{ui},d_{u'j}\rangle .
$$
Use zero if the row is absent and omit absent summands. Let $B$ sum $|J_{u,i,j}-J_{u,j,i}|$ over all steps, prefixes and unordered letter pairs at distance two or three. The inner products may have either sign. This measures signed transfers between **different** old prefixes, after cancellation. With $\mathcal E$ the left side of (2),
$$
 \boxed{\quad B\ \ge\
 \frac{T-1}{\log 7}\big(n\log7-H(X)\big)-2\sqrt{n\mathcal E}.\quad} \tag{3}
$$
In particular any theta-rate sequence requires $B\ge (0.88929-o(1))n$ for every order and every choice of representations of total slack $o(n)$. This is a necessary condition. It does not give a bound on $B$ in the opposite direction.

**Proof.** Multiply the equation defining $E$ by $\sqrt{p_{ui}}$ and subtract the reverse equation. The same-prefix contribution cancels by symmetry, leaving $c_{j-i}(p_{ui}-p_{uj})$ up to the two weighted errors. This still holds when one row is absent. The sum of the absolute errors is bounded by Cauchy–Schwarz since each mass is used four times.

For any distribution $q$ on the cycle,
$$
 \sum_{i=0}^6\sum_{k=2,3}c_k|q_i-q_{i+k}|
 \ \ge\ \frac{T-1}{\log7}(\log7-H(q)).
$$
Decompose into a mixture of uniform upper level sets. The left side is affine on this nested mixture, the entropy deficit is convex. For set size $l=1,6$ the weighted boundary is $2(c_2+c_3)=T-1$. For $2\le l\le5$ its minimum is $2c_2+4c_3$. Each cycle contributes at least two edges, and a proper arc of size 2 or 3 in the step-two cycle cannot be an arc in the step-three cycle. Use complements for 4 and 5. These minima exceed or equal $(T-1)l\log(7/l)/\log7$ ([finite check](../checks/transport.py)). Apply the inequality to the conditional letter law at each $u$, multiply by $\pi_u$ and use the entropy chain rule.

**Controls.** On the pentagon use the analogous two columns with $c_2=2\cos(\pi/5)-1$. The uniform diagonal has $S=1$ at both steps and a nonzero transfer on the second step. Any nonlinear keyed pentagon attaining theta has $S=1$ in all orders at zero slack by (1). The scalar inequality works for other graphs with their own Lovász representation. The four signed equations and constants are heptagon specific. No new spectrum point, complement value in W32.3 or inference equating capacity with theta on the Haemers graph is involved.
