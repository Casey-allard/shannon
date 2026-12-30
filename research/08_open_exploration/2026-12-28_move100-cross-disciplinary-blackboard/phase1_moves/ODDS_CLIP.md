# Removing exceptions after softening

Use [edge splitting](EDGE_SPLIT.md) notation and assumptions. Everything below is at fixed $0<s<1$ except for the final rescaling test.

## Change variables before deleting mass

First suppose $w_x<1$ everywhere. Drop zeros. Put $a_x=w_x/(1-w_x)$ and let $A_s(a)$ have zero diagonal and entries $\sqrt{a_xa_y}s^{d(x,y)}$ at distinct confusable pairs, zero otherwise. With $D=\operatorname{diag}(1-w)$,
$$
 R_s(w)-I=D^{1/2}(A_s(a)-I)D^{1/2}.
$$
Thus $A_1(a)$ has exactly $k(w)$ eigenvalues above one. Decreasing a cannot increase this count: congruence by a positive diagonal contraction changes the subtracted identity into minus a diagonal at least I after pulling back. This argument uses inertia, not monotonicity of individual eigenvalues under entrywise order.

On each connected component decrease a to $a'_x=a_x e^{-t_x}$ with $t_x\ge0$. Set $w'_x=a'_x/(1+a'_x)$. Make no change if the Perron root of $A_s(a)$ is at most one. Otherwise minimize
$$
 \sum_x\int_0^{t_x}\left(w_x-\frac{a_x e^{-z}}{1+a_x e^{-z}}\right)dz
 \quad\text{subject to}\quad \lambda_{\max}(A_s(a'))\le1 .
$$
A minimizer exists by coercivity and feasibility at large common t. The constraint binds by monotonicity of the cost. The unit positive Perron vector q is simple in the sense that its eigenvalue is simple, and differentiating the two half-factors at vertex x gives derivative $-q_x^2$ at the boundary. Increasing all t strictly relaxes every active constraint, so the multiplier rule applies. Some coordinate has $t_x>0$ and hence positive cost derivative, forcing a positive multiplier $\lambda$. At $t_x=0$ the stationarity equation would read $0-\lambda q_x^2-\gamma_x=0$ with $\gamma_x\ge0$, impossible. Hence
$$
 w_x-w'_x=\lambda q_x^2 .
$$
Set $f=\sqrt\lambda q$ in each changed component, zero elsewhere. For $R=A_1(a')$, the soft Perron equation gives precisely the [edge lemma](EDGE_SPLIT.md), including $f^2\le w$. Therefore $\sum(w-w')\le2^{n+o(n)}$. Congruence back gives $R_s(w')\preceq I$.

For unit entries first scale the whole input by $1-7^{-2n}$. This cannot increase the hard count, loses $o(1)$ total mass, and avoids all infinite odds. Testing on $\sqrt{w'}$ gives $\sum w'\le1/m_n(s)$. This establishes the additive bound for arbitrary weights.

**Sharpness.** On one binary clique use weight one everywhere. The hard matrix has just one large eigenvalue. Any retained weights with $R_s(w')\preceq I$ have mass at most $(2/(1+s))^n$, by the constant mode of the positive binary kernel applied to $w'$. The loss has base two. This is also why a direct comparison of the hard and soft eigenvalue counts would fail.

## What happens to an optimizer

Suppose $(K_sw)_x=1$ whenever $w_x>0$. A unit coordinate can have no other positive neighbor and contributes nothing to the following argument. Remove these vertices and all zero weights. For $R=A_1(a)$ and $f_x=\sqrt{w_x(1-w_x)}$, the flow on distinct conflicts is exactly $w_xw_y s^{d(x,y)}$ with first marginal $f_x^2$. Hence
$$
 D_*:=\sum w_x(1-w_x)\le2^{n+o(n)}.
$$
Weights at most $1/2$ carry total mass at most $2D_*$. On vertices of weight strictly above $1/2$ take a maximal induced matching in the conflict graph. Each pair gives a hard block with eigenvalue the sum of its weights, strictly above one. Different matching edges have zero cross terms, so there are at most $k(w)$ edges. Delete their closed neighborhoods. Each is contained in a product of consecutive triples and hence costs at most $2^{n+o(n)}$ by the four-letter bound. The uncovered vertices are independent, so
$$
 \sum w_x\le A_n+2^{n+o(n)} .
$$
This is a necessary condition only. The [pentagon example](../G173.md) illustrates the distinction between exponentially many exceptions and a rate loss.

A global minimizer p of $p^t K_s p=m_n(s)$ satisfies the support equations for $w=p/m_n(s)$ by first-order optimality. Thus if $1/m_n(s)-A_n$ has liminf nth root above two, **all** such global minimizers eventually have exponentially many hard exceptions. Otherwise a subsequence with subexponential exceptions contradicts the bound. The entropy excess $H(p)+\log m_n(s)=\sum p_x\log(1/w_x)$ is exponentially small under the exception hypothesis: the light part has exponentially small probability since $A_n\ge3^n$, and on the heavy part $-\log w_x\le2(1-w_x)$. Use the entropy bound on a set of at most $7^n$ points for the light part.

## Allowing a subexponential change of scale

Suppose instead that $k(\gamma_n w)=e^{o(n)}$ or zero for $0<\gamma_n\le1$ with $-\log\gamma_n=o(n)$, keeping $K_sw=1$ on the support. Assume also $M=\sum w\ge3^n$, automatic for a global minimizer. Apply the far argument with $R=R_1(w)$ and $f=\sqrt w$, allowing its diagonal (the far leaves never count it and extra contributions are nonnegative). The distribution $Y_{xy}=w_xw_y(K_s)_{xy}/M$ has marginal $p=w/M$. Four-letter boxes have p-mass exponentially small since the four-letter estimate applies to $\gamma_n w$. Only subexponentially many eigenvalues exceed $1/\gamma_n$. Thus for every fixed $\delta>0$,
$$
 \Pr_Y(d\ge\delta n)\le e^{-\Omega_\delta(n)} .
$$
In particular $a=\mathbb E_Y d/n=o(1)$. Directly computing the conditional entropy gives
$$
 H(Y_2\mid Y_1)=\sum_x p_x\log(1/w_x)+na\log(1/s)
 \le n[h(a)+a\log2].
$$
The inequality records the changed coordinates and their signs. This establishes necessity of vanishing entropy excess **per coordinate** even with rescaling. No converse from small entropy alone follows: [rare far pairs](RARE_SPECTRUM.md) may still dominate the hard operator. The heptagon proof uses the geometry of four consecutive symbols and the rate gap over two. No universal improvement on W32.3, the pentagon or Haemers is asserted.
