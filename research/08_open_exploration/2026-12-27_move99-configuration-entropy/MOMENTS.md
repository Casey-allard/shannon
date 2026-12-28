# Exact lower envelope of restricted spectral moments at any attainable rate

The [fixed-support contraction question](FIBERSTEP.md) asks about worst cases. We can solve the opposite optimization at the exponential scale for **all real powers $p\ge1$**, on actual codes at any attainable limiting rate. The proof uses independent translations at the nodes of the [feedback construction](../2026-12-27_move97-localized-extraction/SUBCODES.md). Unlike the [collision-energy formula](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_energy/README.md), the measures are already supported on codes. We measure the full spectrum of the compressed smoothing matrix.

## Statement

Let $K$ be any nonzero real PSD circulant on seven letters with diagonal $a$. For a nonempty code $C$ of length $n$ set $F_C=K^{\otimes n}[C,C]$. Fix $1\le R\le\Theta(C_7)$. Among sequences with $|C|^{1/n}\to R$ the smallest possible limiting value of
$$
 \left(\frac{\operatorname{tr} F_C^p}{|C|}\right)^{1/n}
 \quad\text{is}\quad
 \boxed{\max\left\{a^p,\left(\frac R7\right)^{p-1}\frac{\operatorname{tr}K^p}{7}\right\}},
 \qquad 1\le p<\infty .
$$
For the $n$th root of the operator norm the answer is $\max\{a,R\|K\|/7\}$. One sequence can realize every fixed $p$ simultaneously, including infinity. The assertion holds along growing lengths, with no fixed-size or exact-optimizer assertion. No estimate of the unknown $\Theta$ is assumed beyond attainability.

For the [TILT matrix](TILT.md), $a\simeq0.766$, $\|K\|=w=7/T$. Thus even at the actual capacity rate the minimum norm exponent in root form is exactly $\Theta/T$. Under equality the diagonal term wins at $p=2$ while the translated term wins at $p=3$ by the [rational check](checks/fiberstep.py). This is a restriction on possible contradiction arguments relying on large moments. It does not settle equality.

## Universal lower bounds

Write $M=|C|$, $V=K^{\otimes n}$ and $S=V^{1/2}\operatorname{diag}(\mathbf1_C)V^{1/2}$. Its nonzero spectrum agrees with $F_C$. The mean eigenvalue of $F_C$ is $a^n$. This gives the first term. Uniformly translating the code conjugates $S$ by a permutation. Its mean over translates is $MV/7^n$. Convexity of the $p$th power of the Schatten norm gives the second term directly. Both arguments include the norm case by taking roots in $p$.

## A dimension-free estimate for independent PSD summands

For independent real symmetric PSD matrices $X_i$ with finite support, $S=\sum X_i$, and fixed $p>1$, there is a constant $C_p$ depending only on $p$ with
$$
 \mathbb E\operatorname{tr} S^p\le C_p\left(\operatorname{tr}(\mathbb E S)^p+\sum_i\mathbb E\operatorname{tr} X_i^p\right).
$$
Here are details to make the dependence on dimension explicit. Use the norm $(\mathbb E\operatorname{tr}|Z|^p)^{1/p}$. Subtract an independent copy inside conditional expectation, use Jensen, multiply each symmetric difference by an independent fair sign and split by the triangle inequality. Thus the norm of $S-\mathbb E S$ is at most twice that of $\sum_i\epsilon_i X_i$.

For $1<p\le2$, after conditioning on $X_i$, concavity of $\operatorname{tr} Y^{p/2}$ on PSD matrices bounds the sign moment by $\operatorname{tr}(\sum X_i^2)^{p/2}\le\sum\operatorname{tr}X_i^p$. For the last inequality put $Y=\sum Y_i$, $r=p/2$. Use $\operatorname{tr}Y^r=\sum\operatorname{tr}(Y_i Y^{r-1})$ and the decreasing operator power $r-1\in[-1,0]$, regularizing by a positive scalar identity and passing to the limit. The monotonicity follows by integrating resolvents, since for $0<s<1$, $x^{-s}$ is a positive constant times $\int_0^\infty t^{-s}(x+t)^{-1}dt$.

For $p>2$, replace signs by independent standard Gaussians $g_i$ at cost $(\mathbb E|g_i|)^{-1}$ in norm by conditioning on signs and using Jensen. With $Z=\sum g_iX_i$, $B=\sum X_i^2$, Gaussian integration by parts applied to $h(x)=x|x|^{p-2}$ gives
$$
 \mathbb E_g \operatorname{tr}|Z|^p
 \le 2(p-1)\mathbb E_g\operatorname{tr}(B|Z|^{p-2}).
$$
Indeed in an eigenbasis of $Z$ the derivative of $\operatorname{tr}(X_i h(Z))$ along $X_i$ sums squared entries against the divided differences of $h$. This formula follows first for monomials and then by polynomial approximation of $h$ and its derivative on compact intervals. Each divided difference is at most $(p-1)(|x|^{p-2}+|y|^{p-2})$ by the mean value theorem. Polynomial growth permits integration by parts. Trace Hölder and Jensen now bound the Gaussian moment by $[2(p-1)]^{p/2}\operatorname{tr}B^{p/2}$.

To bound this last trace take an eigenbasis of $B$. At each basis vector $v$, interpolate the second moments of the summed scalar spectral measures of $X_i$ against $v$ between orders one and $p$. With $\gamma=(p-2)/(2(p-1))$ this gives
$$
 \langle v,Bv\rangle^{p/2}
 \le \langle v,Sv\rangle^{p\gamma}
 \left(\sum_i\langle v,X_i^pv\rangle\right)^{1-\gamma}.
$$
Sum by Hölder, use $\langle v,Sv\rangle^p\le\langle v,S^pv\rangle$, and take expectation by Hölder again. The result is bounded by $(\mathbb E\operatorname{tr}S^p)^\gamma(\sum_i\mathbb E\operatorname{tr}X_i^p)^{1-\gamma}$. Young's inequality absorbs this term with arbitrarily small coefficient on $\mathbb E\operatorname{tr} S^p$. This gives the stated estimate without a dimension factor.

## Recursion on actual codes

Choose a length-$d$ code $B$ of size $M$ with $M^{1/d}\to R$. Such a choice is possible by thinning maximum codes. Take $m$ levels, each with $M$ children labeled by the words of $B$, translated by one independent uniform group element at each parent. Different paths separate in their first differing block. Thus the leaves give a code of size $M^m$ in length $n=dm$.

Let $V=K^{\otimes d}$, $v_b=V^{1/2}e_b$, and write $S_m$ for the leaf frame operator from the lower-bound proof. Conditional on the root translation we may conjugate it away. We obtain
$$
 S_m=\sum_{b\in B} v_bv_b^\top\otimes S_{m-1,b}
$$
up to conjugation, where the subtree operators are independent. Every leaf is uniform in the ambient group, so unconditionally $\mathbb E S_{m-1}=(M/7^d)^{m-1}V^{\otimes(m-1)}$. Put $H_m=M^{-m}\mathbb E\operatorname{tr} S_m^p$ and $D_p=(M/7^d)^{p-1}\operatorname{tr}(V^p)/7^d$. For $A_p=M^{-1}\operatorname{tr}(\sum_{b\in B}v_bv_b^\top)^p$ the matrix estimate yields
$$
 H_m\le C_p\left(A_p D_p^{m-1}+a^{dp} H_{m-1}\right),\qquad H_0=1 .
$$
The first term uses the conditional mean. The second uses $\|v_b\|^2=a^d$. Since $A_p\le\|K\|^{dp}$, iteration bounds $H_m$ by
$$
 (m+1) C_p^m e^{O_{K,p}(d)}\max(D_p,a^{dp})^m
$$
taking $C_p\ge1$. Taking $n$th roots with both $m,d\to\infty$ proves attainability for each fixed finite $p$ by selection. Order one is automatic.

To realize all orders, use Markov and a union bound for any finite list of rational orders, enlarging that list along a diagonal sequence with vanishing root overhead. For the same sequence, monotonicity of the normalized $p$-norm and continuity of the formula squeeze all finite real orders. Finally $\|F_C\|\le(\operatorname{tr} F_C^p)^{1/p}$ costs only $R^{1/p}$ in root form relative to the normalized norm. Send $p$ to infinity.

The translation proof works equally on other transitive alphabets with invariant PSD kernels and their own attainable rates. It does not compare different graph invariants. In particular it imposes no contradiction on pentagon equality, W32.3 or the Haemers graph.
