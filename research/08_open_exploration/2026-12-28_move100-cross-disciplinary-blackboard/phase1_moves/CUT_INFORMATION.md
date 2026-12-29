# How much information must cross a time cut?

[Soft cuts](SOFT_CUTS.md) used finite nonnegative rank to get a finite list of continuations. Small mutual information alone gives no such list. [Random cuts](RANDOM_CUT.md) concerns typical coordinate subsets. Here the order is chosen by the encoder and the number of hidden states can grow arbitrarily. The price below is a finite-dimensional question about the [physical theta face](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md). We prove the reduction, **not** divergence of the price.

Write $G_k=C_7^{\boxtimes k}$, $A_k=\alpha(G_k)$, $T=\vartheta(C_7)$. For a law $p$ on $G_k$ let
$$
 L(p)=\min_{b\in\mathrm{STAB}(G_k)}\mathbb E_p[-\log b_X],
 \qquad l_k=\min_{p\in\mathcal P_k} L(p).
$$
Here $b$ is the inclusion vector of a random independent set and $\mathcal P_k$ consists of diagonals of optimal trace-one theta matrices. Ignore zero-mass coordinates. Thus $L$ is graph entropy. It is continuous by compactness and approximation of $b$ by positive vectors via mixing with uniform singletons. We have
$$
 l_1=\log(7/3),\qquad
 k\log T-\log A_k\le l_k\le k\log7-\log A_k,
 \qquad l_{j+k}\le l_j+l_k.
$$
Indeed the single-letter face is uniform. At any optimum $X$ with diagonal $p$, projection onto the direction of the sum of its Gram vectors gives $X\mathbf1=T^k p$ (see below), hence $p_i\le T^{-k}$. Relative entropy gives $L(p)\ge H(p)-\log A_k$. Uniform translates of a largest code yield the upper estimate, and both feasible objects tensor.

**Time-cut test.** Put $J_i=I(X_{1:i};X_{i+1:n})$ in any order. Suppose a law on words satisfies
$$
 G=n\log T-H(X)+g_C(X)=o(n)
$$
in the notation of [Soft cuts](SOFT_CUTS.md). This includes uniform theta-rate codes, near-minimal collision $T^n E_C=e^{o(n)}$ and $g_C-g_Q=o(n)$. Then for every fixed $k$ and $\eta>0$,
$$
 J_i+J_{i+k}\ge l_k-\eta
$$
except at $o(n)$ starting points. In particular **if $J_i\le K$ at a positive density of cuts along a subsequence then $\sup_k l_k<\infty$**. Therefore even unbounded sublinear growth of the price would rule out bounded information at positive density. Conversely bounded prices would prove $\Theta=T$ by the displayed lower estimate. Divergence alone would not prove strictness.

## Two local charges paid out of the same deficit

Use the [overlap body](SWITCH.md#1-a-contractive-matrix-at-each-step) $U_k$ of squared handle overlaps with unit vectors orthogonal on distinct nonedges. Set
$$
 d(p)=\sup_{a\in U_k}\mathbb E_p\log(T^k a_X).
$$
The constant $T^{-k}$ is feasible, so $d\ge0$. The function is lower semicontinuous using only positive $a$ by mixing. It vanishes precisely on $\mathcal P_k$. Indeed by taking the directional derivative from the constant toward any $a$, vanishing means $p\cdot a\le T^{-k}$ for all $a$, with sufficiency by Jensen.

Here are details of that duality. The maximum of $p\cdot a$ is the maximum of $\sqrt p^\top Z\sqrt p$ on trace-one PSD matrices zero on distinct nonedges. For fixed unit representatives maximize over the handle, or equivalently over unit coefficients in the sum of representatives weighted by $\sqrt p$ (equal squared operator norms). Absorb coefficients into the Gram vectors of $Z$. By strict feasibility $Z=I/7^k$, SDP duality at the stated bound gives $D\succeq\sqrt p\sqrt p^\top$ with diagonal $T^{-k}$ and zeros on edges, since only nonedges have free dual entries. Then $X=T^k\operatorname{diag}(\sqrt p)D\operatorname{diag}(\sqrt p)$ has trace one, diagonal $p$ and objective at least $T^k$, hence is optimal. Conversely for optimal $X$ rescale individual Gram vectors: the quotient $s^\top Xs/\sum p_i s_i^2$ is maximized at $\mathbf1$, hence $X\mathbf1=T^k p$. Thus $X\succeq T^k pp^\top$ by Gram projection. Undo the diagonal scaling on the support and use $T^{-k}I$ on its complement to obtain the dual witness.

For **any** partition into blocks $B$,
$$
 \sum_B d(p_B)\le G,\qquad
 \sum_B [L(p_B)-I(B;B^c)]_+\le g_C(X).
 \tag{1}
$$
For the first take products of overlap vectors. For any random independent set with inclusion vector $b$, Bessel gives $\sum_x b_x\prod_B a_{x_B}\le1$. Relative entropy yields $H(X)+\sum_B\mathbb E\log a_{X_B}\le L(p)$ using an optimal $b$.

To see $L(p)\le g_C(p)$ on any finite graph, the maximizing self-coupling for the closed adjacency has entries $r_x r_y$ on allowed pairs in the support. Indeed a strictly positive feasible table there exists by taking tiny symmetric edge weights and filling the diagonal. Entropy maximization is interior, and row and column multipliers give product form, symmetric by uniqueness (use the geometric mean of the two factors). Then $p_x=r_x(Cr)_x$ and $g_C=\sum p_x\log((Cr)_x/r_x)$. The [exponential clocks](REDRAW.md) of rates $r_x$ select strict neighborhood minima with inclusion $r_x/(Cr)_x$. This proves the first bound in (1).

For the second, mix optimal inclusion vectors for conditional laws over the exterior. For each letter string $x$ of the block, Jensen with the posterior exterior weights instead of the prior incurs at most their relative entropy, giving $L(p_B)\le I(B;B^c)+\mathbb E L(p_{B|B^c})$. Apply the clock inequality and the conditional sweep in Soft cuts.

## From intervals to all lengths

By Soft cuts $g_C=o(n)$. Partition into length-$k$ intervals at each of the $k$ offsets, including the remaining sites as a separate block. By compactness, $d(p)$ sufficiently small implies $L(p)\ge l_k-\eta/2$. Thus (1) gives the time-cut test since $I(B;B^c)\le J_i+J_{i+k}$ by the chain rule.

Let $S_n$ mark the cuts with $J_i\le K$. Pass to a subsequence with density tending to $\delta>0$ and all fixed shift intersection densities converging. Let $D$ consist of integer shifts with positive limiting intersection density. For $k>0$ in $D$, the test gives $l_k\le2K$. Choose a maximal finite collection $F$ of shifts with pairwise differences outside $D$. Such a collection is obtained greedily since the corresponding translates of $S_n$ have asymptotically disjoint densities and $|F|\le1/\delta$. Translate $F$ so its minimum is zero. Maximality gives $\mathbb Z=F+D$. Thus for $k>\max F$, $l_k\le 2K+\max_{j\in F}l_j$ by subadditivity with $l_0=0$. This proves the assertion.

On the pentagon $l_2=0$ by the diagonal and $l_4=0$ also via the keyed code. On Haemers' graph the same lower estimate gives at least $k\log(9/7)$ by the separate rank bound. No multiplicative invariant with a new W32.3 value is inferred. The new question is whether the physical face admits a bounded graph entropy sequence at **all** lengths. Uniform local projections alone cannot answer it.

## Unconditional consequences for a hypothetical theta-rate sequence

In every order the mean internal cut information is at least $\tfrac12\log(7/3)-o(1)$ nats by summing the singleton test. More generally, no positive density of cuts can have $J_i=o(1)$ uniformly there. Indeed some fixed positive separation then occurs at positive density by counting consecutive marks of bounded gap. At every fixed $k>0$, $A_k<T^k$ since the larger-modulus conjugate in [SWITCH](SWITCH.md) excludes integral powers. Hence $l_k>0$. This part would fail on the pentagon at even separations.

For a finite version, replacing $l_k$ by $k\log T-\log A_k$ costs at most $G+g_C$ in total positive shortfall over disjoint intervals. Indeed the simplex lies in $U_k$, giving $d(p)\ge k\log T-H(p)$. Combine with (1). This weakening loses exactly the distinction between an arbitrary optimal code and a physical theta diagonal: the minimum of $d+L$ over all laws is $k\log T-\log A_k$, attained by the uniform law on a largest code by Bessel. Thus a unit linear penalty on departure from the face simply returns the original finite packing problem.
