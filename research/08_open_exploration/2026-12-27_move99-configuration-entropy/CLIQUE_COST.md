# Exact cost of randomized clique choices

The deterministic choices in [ACTIVITY_FLAGS](ACTIVITY_FLAGS.md) pay for all flags. What if we let a label depend stochastically on both the letter and the flag, without transmitting the flag explicitly? This avoids the decoder assumption in B78. There is an exact obstruction on the reference law of [PRODUCT_FLAGS](PRODUCT_FLAGS.md).

Take independent copies of a uniform path letter $A$ with $\Pr(F=1\mid A=a)=\pi_{\min(a,7-a)}$. Here $A,F$ also denote the whole strings. Among all randomized labels $L$ specifying a product of cliques containing the letters, even with arbitrary dependence across sites,
$$
 \min \big[I(A;L\mid F)+I(F;L\mid A)\big]
 =\mathbb E\sum_i\log T_{F_i},\qquad T_1=T,\quad T_0=s.
 \tag{1}
$$
This is exactly the available charge for the terminal coordinates. It is an obstruction to inferring a saving from this ideal law alone. The law of actual signed letters need not be this product.

## Edge coordinates

Use a nonnegative bidiagonal Cholesky factor of the six-letter Gram, with rows $v_a$ and columns the five edges. All leading minors of sizes one through five are positive by the path eigenvalues. The last pivot vanishes because the Gram has rank five. Hence the positive entries of each row are exactly the edges incident to that letter. Both handles $h_f$ are strictly positive by their positive expansions on the supported classes in PRODUCT_FLAGS. Every edge meets the interior. Set
$$
 M(l\mid a,f)=\frac{v_a(l)h_f(l)}{\langle v_a,h_f\rangle}.
$$
This is a probability law on incident edges, including at an inactive endpoint. For supported reference pairs the denominator is $1/\sqrt{T_f}$.

Under the reference law the conditional edge distributions given $a$ and given $f$ respectively are $v_a^2$ and $h_f^2$ (entrywise). The latter follows from the conditional letter mean in PRODUCT_FLAGS. For the former, the mean of $\sqrt{T_f}h_f$ given $a$ is $\sqrt T h-R_{a0}v_0$. By [ALLOCATION](ALLOCATION.md) this equals $v_a$ plus a combination of separated path letters, which vanish on incident edges.

## The information identity

Let $Q$ be any conditional distribution of the edge string given both inputs, with incident support. Use products of the displayed kernels for strings. Denote by $D_{AF},D_A,D_F$ the mean conditional divergences of the induced label laws from $M,v_A^2,h_F^2$ given the subscripts. Expanding logarithms gives
$$
 I(A;L\mid F)+I(F;L\mid A)
 =-2\mathbb E\sum_i\log\langle v_{A_i},h_{F_i}\rangle+2D_{AF}-D_A-D_F.
 \tag{2}
$$
The identity holds for any input law. For the reference product, both $D_A,D_F\le D_{AF}$ by data processing using the induced comparison marginals just proved. Taking $Q=M$ makes all three vanish. Every decorated or smaller clique can be enlarged deterministically to an edge, decreasing both informations. This proves (1). The data processing comparison need not hold for arbitrary input laws.

For actual inputs taking $Q=M$ still makes $D_{AF}=0$, so the charge is **at most** the overlap cost with an exact rebate of $D_A+D_F$. [The exponent question](EXPONENT.md) exploits this direction. [A physical construction](PARITY_FLAGS.md) approximates the reference experiment with a large size deficit.
