# A cross of five subspaces and a characteristic-two cancellation

[G90](../G90.md) uses one free heptagon coordinate above an edge cube. Here we compare the two possible free coordinates on a square. We need no translation invariance, positivity, or inner product.

Let $G=C_7$, $B_n=\overline{G^n}$, with complement after the strong power. For fractional Haemers $h$ we obtain
$$
 h(B_n)\ge 2^{n-2}
 \begin{cases}
 245/52 & \operatorname{char}=2,\\
 14/3+1/489 & \operatorname{char}\ne2,3,\\
 14/3 & \operatorname{char}=3
 \end{cases}
 \qquad(n\ge2).
$$
The last line retains the old estimate. The second gives a direct argument in characteristic seven for the improvement sought in [Step 21](../../../06_socratic_steps/socratic_step21_breakthrough/char7_d1/ROUND5_NOTE.md). At length three $28/3+2/489>6853/734$ still falls short of $(7/T)^3$, whereas $245/26>(7/T)^3$ in characteristic two. The extension uses the induced independent blowup obtained by restricting the other positions to a binary edge cube. For scalar fits at length three or four the rounded conclusions remain ten and nineteen. [Circulant](CIRCULANT.md) uses additional structure at four.

## Tube estimate

Factor a block fit of $B_2$ through dimension $r$ with blocks of size $d$. If the factors at a vertex are $A_x,B_x'$ with $A_x B_x'=I_d$, set $P_x=B_x'A_x$. These idempotents have rank $d$ and $P_x P_y=P_y P_x=0$ for strong edges of $G^2$. Take a direct sum over automorphisms of the square and transposes of the idempotent system. Retain the letters $r,d$ for the scaled dimensions. This preserves their ratio and makes all dimensions used below invariant under translations, axis exchange and duality.

Fix $j$. The seven idempotents $Q_i=P_{i,j}+P_{i,j+1}$ have rank $2d$ and adjacent ones annihilate each other. Write $U_i$ for their images. Since $U_i+U_{i+2}$ lies in $\ker Q_{i+1}$,
$$
 x=\dim(U_i\cap U_{i+2})\ge6d-r,\qquad
 w=\dim W_i\ge2x-2d,\quad W_i=U_i\cap U_{i+2}\cap U_{i+4}.
$$
Each $W_i$ has a different joint eigenvalue pattern, with ones on the triple and zeros elsewhere by adjacency. They sum directly since the product of the three corresponding idempotents fixes that space and kills all others. Thus $r\ge7w\ge7(10d-2r)$, giving $\delta=r-14d/3\ge0$. For $S_j=\sum_i P_{i,j}$ the defect
$$
 D_j=S_j+S_{j+1}-3I
$$
annihilates all $W_i$, so its rank is at most $r-7w\le15\delta$.

The alternating sum $\sum_{k=0}^6(-1)^k D_{j+k}=2S_j-3I$ has rank at most $105\delta$. In characteristic two it equals the identity, proving $r/d\ge245/52$.

## The cross

In any characteristic other than three put $V_i=\operatorname{im}P_{i,j}\cap\operatorname{im}P_{i+2,j}$ of dimension $b$. Independent review sharpened the rank estimate on this space. For each of the two tubes containing row $j$, $V_i$ lies inside that tube's $U_i\cap U_{i+2}$. The tube defect kills $W_i\oplus W_{i-2}$ there, so its rank on $V_i$ is at most
$$
 x-2w\le4d-3x\le3\delta .
$$
Hence $2S_j-3I$ has rank at most $(2\cdot3+5\cdot15)\delta=81\delta$ on $V_i$. But there it acts as
$$
 I+2(P_{i+4,j}+P_{i+5,j}),
$$
because the two defining idempotents act as identity and their neighbors vanish. The sum in parentheses is idempotent, so this operator is invertible on the ambient space when three is nonzero. Thus $b\le81\delta$.

Take three consecutive horizontal positions. The sum of their images has dimension $3d-b$ since the middle idempotent fixes its own image and kills the other two. The dual images at the two vertical neighbors of the center have span of dimension $2d-b$ by symmetry. They annihilate all three horizontal images. Thus
$$
 r\ge5d-2b\ge5d-162\delta,\qquad \delta\ge d/489 .
$$

An attempted shortcut claimed the images of consecutive $V_i$ under $2S_j-3I$ were disjoint. The argument dropped a product of idempotents two positions apart, for which no zero is available. The proof above uses only one $V_i$ at a time. It also avoids extending the characteristic-three inversion. The pentagon has no seven-position tube here, and its square remains compatible with the ordinary and keyed controls. This is a lower bound on complementary rank, with no assumed spectral price on the complement or theta equality on Haemers graphs. Its root tends to two, so it gives no strict asymptotic gap.
