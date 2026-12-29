# A one-letter optimization converging to capacity

[Diagonal profiles](DIAGONAL.md) leave open whether the worst guaranteed one-letter increment converges to capacity as input length grows. Allow an inactive symbol separated from all ordinary symbols. This mixes neighboring lengths and gives convergence with one extra ordinary letter. The common auxiliary graph across lengths is essential.

For any nonempty finite graph $G$, write $c=\Theta(G)$ and $B=K_1\sqcup G$. Put
$$
 R_n=\inf_{W\ne\varnothing}\frac{\alpha(G B^n W)}{\alpha(B^n W)}.
$$
These are finite computable [reciprocal relative fractional independence numbers](https://www.sciencedirect.com/science/article/pii/S0012365X26003596). We prove $R_n\nearrow c$.

### Proof

Monotonicity follows by restricting the auxiliary graphs to multiples of $B$. Iteration with $W=G^i$ gives $R_n^t\alpha(B^n)\le\alpha(G^t B^n)\le |B|^n c^t$, so $R_n\le c$.

Fix $W$ and let $A_N=\alpha(B^N W)$. Give $i\in[0,N]$ probability $\binom Ni\alpha(G^i W)/A_N$ by expanding the disjoint union. For falling factorials and $1\le k\le N$,
$$
 \mathbb E\frac{(N-i)_k}{(N)_k}=\frac{A_{N-k}}{A_N}\le\frac{1}{\alpha(B^k)}.
$$
The left side is at least $\mathbb E[(N-i-k+1)_+^k/N^k]$. Apply Jensen and use $\mathbb E[(N-i)/N]=A_{N-1}/A_N$. Since $A_N=A_{N-1}+\alpha(G B^{N-1}W)$, taking the worst $W$ gives
$$
 \frac1{1+R_{N-1}}\le\alpha(B^k)^{-1/k}+\frac{k-1}{N}.
$$
First let $N$ and then $k$ tend to infinity. Here $\Theta(B)=1+c$ by spectrum additivity and the minimum formula, or by binomial expansion. This proves convergence. There is no effective upper error estimate in this argument.

### A finite optimization and an ordinary code

Write $Y=B^n$, $D=GY$. For each independent set $I$ of $D\overline Y$ let $v_I(y)$ count its pairs with second label $y$. Then
$$
 R_n=\max_\mu\min_y \mathbb E_{I\sim\mu}v_I(y)
 =\min_p\max_I p\cdot v_I
$$
over probability laws. Indeed join a code in $YW$ to a random $I$ on equal labels. As in [Transfer](TRANSFER.md), the result is independent in $DW$, and its expected size is at least the minimum expected multiplicity times the original size. For the converse choose rational positive $p$ proportional to positive integers $h_y$. Take $W$ to be $\overline Y$ with each vertex replaced by $h_y$ independent clones. The diagonal gives $\alpha(YW)\ge\sum h_y$. Also $\alpha(DW)=\max_I\sum h_y v_I(y)$. Replicate each fiber on all clones for one direction. For the other select the largest fiber among the clones of each label, since cross-label conflicts do not depend on the clone. Approximate arbitrary laws by continuity and use finite minimax. The optimization is rational. By averaging over automorphisms, the minimizing law can be taken constant on each active length for the heptagon, leaving only $n+1$ masses.

One can iterate the join using a maximizing law and keeping a realization attaining at least the mean. After $t$ steps restrict to a most frequent auxiliary label to get at least $R_n^t/|Y|$ ordinary words of length $t$, starting from one pair with a trivial external graph. The input length $n$ is fixed during this construction.

### Mixed lengths with one common price

For the heptagon, consider finite sets of occurrences with output length $j$ and variable input lengths $i$. At each length require independence in $G^j\overline{G^i}$ as in Diagonal. Across different lengths require separated outputs. Let $M_i$ be counts. Then
$$
 \sum_i M_i(r/7)^i\le r^j
$$
for all these sets exactly when $c\le r\le7/2$, for positive $r$.

Indeed join the length classes separately to codes in $G^i W$ by uniform translation and combine the results. Thus for **the same** $W$,
$$
 \sum_i (M_i/7^i)\alpha(G^i W)\le\alpha(G^j W).
$$
The reviewer supplied the following way to evaluate this at every interior $r$. Take $W_n$ to be a disjoint union of $G^k\overline{G^n}$ for $0\le k\le2n$ with multiplicities proportional to $r^{-k}$ (first use rational $r$). Then
$$
 \alpha(G^i W_n)/\alpha(W_n)\to r^i
$$
simultaneously at each fixed $i$. In the denominator sum, relative to the $k=n$ term, the terms below $n$ are exactly $(2r/7)^{n-k}$ and those above are at most $(c/r)^{k-n}$ by Diagonal. Shifting the range by $i$ loses and gains only vanishing tails and contributes the factor $r^i$. Take limits and use continuity for the endpoints. Necessity follows from ordinary codes and the binary input edge over a single empty output.

### What reversing the optimization costs

The supremum over $W$ instead of the infimum is exactly $7/2$ at every $n$ for $G=C_7$. Take $W=\overline{G^{n+1}}$ and expand both sums. Every term has the same ratio $7/2$ by the surplus-input formula in Diagonal.

In fact the reviewer showed this for **every** fixed nonempty graph $Y$ replacing $B^n$. Fractional clique cover of $G$ gives the upper bound. Take nonnegative integer weights on $Y$ obtained by scaling a rational optimum of the dual fractional clique cover program. Replacing each vertex by a clique of its weight (omitting zeros) gives $Y'$ with $|Y'|/\omega(Y')=\bar\chi_f(Y)$. For $W=\overline{GY'}$ the diagonal, collapsing the clones in the first factor, gives $\alpha(GYW)\ge7|Y'|$. But $\alpha(YW)\le\bar\chi_f(Y)\alpha(W)=2|Y'|$.

### Simultaneous approximation

Every [selected point](TRANSFER.md) is a pointwise limit of $\alpha(XW)/\alpha(W)$ with the same auxiliary sequence for all finite $X$. The reviewer supplied this separation proof. On any finite list, failure to lie in the closed convex hull would give a strict rational separating inequality (the ratios are bounded by $|X|$). Split it into disjoint unions with integer coefficients, using the unit graph for constants. This gives $\alpha(UW)\le\alpha(VW)$ for all $W$ but $f(U)>f(V)$. Iterate substitution on powers with arbitrary external factors to obtain $\Theta(UW)\le\Theta(VW)$ for all $W$. Taking suprema after division by $f(W)$ contradicts the selection identity in Transfer. Finite convex mixtures of ratios are approximated by disjoint unions of the auxiliary graphs with multiplicities proportional to mixture weights divided by their independence numbers. Diagonalize over the enumeration.

### The first step genuinely mixes lengths

For $G=C_7$ we obtain **$R_1=28/9$**. In the infimum take $W=\overline G$. The denominator is $2+7$ and the numerator is $7+21$ by the [square certificate](../G82.md#a-finite-test-of-removing-one-copy).

In the finite maximization the output graph has components $G$ and $G^2$. Use the diagonal with the seven active input labels on $G$. On the square choose between two sets.

* With probability $2/9$ take outputs $(i,j)$ labeled $i$ for $j=0,2,4$ and $i$ arbitrary.
* With probability $7/9$ use four inactive labels over $(0,3),(1,1),(2,4),(3,2)$ and thirteen active occurrences. In order of labels $0$ through $6$ their output sets are
$$
 \{40,60\},\{30,51\},\{26,52\},\{16,53\},\{05,44\},\{45,65\},\{56\},
$$
where each two-digit string gives the two coordinates. Rotate all active labels uniformly.

The [checker](../checks/binomial.py) verifies separation and counts. The inactive mean is $4\cdot7/9$. Each active mean is $1+(2\cdot21+7\cdot13)/63$. Both equal $28/9$.

If each component may use only a single length in each realization, the optimum drops to $40/13$. Price the inactive input at $21/10$ and each active one at one before normalization. The two component values are at most $\max(3\cdot21/10,7)$ and $\max(10\cdot21/10,21)$, giving $28/(7+21/10)=40/13$. Attain this using the small diagonal and assigning the square to a ten-word ordinary code with inactive label with probability $4/13$, otherwise using the 21 active occurrences. This separates the two models at the first step. It does not prove that the loss remains positive in the limit.
