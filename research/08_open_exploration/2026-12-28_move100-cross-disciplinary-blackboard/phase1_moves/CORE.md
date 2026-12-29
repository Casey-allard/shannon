# B137 · Randomness on only a fraction of the rows

[Principal partition](LOOPS.md) · [All-row perturbation](NOISE.md) · [Frequency overlaps](FOLD.md) · [One-site checks](../checks/loop_mass.py)

**Theorem.** Take any prescribed linear heptagon encoder on $m$ quotient boards with $k=\rho m+o(m)$ outputs. Designate any $r\ge\kappa m$ rows in advance, for any fixed $\kappa>0$. On just these rows add independent uniform coefficient pairs with probability $\beta$ per board and row, adding zero otherwise. Write $s=\beta m$ and assume $s/\log m\to\infty$. With probability tending to one,
$$
 \alpha/49^m\le e^{-\Omega_\kappa(s)} .
$$
The estimate is uniform in the prescribed encoder. One can leave all pair rows, the internal network and one entire triple pool of [B131](POOLS.md) intact, randomizing only the other triple pool. Fixed positive noise density excludes sublinear repair. The unperturbed network and unrestricted capacity remain open.

B134 needed randomness in every row. B135 rules out simply counting separate labels for untouched outputs. Here we sum all their coincident labels **before** taking powers. The resulting kernel can be highly correlated. We let the moment order depend on the fraction of random rows.

## The deterministic kernel

Use B133 notation. Let $H_0$ consist of the untouched rows and $H$ the remaining rows after perturbation. Set
$$
 F_0(d)=K^{\otimes m}(d)L^{\otimes(k-r)}(H_0d),\quad
 F=T^r F_0/\sum F_0,\quad U=\widehat F/T^r,\quad N=49^m .
$$
Products and linear pullbacks preserve Fourier nonnegativity. Keeping the zero output frequency gives $\sum F_0\ge A^m T^{-(k-r)}=T^r e^{o(m)}$. Thus $0\le U\le1$, $U(0)=1$ and
$$
 0\le F(d)\le e^{o(m)}(.73)^{\mathrm{wt}(d)}
$$
by the board bound in the checker. Put $W=\widehat L/B$. For real $v\ge2$ use
$$
 Y_v=(\sum U^v)(\sum W^v)^r,\quad R_v=Y_v/N,\quad
 D_v=(\sum F^v)(\sum L^v/7)^r .
$$
Parseval gives $R_2=D_2\le e^{o(m)}(\sum L^2/B)^r$ by $\sum F^2\le e^{o(m)} T^r$. The base is strictly below one since $0<L(1)<1$. Fix $a>0$ so that $D_2\le e^{-am}$ eventually. Both $Y_v$ and $\sum U^v$ are log convex, between 1 and $N$ and nonincreasing.

Choose $\delta>0$ small enough that the ball of board weight below $\delta m$ has size $\le e^{0.9\kappa m\log(T)}$ by the binomial bound. Let $F'$ vanish there and equal $F$ elsewhere. For some $d_*>0$,
$$
 D'_v=(\sum (F')^v)(\sum L^v/7)^r\le e^{-am-d_*(v-2)m}.
$$
Let $G$ be the transform of $F'(d)L^{\otimes r}(Hd)$. Its mean is zero and the physical support consists entirely of nonzero conflicts.

## Choosing a fixed even order

Write $n_0=\log49$. For $2\le v\le q$ interpolation between 2 and $q$ gives
$$
 Y_v/Y_q\le \exp[n_0m(q-v)/(q-2)] . \tag{1}
$$
For sufficiently large fixed even $q$,
$$
 D_2(Y_{q-1}/Y_q)^2,\qquad Y_{q/2}^2/(N Y_q)
 \ \le\ e^{-am/2}. \tag{2}
$$
For the second inequality interpolate to obtain $Y_{q/2}^2/Y_q\le Y_2(Y_2/Y_q)^{2/(q-2)}$. The input-only version also holds since $\sum U^2\le Y_2$.

In a proper span of the zero-sum hyperplane with all projections nonzero, use B133's principal partition. On a piece of size $l$ and rank $h$ take $(D'_{l/h})^h$ if $h\le l/2$, and $(R_{l/(l-h)})^{l-h}$ otherwise. For some fixed $b_*>0$ the product over the pieces is at most
$$
 e^{-b_*m} R_q. \tag{3}
$$
Indeed decrease $d_*$ if necessary so $2d_*<a$. Let $p$ be the sum of the primal factor orders, with repetitions, and $j$ the number of dual factors. The orders sum to $q$. The primal product is at most $e^{-d_*pm}$. If $j=0$, choose $qd_*>n_0$ and use $R_q\ge1/N$. Otherwise log convexity bounds the dual product by
$$
 R_2^{j-1} R_{q-p-2(j-1)} .
$$
Comparing the last factor with $R_q$ by (1) gives a total ratio at most
$$
 \exp\left(m[-d_* p-a(j-1)+n_0(p+2(j-1))/(q-2)]\right).
$$
Take $n_0/(q-2)<\min(d_*,a/4,\kappa\log(T)/10)$. This also suffices for (2). Either $p\ge2$ or $j\ge2$, since a single dual factor alone means rank $q-1$. This proves (3).

For one triple pool, the [interval checker](../checks/loop_mass.py) verifies $\kappa=1/3$, $a=.08$, $\delta=.045$, $d_*=.014$, $q=284$ suffice. This order is an existence certificate, with no optimality claim.

## The centered moment

Let $\epsilon$ denote errors bounded by $e^{-\Omega(s)}$, allowing changes of constants. We prove
$$
 \mathbb E\sum G^q\le (1+O(\epsilon))Y_q .
$$
For a loop $\sum d_i=0$ let $V$ be orthogonal to the span of coefficient vectors giving combinations of board weight below $\tau m$, where $q\tau<\delta$. As in B134 each noisy row's output law differs entrywise by at most $e^{-\tau s}$ from a mixture of uniform laws on cosets of $V$, by Fourier inversion. Averaging the product of $L$ on any such coset costs at most its zero-coset average $B_V$ by Fourier nonnegativity. Since $B_V\ge7^{-q}$, over all rows this gives $(1+O(\epsilon))B_V^r$.

Fix a basis of short relations and their short right sides. The input variables now lie in an affine copy of $V$ in each of the $2m$ scalar columns. A zero coordinate projection would force a word supported on at most $q\tau m$ boards, excluded by the cut. The full span $V=\mathbf1^\perp$ requires no choices of right sides, since the sum is exactly zero. Relax the input weights to $F$ to get the full term $Y_q$ by inversion, including the factor $N$ from the moment identity.

For proper spans (3) holds on each such affine fiber. Project the first principal piece and bound the remainder uniformly on its translated kernel, iterating as in B133. On a primal piece apply weighted Hölder over bases directly to $F'$ on the affine projection. Each basis freely parametrizes whole board strings, so its sum factors even with the cut. Use the same bases with normalized counting for the output average. On a dual piece first enlarge to $F$, then drop the phases of the affine translation in Fourier inversion. Complementary bases on the dual give the stated $R$ bound, since $T^r(B/7)^r=1$. These choices do not require $F'$ to have nonnegative transform. There are boundedly many coefficient bases and at most $(\sum_{i\le\tau m}\binom mi48^i)^q$ right sides. Choose $\tau$ sufficiently small to absorb this in (3). This proves the moment estimate.

## Overlaps after folding

For $z=(x,j)$ put $p_z=U(x)W^{\otimes r}(j)$, $\pi z=x+H^\top j$ and
$$
 b_\xi=\sum_{\pi z=\xi}p_z^{q-1},\quad D=\sum b^{q/(q-1)},\quad X=\sum G b .
$$
We claim $Y_q\le\mathbb E D\le(1+O(\epsilon))Y_q$. The lower bound holds pointwise, and B133 bounds the excess by a sum over distinct coincident labels with weights $(p_zp_{z'})^{q/2}$. For an output difference $h\ne0$ of weight $i$, its contribution relative to $Y_q$ factors into the normalized autocorrelations of $W^{\otimes r}$ raised pointwise to $q/2$ at $h$, and $J=U^{q/2}$ at $-H^\top h$. Normalize each by its own zero-shift value.

The second correlation in expectation is at most
$$
 \sum_d \frac{|\widehat J(d)|^2}{N\sum J^2}(1-\beta)^{i\,\mathrm{wt}(d)} .
$$
Indeed the prescribed shifts contribute phases and the independent perturbations supply the displayed multiplier. On $\mathrm{wt}(d)<\eta m$ bound the numerator by $(\sum J)^2$. Sum the output correlations over all $h$ to get $(\sum W^{q/2})^{2r}/(\sum W^q)^r$. Thus the entire low-weight contribution is at most the ball volume times $Y_{q/2}^2/(N Y_q)$, exponentially small for sufficiently small fixed $\eta>0$ by (2). On the complement use Parseval and bound the output correlation by one. Summing over nonzero differences costs at most
$$
 (1+6e^{-\eta s})^r-1=O(\epsilon).
$$
No independence among the input frequencies is used.

## Pairing and conclusion

Let $S=\widehat{U^{q-1}}$ and $P=\widehat{W^{q-1}}$, both nonnegative by convolution. Then
$$
 X=\sum_d F'(d) S(d)(LP)^{\otimes r}(Hd).
$$
For each retained word the output law is uniform up to relative $O(\epsilon)$ by the weight cut. With exact uniformity and $F$ in place of $F'$, this sum in expectation is $Y_q$ since $\sum FS=T^r\sum U^q$ and $\sum LP/7=T^{-1}\sum W^q$. The discarded fraction is at most
$$
 e^{o(m)} e^{0.9\kappa m\log(T)} T^{-r} Y_{q-1}/Y_q
$$
using $S\le\sum U^{q-1}$ and $\sum W^{q-1}\ge\sum W^q$. It is exponentially small by (1). Hence $\mathbb E X=(1+O(\epsilon))Y_q$.

In $\mathbb E X^2$ pairs with no short nontrivial combination have nearly uniform joint outputs, contributing at most $(1+O(\epsilon))Y_q^2$. Otherwise the second word equals $c$ times the first plus a vector of weight below $\tau m$, $c\ne0$. Two independent short relations are impossible since $2\tau<\delta$. For each fixed $c$ and short vector, Cauchy-Schwarz bounds the input sum by $\sum(F'S)^2$ and the output average on every affine line of slope $c$ by $\sum(LP)^2/7$. The latter positive upper bound absorbs the same additive row errors as before. Bounding $S,P$ by their maxima gives at most $(1+O(\epsilon))D_2Y_{q-1}^2$ in total for this choice. Decrease $\tau$ so (2) absorbs the number of choices.

Young's inequality yields
$$
 \mathbb E\sum G_-^q\le\mathbb E\left[\sum G^q-qX+(q-1)D\right]\le O(\epsilon)Y_q .
$$
By the second moment bound and Markov applied to $D-Y_q$ and the negative moment, with high probability $X\ge Y_q/2$, $D\le2Y_q$ and $\sum G_-^q\le e^{-\Omega(s)}Y_q$. Hölder gives $\sum G_+^q\ge X^q/D^{q-1}\ge2^{1-2q}Y_q$. Apply the [signed norm test](SPECTRAL_MASS.md) with fixed $q$.

**Scope.** This proof needs linear many rows for the strict $D_2$ exponent and independent noise for the loop, overlap and pairing estimates. It neither transfers to a random permutation of sparse sockets nor establishes a strict upper bound on Shannon capacity. The calibration examples for general graph parameters are outside the theorem's hypotheses.
