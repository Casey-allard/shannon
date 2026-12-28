# G14 review · independent parity example and the two sources of threes

Gemini Neon High via agy answered the [blind question](G14.md) from 1ef2dcd1c with the same parity construction as [PARITY](PARITY.md), reversing the order of the two blocks. It chose four header bits per tail letter. Here are the parts checked and retained, with a shorter asymptotic proof. In this note $z=0$.

## Locating the excess

Use the stationary Perron law. Put $b_j=B_{0j}$, $\eta=1-b_0^n/\lambda$ and let $m_1$ be the expected count of ones. If $p_i(s|x)$ denotes the conditional probability of signed displacement $s$, then
$$
 \sum_x f_x^2 p_i(s|x)^2\le b_{|s|}^2/\lambda^2 .
$$
Indeed the tail vectors from each slice of fixed letter are orthonormal in the $P$ Gram. The cross block between two slices using $B$ on the tails has norm at most one by PSD comparison and Cauchy–Schwarz. Apply it to the restriction of $f$ in the destination slice, multiply by $b_{|s|}/\lambda$ and sum squares over the starting letters. Zero Perron starts contribute zero.

The opposite twos give at most $2nb_2^2/\lambda^2$ mutual threes in expectation. The other possibility is a two and an oppositely oriented one. Each signed one probability is at most $\eta$, the probability of any move at that start. Cauchy–Schwarz over starts, signs and axes now gives
$$
 N\le 2nb_2^2/\lambda^2+(2 b_2/\lambda)\sqrt{2n\eta m_1}.
$$
Thus for $\lambda$ bounded below, only the cross term can violate the proposed order. Use $\eta\le1-b_0^n\le\mu np$ directly. The auxiliary comparison in the response replacing $\eta$ by the minimum of one and its negative-log complement, then bounding that minimum by $\mu np$, does not follow from the Bernoulli inequality used there. The direct inequality suffices.

## Checking the fixed ratio

Write $l$ for the tail length, $m=4l$, $n=5l$, $l\to\infty$, $np\to0$. Use the reduced matrix $M$ and $Y_0,H,s$ of PARITY. With $\xi=b_2/b_0$,
$$
 (M-b_0^n I)/(b_0^n\xi)=\sum_{j=1}^l H_j+mY_0^{\otimes l}+O(n^2p)
$$
in operator norm. This follows by expanding the two binomials and the within-parity tensor to first order, with degree at least two bounded by $O((np)^2)$ before division. In the odd term $b_0^{-l}Y^{\otimes l}=Y_0^{\otimes l}+O(lp)$ by telescoping.

On $s^{\otimes l}$ the leading Rayleigh quotient is at least $m$. On the orthogonal complement it is at most $m/2+\sqrt2 l$. Indeed the two nontop eigenvalues of $Y_0$ are in $(0.24,0.26)$ and $(-0.706,-0.688)$ by the cubic of $Y_0/u$, so every positive nontop tensor eigenvalue is below $1/2$. The cross block has norm at most $\sqrt{2l}$ since the perpendicular parts of $H_j s^{\otimes l}$ are mutually orthogonal. The gap $(2-\sqrt2)l$ dominates this and the remainder. Thus the top unit positive vector converges in norm to $s^{\otimes l}$.

The leading quotient is at most $m+\sqrt2 l$, and $\mu>\sqrt2 t$. Hence $-\log\lambda\asymp np$. To count ones, use the odd term and mark one tail factor, retaining only its gap-one entries. Each such tensor has expectation $1+o(1)$ on the top vector by telescoping, and the odd coefficient is $(1+o(1))mpt$. Thus $m_1\sim(4t/25)n^2p$. The physical path calculation of PARITY gives $N\asymp n^2p^2$. For $p=n^{-3}$ even $m_1\to0$. The size $3^l2^{4l}$ is far below the required rate for the capacity question. The [conditional constructions](MIXTURE.md) address that distinction.
