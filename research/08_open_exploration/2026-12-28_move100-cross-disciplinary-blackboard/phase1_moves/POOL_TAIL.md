# Uniform averages inside the original triple pool

[Wiring and type counts](POOLS.md) · [Cutoff problem](../G64.md#grouping-before-the-cutoff) · [Exact local checks](../checks/pool_tail.py)

B140 controlled the global mean discarded by the cutoff. That allows exceptional cosets to lose their entire mass. We remove this ambiguity on a sequence of the original B131 wirings. All rows retain their prescribed degrees, with no added coefficient noise.

## Statement

Keep one of the global triple pools $H$ separate. Its port is $22$ or $25$, its number of rows is $r=m/3$, and the remaining rows form $H_0$. Write
$$
 F(d)=K^{\otimes m}(d)L^{\otimes(k-r)}(H_0d),\quad A=\sum F,\quad U=\widehat F/A,\quad
 a(d)=1_{d\ne0}F(d)L^{\otimes r}(Hd),\quad g=(F*F)/A .
$$
Transforms and convolution use sums. As in G64, $U$ takes values in $[0,1]$, $A\ge T^r e^{o(m)}$, and $Z=1+\sum a=e^{o(m)}$ on the selected sequence. Here $g$ includes zero.

**B141.** For some $\tau,c>0$, simultaneously for both choices of pool on the same sequence,
$$
 \sum_{\mathrm{wt}(Hd)\le\tau m}(a(d)+g(d)L^{\otimes r}(Hd))\le e^{-cm}. \tag{1}
$$
This is a statement about weight. It allows nonzero conflicts with $Hd=0$.

**Consequence.** For any fixed $0<\gamma<c$, set
$$
 D(x)=A U(x)1_{U(x)\le e^{-\gamma m}},\qquad
 B(\xi)=\mathbb E_{j\sim(W/T)^{\otimes r}}D(\xi-H^\top j).
$$
For every $S\subseteq[r]$ of at most $\tau m$ rows, average over uniform shifts by all rows **outside** $S$, writing $P_{S^c}$ for that operator. Then uniformly in $\xi,S$,
$$
 1-e^{-(c-\gamma)m}\le P_{S^c} B(\xi)\le1+e^{-cm}. \tag{2}
$$
In particular no full coset of the pool span, or slice fixing up to $\tau m$ of its parameters, has an appreciable mean deficit. The existence proof supplies a positive cutoff exponent. It does not certify the earlier choice $.005$.

To see (2), write $\lambda=1+\widehat a$. Before truncation the average defining $B$ is $\lambda$. Since $U1_{U>e^{-\gamma m}}\le e^{\gamma m}U^2$ and $\widehat g=A U^2$, we have
$$
 0\le\lambda-B\le e^{\gamma m}\widehat{g(\cdot)L^{\otimes r}(H\cdot)} .
$$
Averaging annihilates every difference nonzero on any averaged row. The triangle inequality and (1) prove (2). Exactly the same bounds apply to $D$ averaged over the full coset ($S=\varnothing$), since convolution by the pool distribution preserves that average.

## Large port support

Let $b_i$ denote the evaluation of the chosen port on board $d_i$, before incidence signs. Fix any $\epsilon>0$. For each $d$ with at least $\epsilon m$ nonzero $b_i$, averaging over just the random pool gives
$$
 \mathbb E_H 1_{\mathrm{wt}(Hd)\le\tau m} L^{\otimes r}(Hd)
 \le e^{-c_1m}\mathbb E_H L^{\otimes r}(Hd) \tag{3}
$$
for some $\tau,c_1>0$ depending only on $\epsilon$.

Indeed fix the type of the magnitudes $|b_i|$. Use ordered triples of signed values with sum in $J$. For an empirical law $Q$ of such triples the contribution, up to a common factor and polynomial losses, is
$$
 \exp\{r[H(Q)+\mathbb E_Q\log L(\mathrm{sum})]\}.
$$
The only constraint is the aggregate magnitude type across the three slots. All arrangements with these counts have equal probability under the permutation and fair signs. Suppose (3) fails for all such constants. Take a sequence with active output fractions tending to zero and log ratio divided by $m$ tending to zero, and pass to a convergent subsequence of maximizing numerator types.

The limit has some nonempty zero-sum signed triple of positive mass. If it has a magnitude three, flipping that sign gives a nonzero allowed output with the same magnitudes. Otherwise take three copies and rearrange into three constant-magnitude triples, one for each slot. Each nonzero magnitude one or two can be signed to sum to $1$ or $-1$ modulo seven. Thus some previously absent types appear. Replace a small fixed fraction of the chosen triple in this way. The entropy gain of order $v\log(1/v)$ for replaced fraction $v$ dominates the linear weight cost and changes at previously positive atoms. The replacement preserves counts exactly on the approximating types by rounding the number of copies down to a multiple of three. Continuity gives a fixed positive rate gain for the denominator, a contradiction.

Both $F,g$ are independent of this pool. For $F$ the expected unrestricted sum is $\mathbb E Z=e^{o(m)}$ by B131. For $g$ the unrestricted sum is at most $Z$ pointwise, by $\widehat g=A U^2\le A U$ and nonnegative output Fourier weights. Thus (3) bounds the large port contribution in expectation exponentially.

## Small port support for the original weight

Work only with board support at least $\delta m$, using the distance event of B131 after the expectation calculation. Outside at most $\epsilon m$ exceptional boards, $b_i=0$. For port $22$ a board in $D$ on this line is zero or $\pm(1,-1)$. For $25$ replace the direction by $(1,1)$. Each active ordinary board has weight $u=L(1)$ and every one of its four other ports has magnitude two or three.

Here is a local bound on a row of two or three such ports. For an activity pattern $v$ of zeros and ones, let $w_v$ be the expected $L$ of the sum with independent signs. Singletons give zero. The [verifier](../checks/pool_tail.py) gives $w_{000}=1$, pair weights at most $.778$ and triple weights at most $.528$. With $R=1.03$ and arbitrary binary probabilities $p_i$,
$$
 \sum_v w_v R^{|v|}\prod_i p_i(v_i)^{3/4}\le1 . \tag{4}
$$
For a pair set the last bit to zero. The checker subdivides the cube of three probabilities of activity and uses the upper endpoint of each factor separately, rounding fourth roots upward by integer arithmetic. Near zero, if every activity probability is at most $1/25$, the all-zero term loses at least a quarter of their sum by concavity and the maximum coordinate. The pair terms cost at most $.778 R^2/5$ times the sum by AM-GM. The triple costs at most $.528 R^3/75$ times the sum by the same argument. These total less than a quarter.

For any law $Q$ on patterns use its marginals in (4) and apply Jensen, obtaining
$$
 H(Q)+\mathbb E_Q\log w_v
 \le \tfrac34\sum_i H(Q_i)-(\log R)\mathbb E_Q |v|.
$$
Apply the forward arrangement count of B131. Fix the exceptional boards and their values, expose their incident matches and ignore all output weights touching them. The remaining ordinary socket permutations in each pool are uniform. Uncharged ordinary slots on ignored rows number $O(\epsilon m)$ and can be treated as unrestricted binary slots. The other rows use the last display. The multinomial denominators subtract the sum of the pooled activity entropies times pool sizes. By concavity the slot entropies sum to at most this quantity, which in turn dominates four times the sum of ordinary board population entropies weighted by population size. Each ordinary board occurs once in each of four remaining ports, and the source populations are those of B131, subdivided as needed for the internal permutations. As in B131 all type metadata cost $o(m)$ since there are $O(\sqrt m)$ classes with bounded alphabets. Discarding the chosen pool's own weights costs no factor, as they are at most one.

Thus the quarter entropy charge pays the entire arrangement count of ordinary active boards. For $n\ge(\delta-\epsilon)m$ such boards the remaining factor is at most
$$
 (2u/R^4)^n\exp(O(\epsilon m)+o(m)).
$$
Here the two signs of each active board were counted independently of the incidence signs. Since $2u<R^4$, the loss absorbs the choice of exceptional set and values, at most $\exp(m h(\epsilon)+\epsilon m\log49+o(m))$ for sufficiently small $\epsilon$. This proves exponential decay in expectation with the board support cut.

## Small port support for the convolution

Project $F$ to the full port string before the triples, $f(b)=\sum_{d:\,\mathrm{port}(d)=b}F(d)$. We claim
$$
 f(b)\le .87^{\mathrm{wt}(b)} f(0),\qquad f(0)\le Z .
$$
The latter holds because the omitted rows vanish on this fiber. For the first claim expand the other output factors in characters with nonnegative coefficients. For one board on $x+y=h$ the character sum reduces up to phase to $\sum_x K(x,h-x)\omega^{jx}$. Its magnitude is at most $.87$ times the corresponding sum at $h=0$ whenever $h\ne0$. Indeed by inversion it is proportional to the absolute transform at $h$ of the seven weights $W(i)W(j+2i)W(j)$, and at zero is proportional to their sum. The checker verifies the squared comparison with cosine intervals, including identically zero slices. Multiplication of $h$ by two just relabels the fibers. Reflection in $y$ handles port $25$. Multiply the bounds across boards and use the triangle inequality. At port string zero there are no residual phases.

For $\mathrm{wt}(b)\le .06m$ use $f(b)\le Z$, the ball volume bound and $A\ge T^{m/3}e^{o(m)}$. Outside use $f(b)\le .87^{.06m}Z$ and $\sum f=A$. The checker gives
$$
 \sum f(b)^2/A\le e^{-.008m+o(m)} .
$$
Projection commutes with convolution. By Cauchy-Schwarz every entry of the projected $g$ is bounded by this same number. Take $\epsilon$ still smaller so the ball of radius $\epsilon m$ has exponent below $.008$. This handles the remaining contribution to (1) on the event $Z=e^{o(m)}$.

## Selection and smoothing

Markov's inequality for the exponentially small expectations, the high probability bounds of B131 and a union bound for both pools give (1) after reducing $c$. As in B131 select growing girth by diagonalization. The constants are independent of the fixed girth used at each step. The properties in B136 can be imposed at the same time.

There is also a uniform pointwise estimate after additional smoothing. Independently on every pool coordinate add a uniform frequency shift with probability $\beta>0$, otherwise add zero. The resulting average of $\lambda$ differs from one by at most
$$
 e^{-cm}+Z(1-\beta)^{\tau m},
$$
since the multiplier is $(1-\beta)^{\mathrm{wt}(Hd)}$. The same expression bounds the smoothed transform of $g L^{\otimes r}(H\cdot)$ by its total mass bound. Thus for every fixed $\beta>0$, choosing $\gamma$ sufficiently small depending on $\beta$ gives exponentially accurate pointwise control of the smoothed $B$. The encoder itself is unchanged. At $\beta=0$ this proof has no decay on the high-support terms. We have not obtained a pointwise lower bound on the original $B$, or an independent density estimate.

## A different family of slices at the original cutoff

For the port $22$ pool the following estimate is deterministic on B131 wirings of sufficiently large girth. Fix a U board at $(-1,2)$ and the two adjacent V boards at signed copies of $(-2,1)$ with signs chosen to cancel the two internal rows. Write $d$ for the resulting star, zero elsewhere. Port evaluations before those sign choices are
$$
 (2,1,-1,2,-2),\qquad(-2,1,2,0,1).
$$
The three omitted rows are distinct by girth. All other retained incidences outside the two internal rows lie on distinct rows, also by girth. The board factors are $u^2,u^3,u^3$ and six retained letters contribute $u$, so $F(d)=u^{14}$. Only $0,\pm d$ on the line pass the board constraints. Neither nonzero choice passes the omitted pool.

Pack stars $d_i$ with disjoint boards and disjoint incident rows across the stars. A linear number fit by bounded degree, and their count $t$ is at most $p/2<.101m$ since each uses two V boards. Let $V$ be their span. Averaging frequencies subject to $\xi\cdot d_i=\alpha_i$ retains just physical frequencies in $V$. Thus the uncut core mean on this slice is $\prod_i(1+2u^{14}\cos(2\pi\alpha_i/7))$, while the restored mean of $\lambda$ is exactly one.

For each physical coset $Y$ of $V$ put $S_Y=\sum_{d\in Y}F(d)$ and let $w(Y)$ be its minimum board support. Dropping the other output weights and factoring by stars gives
$$
 S_Y\le1.018^t\cdot .76^{w(Y)}.
$$
Indeed the verifier checks all $49^3$ starting triples for the product of three $K$ factors summed along one star line, with each entry rounded upward to a millionth. For minimum support $i$ the bound is $1.018\cdot .76^i$. Independent inversion of boards handles the signs. Exterior nonzero boards cost less than $.73$.

Orthogonality and symmetry now bound the slice mean of $A U^2$ by $\sum_Y S_Y^2/A$. Below weight $.045m$ count cosets by the board ball and use $S_Y\le1.018^t$. Above that threshold use $\sum S_Y=A$ and the maximum remaining $S_Y$. The checker verifies that even after multiplying by $e^{.005m}$ both exponents are strictly below $-.0054$. Translations by the omitted rows merely change the phases. Consequently the slice mean of $B$ at $\gamma=.005$ lies in $[1-e^{-.0054m},1]$ eventually, uniformly over all simultaneous phases.

One may further fix $\zeta m$ board frequencies, for $\zeta\le.001$ and $4\zeta<\delta$. The nonnegative discarded mean loses a factor at most $49^{\zeta m}$ on any compatible slice. The uncut mean remains one. A surviving physical difference would consist of a combination of stars plus a vector supported on the fixed boards. Every star with nonzero coefficient must share an omitted row with a fixed board, since otherwise it fails a board or an omitted row constraint. Each fixed board can affect at most one star. Total support is therefore at most $4\zeta m$, excluded by distance except at zero.

These phase slices and (2) use different averaging groups. Neither estimate is a bound after conditioning on their intersection.

## Exponential concentration inside every pool coset

Equation (1) gives more than a mean. For any $0<\gamma<c$ as above, there is $\sigma>0$ such that on **every** coset
$$
 7^{-r}\sum_j \left(|\lambda(\xi+H^\top j)-1|^2+|B(\xi+H^\top j)-1|^2\right)
 \le e^{-\sigma m}. \tag{5}
$$
Indeed the projection $f_H(v)=\sum_{Hd=v} F(d)$ has nonnegative Fourier transform, so $f_H(v)\le f_H(0)\le1+e^{-cm}$ by (1). On the pool grid the magnitude of the Fourier coefficient of $\lambda-1$ at $v$ is bounded by $\sum_{Hd=v}a(d)$. This is at most $e^{-cm}$ for $\mathrm{wt}(v)\le\tau m$ and at most $u^{\tau m}(1+e^{-cm})$ otherwise. The absolute sum is at most $Z$. Parseval proves the first bound. The nonnegative difference $\lambda-B$ is at most $Z$ and has coset mean at most $e^{-(c-\gamma)m}$ by (1). This proves (5) after reducing $\sigma$.

Consequently any test distribution on each pool coset with density at most $e^{o(m)}$ relative to uniform still sees exponentially small mean square error. Even fixing a sufficiently small linear number of row labels preserves exponential concentration since each fixed label costs at most a factor seven. The exceptional set may still contain individual frequencies. For example, at the origin $\lambda(0)=Z\ge T^{3a_{\rm pool}}>1$ where $a_{\rm pool}=\rho-5/3$. Thus the positive tail really does contain exceptional points in this model. The outstanding issue is the negative tail.
