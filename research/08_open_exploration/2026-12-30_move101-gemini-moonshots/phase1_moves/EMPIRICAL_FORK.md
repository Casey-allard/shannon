# Fluctuations at the first differing block

Use the [coupled translated tree](PAIR_CUT.md) and its notation.
Set $p=2u/s$, $c=-\log u$, $a=pc$, $g=\log(T/R)$ and
$E_0=d+\log(n+1)$. The cost $C_t$ is c times the number of actual
nonzero noise letters on the queried sites through block boundary t.
Put
$$
 V(t)=C_t+g(n-t),\qquad V_* = \min_t V(t).
$$
The deterministic minimum in the previous result cannot simply
be differentiated at each n to locate the fork. Near ties the
random noise can reverse the ordering.

With probability tending to one over translations, simultaneously
for all A and all optimal couplings,
$$
 |\delta-\mathbb E V_*|+\mathbb E[V(J)-V_*]=O(E_0).
$$
For the reader of [prefix noise](PREFIX_NOISE.md#predicting-a-second-word-on-the-same-code),
with row sums at most s, the expected log advantage is at most
$$
 \mathbb E C_J+ O(E_0+\log S+I(X';L\mid X,Y)).
$$
Two states and no advice attain at least $\mathbb E C_J-c$.
The constants are uniform for $3\le R\le T$ and $d=o(n)$.
All expectations here condition on the tree. A is fixed before
the experiment, possibly chosen after inspecting the tree.

## Paying for the minimizing cut

For any subtree of length l and **any** trial joint law r of
the remaining input and its noisy answers absolutely continuous
with respect to the true subtree experiment $r_0$, use the optimal
posterior coupling for r. Write k for the remaining query count.
Its cost is
$$
 \begin{aligned}
 \delta_r
 &=\mathbb E_r C_l-H_r(X,Y)+H_r(Y)
     +(l-k)\log T-\mathbb E_r G_1(r_{B|Y})\\
 &=gl+D(r\Vert r_0)-D(r_Y\Vert U)-\mathbb E_r G_1(r_{B|Y}).
 \end{aligned}
$$
Indeed the full lift has conditional entropy equal to the unread
coupling entropy plus $H_r(X_A\mid X_B,Y)$. Substitute the
[walk gain](WALK_GAIN.md#3-contraction-at-every-step) definition
and $-\log r_0=l\log R+k\log s+C_l$. Both subtracted terms
are nonnegative.

Let M be the earliest minimizing cut, using the entire source and
noise. Given Y sample a common M and input prefix from their joint
posterior. For each such choice couple the remaining inputs using
the preceding rule with r conditioned on M, the prefix and the
answers in that prefix, using the remaining answers as observations.
Both full marginals are correct. Conditioning additionally on M
can only decrease the conditional entropy being subtracted.
The common prefix costs $C_M$. For each fixed prefix and its
answers at t, the unselected suffix law is exactly $r_0$.
Conditioning it on $M=t$ costs minus the log conditional probability
of that event. Summing over prefixes and their answers costs at
most $-\Pr(M=t)\log\Pr(M=t)$ by concavity of $-x\log x$.
Thus on every tree
$$
 \delta\le \mathbb E V_*+H(M)\le\mathbb E V_*+\log(n/d+1).
$$
No stopping-time assumption or independence after selection is needed.

## Noise after separation

For a candidate second word w with positive baseline weight let
$D_{t,j}(w)$ be c times its Hamming distance to b on the j letters
immediately after t, **including unread sites**. Define
$$
 B_t(w)=\max_{0\le j\le n-t}\{gj-D_{t,j}(w)/2\}.
$$
Under independent walk offsets the increments have strictly negative
mean since $\log(T/3)<a/2$. Thus for some fixed $\eta>0$
the expectation of $\exp(\eta B_t)$ is bounded by a constant K,
uniformly in t. Indeed bound the maximum of the exponentials by
their sum and use the geometric series with ratio
$e^{\eta\log(T/3)}(1-p+p e^{-\eta c/2})<1$.

In fact $\eta=1$ works since
$(7/3)(1+2(0.56)(3/4))<(2.10)^2$ and $0.55<u<0.56$.
The [exact controls](../checks/empirical_fork.py) check this
margin and the running maximum identity below.

In the [fork sum](PAIR_CUT.md#a-lower-bound-resolving-the-first-difference)
replace $Z_t$ by
$$
 Z_t^+=\sum_{w:J(X,w)=t} W_b(w)\exp(\eta B_t(w)),
$$
omitting zero terms. We claim
$$
 \mathbb E\max_t\log^+\big(e^{V(t)}Z_t^+\big)=O(E_0)
$$
uniformly in A with high probability. For a fork at t, drop its
first d letters after cancelling the prefix, increasing the upper
bound for $B_t$ by at most gd over the remaining maximum.
A uniform target suffix reweighted by the walk weights contributes
$T^{-(n-t-d)}$ times the independent walk expectation. The resulting
mean bound for $e^{V(t)} Z_t^+$ is $K T^d e^{\eta gd}$.
At t equal to n the normalized sum is one.

Use the [oriented bit argument](PAIR_CUT.md#simultaneity) with h
rounded up to a block boundary from $14\log(n+1)$, so $h=O(E_0)$
and $N=R^h\ge(n+1)^{14\log 3}$. For late forks the previous
mean bound holds inside each independent subtree. For an early
fork condition on the target side as there. Dropping through h
costs at most $\eta gh$ in the extra exponent. The uniform source
suffix beyond h gives the same walk expectation, since the offsets
relative to each fixed target are uniform before weighting.
Thus the restricted mean is at most $K T^h e^{\eta gh}$.
Use log threshold $\log K+h(\log T+\eta g)+6\log n$.
The same Hoeffding error $\exp(-2N/n^{10})$ beats the union over
all A, cuts and bits. The exceptional source probability is
$O(n^{-3})$, the log is bounded above by $O(n)$ and summing
orientations adds $O(\log n)$ to the threshold. This proves the claim.

Conditional log-sum grouped by J now gives
$$
 \delta\ge\mathbb E V(J)+\eta\mathbb E B_J(X')-O(E_0).
$$
Combining with the upper bound proves the first assertion and
$\mathbb E B_J(X')=O(E_0)$.

## A two-state reader suffices to leading order

Fix t, the source prefix and b. Ignore reader factors on the
first t coordinates, feeding their known values when requested.
On the remaining $l=n-t$ letters round weights up to multiples
of $1/n$ and divide each by $s+7/n$, giving a subprobability r
on suffixes. Interleaved known letters cause deterministic
transitions of weight one. Backwards induction on the full read
tree bounds each fixed j-letter assignment on the suffix by
$s^{-j}$. The original full score is at most $(s+7/n)^l r$.

Write $W_{>t}$ for the suffix baseline and $Q=W_{>t}/s^l$. Set
$w=\sqrt{Qr}\,e^{-B_t}$. For a fixed j-letter suffix prefix z
of positive Q mass, $Q_{:j}(z)=s^{-j}\exp(-D_{t,j}(z))$.
On its extensions $B_t\ge gj-D_{t,j}(z)/2$. Cauchy–Schwarz over
those extensions gives $w_{:j}(z)\le s^{-j}e^{-gj}=(R/7)^j$.

Apply the [prefix Bernstein bound](PREFIX_NOISE.md#1-subprobability-normalization-and-conditional-bernstein)
inside each subtree. Include every b, known prefix, cut and rounded
full machine as in [the earlier count](PAIR_CUT.md#the-price-of-prediction).
Subtrees can be indexed by base choices independently of shifts.
There are at most $(n+1)7^n$ addresses, so the log count remains
$O(n^2 S)$ for $S\le7^n$. With failure probability $7^{-2n}$ per
state count, simultaneously
$$
 \sum_{\rm subtree}\sqrt{W_{>t}\,\mathrm{score}}\,e^{-B_t}
 \le e^{-gl} S\exp(O(E_0)).
$$
Indeed the sum of w is bounded by $(R/7)^l S\exp(O(E_0))$,
and restoring the two normalizations costs at most $s^l e^{7/(2s)}$.
The empty suffix and $S>7^n$ follow by counting.

Apply log-sum conditional on $X,Y,L,J$. The preceding estimate
also bounds the sum restricted to a first fork at J. With
$U=\mathbb E\log(\mathrm{score}/W_{>J})$, it yields
$$
 U/2\le \delta-\mathbb E V(J)+\mathbb E B_J(X')
 +I(X';L\mid X,Y)+H(J\mid X,Y,L)+\log S+O(E_0).
$$
The prefix baseline is $e^{-C_J}$ and the entropy loss from
conditioning on J is at most $\log(n/d+1)$. Add back
$\mathbb E C_J$ for the full bound. Expectations use the actual
coupled law. The square-root weights remain unnormalized.

In natural order put weight one on the source symbol and u on
each of the other two symbols in the walk support around $b_i$,
zero elsewhere, until the first difference. Both words are in
this support. Then use the baseline rows forever. The common
blocks earn $C_J$, further equal letters cannot lose and the first
difference loses at most c. This proves the lower bound.

## The transition, even for a varying base

Let $k_t=\rho t+O(1)$ at block boundaries and $K=k_n$.
Take $\sigma=c\sqrt{p(1-p)}$. If $\mathbb E J\ge\epsilon n$ then
$$
 g\ge a\rho-O_\epsilon((\sqrt K+E_0)/n).
$$
Indeed $\mathbb E V(J)\le gn+O(E_0)$ by the cut at zero, and
the expected maximum absolute centered noise cost is at most
$2\sigma\sqrt K$ by Doob's inequality. This also shows that the
optimal gain with no advice and two states is
$a\rho\mathbb E J+O(\sqrt K+E_0)$.

For $K\to\infty$, $E_0=o(\sqrt K)$ and
$(a\rho-g)n/(\sigma\sqrt K)\to\beta$ finite,
$$
 J/n\ \Longrightarrow\ \arg\min_{0\le x\le1}
 \{\mathcal B(x)+\beta x\}
$$
for standard Brownian motion $\mathcal B$. To see this, subtract
gn from V, divide by $\sigma\sqrt K$ and interpolate at the cuts.
The centered sums use K independent Bernoulli trials with time
change $k_t/K=t/n+O(1/K)$. The mesh tends to zero. The
[functional central limit theorem](https://pages.cs.wisc.edu/~cs809-1/lectures.pdf#page=151)
gives the stated process limit. Every subsequential joint limit
with $J/n$ is supported on minimizers by the expected regret bound
and continuity of evaluation and minimum. The minimizer is almost
surely unique. Indeed minima on two closed rational intervals with
positive gap cannot coincide by conditioning on the paths up to
the first interval's end and the increments from the second
interval's start, leaving an independent continuous Gaussian shift.

At $\beta=0$ this is the [arcsine law](https://warwick.ac.uk/fac/sci/masdoc/people/studentpages/students2013/egginton/bm_lec_notes2.pdf#page=22)
by reflection in sign. Thus the expected common fraction tends
to one half. At exact balance $a\rho=g$ the optimal two-state gain
is $gn/2+o(gn)$. Even taking $k_t=\lfloor gt/a\rfloor+1$ for
positive cuts (and zero at zero) gives this same limit while the
deterministic minimum is uniquely at zero. This disproves taking
the finite-length right derivative of the interpolated bound
before controlling the error divided by the tilt.

At exact balance one can also evaluate the cost to logarithmic
accuracy for fixed d,
$$
 \delta=gn-\sigma\sqrt{2K/\pi}+O(E_0).
$$
Indeed sampling the centered walk only at block boundaries
changes its minimum by at most cd, since at most d trials are
skipped. To evaluate the expected maximum of the negated walk,
write $S_i=c(ip-N_i)$ for the first i steps, $N_i$ binomial
with parameters i and p. Its expected running maximum increases
at step i by $\mathbb E(S_i)_+/i$. For a proof fix i increments
and sum the final increases over their i cyclic rotations.
For nonpositive total all increases vanish. For positive total
repeat the increments periodically in both directions. The maximum
over the infinite past is attained within the preceding i steps,
since shifting forward one period raises the height. Therefore the
increases over a period are exactly the i final increases, summing
to the total. Average by cyclic invariance.
Now by splitting the binomial sum at $\lfloor ip\rfloor$,
$$
 \mathbb E(S_i)_+/i=cp(1-p)
 \Pr\{\mathrm{Bin}(i-1,p)=\lfloor ip\rfloor\}
 =\sigma/\sqrt{2\pi i}+O(i^{-3/2})
$$
by Stirling's formula at bounded distance from the mean.
Summing proves the claim. This square-root correction has zero
limiting rate. A fixed positive density with independently forced
linear agreement would still be needed for the earlier strictness
criterion.

## A finite inequality for any code

The upper argument extends without a translation hypothesis.
Let X be uniform on any separated code of length n. For a coordinate
set S write $U_S=(X_S,Y_{A\cap S})$, let $m_S(X)$ count codewords
matching $X_S$, and put
$$
 V_S=c\,d_H(X_{A\cap S},Y_{A\cap S})
       +(n-|S|)\log T-\log m_S(X).
$$
Take nonnegative functions $\pi_S(U_S)$ with
$\sum_S\pi_S(U_S)=1$ on every possible full sample. Then
$$
 \delta\le -\mathbb E\log\sum_S\pi_S(U_S)\exp(-V_S).
$$
Indeed choose S with conditional probabilities $r_S(X,Y)$
proportional to the summands. Use S in place of M in the common
prefix argument. Conditional on $U_S$ before selection the
remaining experiment has uniform prior on the actual fiber, so
the reference term $gl$ becomes $l\log T-\log m_S(X)$.
Selection multiplies its density by $r_S/\bar r_S$, where
$\bar r_S=\mathbb E[r_S\mid U_S]$. Thus
$$
 \delta\le\mathbb E\sum_S r_S(V_S+\log(r_S/\bar r_S))
 \le\mathbb E\sum_S r_S(V_S+\log(r_S/\pi_S)).
$$
The second inequality uses
$\sum_S\mathbb E[\bar r_S\log(\bar r_S/\pi_S)]\ge0$
by log-sum and equal total mass. Substitution gives the claim.
A uniform prior on the block cuts recovers the cost above.
Allowing arbitrary S does not transfer the random-tree lower
bound to an arbitrary packing. Each $V_S$ is already nonnegative
by the theta bound on the fiber. Nonnegativity of the coupling
cost alone therefore gives no rate improvement.

## A bounded versus unbounded test for the capacity

Fix **any** base of length d and rate at least three. Use positive
density $\rho$ with $k_t=\rho t+O(1)$, with a common discrepancy
bound over depths. For the next assertion fix each schedule before
the tree is drawn. Let $j_m$ be the mean over translated trees of
the largest $\mathbb E J$ among optimal couplings at depth m.
Then
$$
 \sup_m j_m <\infty \quad\Longleftrightarrow\quad g<a\rho .
$$
For $g>a\rho$ the negative slope gives $j_m/n\to1$ by the
regret estimate and maximal inequality. At equality the arcsine
limit gives $j_m/n\to1/2$. Both limits also hold for the smallest
optimal mean, by boundedness and the simultaneous estimates.

For positive drift $a\rho-g>0$, choose $0<z<a\rho-g$ and write
$Z_t$ for the original unpenalized fork sum. On each tree apply
conditional log-sum to **all** leaves with weights
$W_b(w)e^{zJ(X,w)}$. Since $\delta\le gn$,
$$
 z\mathbb E J\le\mathbb E\log\sum_t e^{gn+zt}Z_t.
$$
Average also over the tree. Conditional on the source path, its
translations and noise, the fork estimate gives
$\mathbb E_{\rm off}Z_t\le T^d\exp(-C_t-g(n-t))$ including at n.
Jensen inside this conditioning yields
$$
 zj_m\le d\log T+\mathbb E\log\sum_t\exp((g+z)t-C_t).
$$
For any $0<q<1$ the final expectation is at most
$$
 q^{-1}\log\sum_t e^{q(g+z)t}(1-p+p e^{-qc})^{k_t}
$$
by subadditivity of the qth power and Jensen. The exponential
rate of the summands per letter is
$q(g+z)+\rho\log(1-p+p e^{-qc})$, zero at zero with negative
derivative there. A sufficiently small fixed q gives a convergent
geometric bound independent of depth. This is an averaged
statement. It retains the unweighted noise law and does not allow
choosing the schedule from the realized tree.

For schedules selected after the tree, with the same discrepancy
bound and positive drift, write
$C_t-gt\ge zt-\max_j((g+z)j-C_j)$. The same fractional moment
bounds the expected maximum uniformly for each schedule on its
fixed tree. The simultaneous regret estimate thus gives
$\mathbb E J=O(d+\log n)$ on the good trees. The reader estimate
then gives the same order for polynomial states and logarithmic
advice information.

Consequently, to prove $\Theta(C_7)\le\max(R_0,T e^{-a\rho})$
it suffices that for **each** base of rate at least $R_0\ge3$
one can prescribe balanced schedules of this fixed density for
which $j_m$ is unbounded. Even divergence along a subsequence
depending on the base suffices. There is no uniform lower growth
rate required. Conversely any base above that ceiling has bounded
mean agreement at every depth. This criterion retains the need
for an independent proof of divergence and gives no such density
by itself.
