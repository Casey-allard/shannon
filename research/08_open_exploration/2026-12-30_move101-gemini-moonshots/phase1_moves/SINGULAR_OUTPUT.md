# An infinite prediction test including the endpoint

[Prefix noise](PREFIX_NOISE.md#exact-asymptotic-tradeoff-for-a-memoryless-channel)
computes the optimum **per letter**. At zero normalized cost that
formula alone cannot distinguish equality from exceeding a threshold.
Here the [fractional moment argument](EMPIRICAL_FORK.md#a-bounded-versus-unbounded-test-for-the-capacity)
provides a consistent infinite process above the threshold. At the
threshold the information fluctuations force singularity. The
underlying output approximation problem is related to
[Rényi resolvability](https://arxiv.org/abs/1707.00810). We impose
zero-error separation on the inputs and compare infinite laws.

## The dichotomy

Use natural logs. Let Z have iid coordinates of law q on the seven
letters, independent of X. Suppose $\operatorname{Var}(\log q(Z_1))>0$
and circular convolution by q is invertible. Set
$$
 R_q=7e^{-H(q)},\qquad Y=X+Z,\qquad
 v_i=\Pr(X_i=\cdot\mid Y_1,\ldots,Y_{i-1}),\qquad
 b_i=\|v_i-U_1\|_2^2.
$$
Here $U_1$ is uniform, $U_n$ its nth product and U the infinite
product. Call a process admissible if at some deterministic
unbounded sequence of lengths its input prefix support is separated.
The sequence need not have positive density.

The following are equivalent.

1. $\Theta(C_7)>R_q$.
2. Some admissible process has output density in $L^{1+\lambda}(U)$
   for a $\lambda>0$. One may require separated prefixes at all
   multiples of one fixed d.
3. Some admissible process has $\sum_i\mathbb E b_i<\infty$.
4. Some admissible process has $\Pr(\sum_i b_i<\infty)>0$.
5. Some admissible process has an output law not singular to U.

In particular at $\Theta(C_7)=R_q$ every admissible process has
singular output and infinite total squared deviation almost surely.
No stationarity, computability, independence among inputs or
uniformity of their law is assumed.

## The endpoint obstruction

For a fixed input process write
$L_n(y)=7^n\Pr(Y_{1:n}=y)$, the output likelihood relative to
uniform. Under U this is a nonnegative mean-one martingale,
so it has a finite limit almost surely by the
[martingale convergence theorem](https://www.math.ucdavis.edu/~romik/data/uploads/notes/lecturenotes235b.pdf#page=29).
On a sample of the true process,
$$
 L_n(Y)\ge 7^n \Pr(X_{1:n}=x)\prod_{i\le n}q(Z_i),
 \qquad x=X_{1:n}.
$$
If $\Theta\le R_q$, choose separated lengths $n_j$ so fast growing
that $n_{j-1}+j=o(\sqrt{n_j})$. At each such length at most
$R_q^{n_j}$ inputs are possible by supermultiplicativity. Except
on an event of probability at most $1/j^2$, the realized input
has mass at least $R_q^{-n_j}/j^2$. Thus eventually almost surely
$$
 \log L_{n_j}(Y)\ge
 \sum_{i\le n_j}(\log q(Z_i)+H(q))-2\log j.
$$
The centered variables are bounded on their support. By the
central limit theorem each fresh block sum exceeds one half its
standard deviation with probability bounded below for large j.
The events are independent, so infinitely many occur almost surely.
Earlier terms are $O(n_{j-1})$. Hence the likelihood has infinite
limsup under the true output, proving singularity, including at
equality. This proves 5 implies 1.

## Prediction and pathwise likelihood

Conditionally on the noisy past the next output law is $r_i=q*v_i$.
The mean of the next log likelihood increment is $D(r_i\Vert U_1)$.
There are constants depending only on q such that
$$
 c_q b_i\le D(r_i\Vert U_1)\le C_q b_i,\qquad
 \mathbb E[(\log(7r_i(Y_i)))^2\mid Y_{<i}]\le C_q b_i .
$$
For the first pair use Pinsker, the chi-square upper bound and
the extreme singular values on centered vectors. For the second,
$x\log^2(7x)/(x-1/7)^2$ is bounded by continuous extension at
zero and at $1/7$. Therefore on $\sum_i b_i<\infty$ the log
likelihood has a finite limit under the true process. Indeed
for each integer K retain only increments with
$\sum_{j\le i} b_j\le K$, a predictable condition. Their centered
sums form an $L^2$ bounded martingale and their predictable drift
is summable. Take the union over K. This contradicts the infinite
limsup above on any event of positive probability when $\Theta\le R_q$.
Thus 4 implies 1. Clearly 3 implies 4 and 2 implies 5.
By Jensen and the entropy chain rule, 2 implies 3, since
$$
 c_q\sum_{i\le n}\mathbb E b_i
 \le D(P_{Y_{1:n}}\Vert U_n)
 \le \lambda^{-1}\log\int L_n^{1+\lambda}\,dU
$$
and conditional expectation of the full density contracts its norm.

## One infinite tree

Assume $\Theta>R_q$ and fix a separated base with $R>R_q$,
length d and $R^d$ children. Use the same independent uniform
translations at all nodes of one infinite tree. Choose branches
uniformly and independently and generate the noise independently.
Each tree has separated support at every block boundary.

For $n=md$ condition on the source path, its shifts and the noise.
The likelihood is a sum over target paths. For a target sharing t
whole letters in complete blocks before its first differing block,
the shared part contributes $7^t\prod_{i\le t}q(Z_i)$.
The next block contributes at most $7^d$, and the rest averages
to one by independent translations off the path. The fraction of
targets is at most $R^{-t}$. Include the identical path at $t=n$.
Hence
$$
 \mathbb E_{\rm off} L_n(Y)\le
 7^d\sum_{t=0,d,\ldots,n}\prod_{i\le t}[(7/R)q(Z_i)].
$$
For small $0<\lambda<1$,
$h=\mathbb E[((7/R)q(Z_1))^\lambda]<1$
because the derivative at zero is $\log(R_q/R)<0$.
Conditional Jensen and subadditivity give
$$
 \mathbb E_{\rm tree}\int L_n^{1+\lambda}\,dU
 =\mathbb E_{\rm tree,X,Z} L_n(Y)^\lambda
 \le 7^{d\lambda}/(1-h^d).
$$
On each tree the integrals are nondecreasing in n. Monotone
convergence bounds the supremum almost surely over the trees.
The $L^{1+\lambda}$ martingale limit is a density of the infinite
output law, by testing every cylinder. This proves 1 implies 2.
In particular no exchanges of separate finite-length optimizers
or of a tilt tending to zero with n are needed.

## One deterministic source for the entire family of noise laws

The source need not be chosen after q. In fact there is a single
source with the following property simultaneously for every iid
additive noise law q and every $1<r\le2$,
$$
 7e^{-H_r(q)}<\Theta(C_7)
 \quad\Longrightarrow\quad P_Y\text{ has a density in }L^r(U).
$$
This part requires neither invertibility nor positive variance.
Here $H_r(q)=(1-r)^{-1}\log\sum_z q(z)^r$.

At stage j append a maximum separated block of length j to each
existing path, with a separate translation for each parent.
Branch uniformly. Put $t=j(j-1)/2$, $N=t+j$ and let M be the
number of paths through t. Thus $M=\prod_{i<j}\alpha_i$ and
$\log M/N\to\log\Theta$ by convergence of the block rates and
$j/N\to0$. First differences give separation at each completed
stage. The following selection uses just finite integer data
at each stage. It is an existence proof with exhaustive search,
not a practical algorithm for computing the capacity.

Let F range over all nonempty type classes of noise strings of
length N (fixed seven counts), numbering $b_N\le(N+1)^7$.
Temporarily choose the M new translations independently uniformly.
Let $D_F$ be the density relative to $U_N$ of the output under
independent noise uniform on F, minus the mean of this density
over these new translations. This mean uses the old input with
the t-letter marginal noise of F followed by uniform output.
Always $\|D_F\|_1\le2$. Also
$$
 \mathbb E_{\rm shifts}\|D_F\|_2^2\le\frac{7^N}{M|F|}.
$$
Indeed the density is an average of M independent parent
contributions. Each parent contribution averages over children
translates of $7^N{\bf1}_F/|F|$, so its squared norm is at most
$7^N/|F|$ by convexity. Centering and independence give the bound.

Select shifts making the sum over F of the normalized squared
norms $M|F|\,\|D_F\|_2^2/7^N$ at most $b_N$. They exist by
averaging. Resolve ties in fixed order. For $\gamma=(r-1)/r$,
interpolation now gives for every F
$$
 \|D_F\|_r\le2^{1-2\gamma}
       \left(\frac{b_N7^N}{M|F|}\right)^\gamma.
$$
For iid q, let $q_F$ denote the probability of **one word** of F.
The density increment from t to N is exactly
$\sum_F |F|q_F D_F$, since mixing the marginal laws on the old
coordinates restores iid q there. By triangle and Hölder,
$$
 \|L_N-L_t\|_r
 \le 2^{1-2\gamma}(b_N7^N/M)^\gamma
       \sum_F |F|^{1/r} q_F
 \le 2 b_N^{2\gamma}(7^N/M)^\gamma\|q\|_r^N .
$$
The exponential rate per letter on the right is
$\gamma(\log 7-H_r(q)-\log\Theta)$. Under the claimed condition
the bounds are summable over stages. This proves the assertion,
including all intermediate prefix lengths by conditional expectation.
The same construction works at the limiting rate of any supplied
sequence of separated blocks whose rates converge.

## Which implication would settle the problem

For the concrete family $q_\epsilon=(1-\epsilon)\delta_0+\epsilon U_1$,
$0<\epsilon<1$, the centered singular values are $1-\epsilon$
and the information variance is positive. Entropy increases
continuously from zero to $\log7$. The critical entropy for
nonsingularity is exactly $\log(7/\Theta)$, with singularity
at the critical point. The same source above works on the whole
open side by continuity of Rényi entropy at one.

* For a strict upper bound, exhibit one such noise of entropy
  above $\log(7/T)$ for which every admissible source has
  divergent squared prediction deviations almost surely. This
  gives $\Theta\le7e^{-H(q)}<T$. Even merely proving divergence
  of their **expectations** for all sources suffices.
* For equality it suffices to construct an admissible source for
  each entropy decreasing to $\log(7/T)$ from above with positive
  probability of finite total squared deviation. Neither a rate
  estimate for the source nor a uniform bound across noises is
  needed. Constructing it from unknown optimum blocks as above
  does not establish that it crosses those thresholds.

These arguments apply equally to pentagon blocks at their actual
rate, including the nonlinear keyed example after changing alphabet
size. They assume neither theta equality nor a complement value,
and do not detect the Haemers gap by themselves.

## A finite lower estimate with no consistency hypothesis

For any input law on a separated code of size M, set
$W_n=\sum_{i\le n}(\log q(Z_i)+H(q))$. Then
$$
 D(P_{Y_{1:n}}\Vert U_n)
 \ge \mathbb E[(n\log R_q-\log M+W_n)_+]-1/e.
$$
Use the input's own likelihood contribution above, then Jensen
over X at fixed noise, with $H(X)\le\log M$. The negative part
costs at most $1/e$ by $(-x\log x)_+\le1/e$ under uniform measure.
If $\Theta\le R_q$ the right side is at least
$\sqrt{n\operatorname{Var}(\log q(Z_1))/(2\pi)}+o(\sqrt n)$
by the central limit theorem and uniform integrability of the
normalized centered sums (bounded second moment). In particular
bounded cost even along unbounded lengths with unrelated codes
suffices for strict exceedance. Conversely above the threshold
bounded expected total deviation is available on one infinite tree.
The equivalences concern existence. They do not upgrade a particular
finite-entropy density to a higher moment.

A stationary input cannot provide the construction for invertible
q. Under stationarity the expected squared deviations are
nondecreasing, since conditioning on a longer past increases the
squared norm of a conditional expectation in mean. Summability
would force every deviation to vanish. Then Y is iid uniform,
and tensor inversion makes X iid uniform, violating separation.
Noise must be independent of the **whole** input, even for a
nonstationary construction. Feeding past noise to the encoder
would change the problem.
