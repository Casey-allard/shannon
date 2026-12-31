# Matched outputs with opposite sign biases

[Adaptive gain](ADAPTIVE_GAIN.md) constructs laws for which large
hard resampling entropy coexists with small soft gain.
[Block resampling](BLOCK_RESAMPLING.md) controls many soft updates
simultaneously. Here two observations use **different** flip
probabilities. This removes the distance penalty exactly.
The ordered experiments also distinguish learning the partner
from a given observation and choosing among different observations.
The [ordinary product example](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PRODUCT_OBSERVATIONS.md)
examines the original output distribution. Conditioning on a match
changes that distribution exponentially.

## Experiment

Given letter x draw a fair binary U, flip it with probability r to
obtain V, and put $E=x+U$, $W=E-V$ modulo seven. Report W and
a bit J obtained from V by an independent flip with probability
$(1-\sqrt t)/2$, $0\le t\le1$. Denote this channel by $R_{r,t}$.
Compare independent reports from x and y, one with r and one
with $1-r$. Twice the match probability is
$$
 2(R_{r,t}R_{1-r,t}^{\top})_{xy}=
 \begin{cases}
 D(3+t)/2&d=0,\\
 (1-2D)/2&d=1,\\
 D(1-t)/4&d=2,\\
 0&d=3,
 \end{cases}\qquad D=r(1-r),
$$
where d is cyclic distance. Indeed for equal W the bit match
probability is $(1+t)/2$ for equal V and $(1-t)/2$ otherwise.
Given V, W is x with probability $1-r$ and otherwise x plus
$1-2V$. Sum over the four equally probable bit pairs.

Choose $D=1/(5+t)$. For n letters the match probability given
the words is
$$
 \left(\frac{3+t}{4(5+t)}\right)^n
 (I+A_1+z A_2)^{\otimes n}_{xy},\qquad z=\frac{1-t}{2(3+t)} ,
$$
where $A_i$ denotes the distance-i matrix. The same formula holds
when both experiments use the same deterministic policy to choose
the next unused coordinate and which side has r based on the common
past reports. Backward induction works since the remaining product
is independent of these choices.

At $t=1$, $r=(1-1/\sqrt3)/2$, the match probability is exactly
$6^{-n}$ on every closed confusable pair and zero elsewhere.
In particular no exponential reweighting by distance is required.
For a common input law p, write $C_n(p)$ for its match probability.
Then $6^n\min C_n=1/\alpha_n$ by simplex elimination. This gives
a sufficient construction test $C_n(p)\le(6T)^{-n}e^{o(n)}$
along unbounded lengths. A uniform lower bound $(6U)^{-n}$ for
every p and all large n gives capacity at most U. With incomplete
signs the extra distance-two terms are positive, so a lower bound
on the noisy match probability does not transfer in that direction.

## Calibrating the input to the hard optimum

For any target law p scale the closed confusability indicator C
on its support so that $Q_{xy}=a_x C_{xy}a_y$ has marginals p.
Existence and entropy optimality are the hard version of the
diagonal scaling argument in Adaptive gain. Feed both channels
the normalized a independently. Conditional on matching, their
inputs have exactly the maximum conditional entropy coupling Q.
Given a matched transcript Z the inputs are independent since
the event fixes both reports separately. Thus
$$
 J(p)=H_Q(Y|X)=I(Y;Z|X)+H(Y|Z).
$$
Here the entropy and information on the right are under the
matched law. This realizes the quantity in the distant-pair test.
Even when the posterior given the whole transcript is essentially
deterministic, the first term can be extensive.

## An example where virtually every matched corner has just two words

Let $T=\vartheta(C_7)$. For all sufficiently large n there are
linear spaces L of dimension
$\lfloor(n\log T-n^{4/5})/\log7\rfloor$ with the following
properties for uniform input on L, fixed orientation of the
two channels, and $t=1$.

* The soft gain and soft optimizer displacement per site tend
  to zero. The hard conditional entropy per site tends to
  $\log(3T/7)$.
* An ordinary corner $E=X+U$ determines X uniquely except with
  exponentially small probability.
* Given a match, except with exponentially small probability
  the common corner $E=W+J$ has **exactly two** possible input
  words in L. The full transcript even recovers their order
  with exponentially small error. Thus $H(X,Y|Z)=o(1)$.

Write $D_n=\{0,\pm1\}^n$, $N=|L|$ and $B=|L\cap D_n|$.
Use a uniformly random space of the indicated dimension. The
[linear payload calculation](ADAPTIVE_GAIN.md#a-payload-with-two-scales)
gives with probability tending to one
$$
 B\sim N(3/7)^n,\qquad
 \sum_{0\ne v\in L\cap D_n}u^{|v|}\le e^{-n^{4/5}/2}.
$$
Here $|v|$ counts nonzero coordinates and $u=1/(2\cos(\pi/7))$.
Uniform translations within L give constant row sums, so the
soft optimum draws increments proportional to $u^{|v|}$ and
the hard optimum uses uniform increments on the B choices.
This proves the entropy and displacement assertions directly.
For an ordinary corner, subtract X. The list of $2^n$ candidates
includes zero. The expected number of extra words is at most
$2^n(N-1)/(7^n-1)$, exponentially small since $2T<7$.

Under a match subtract X again. For each nonzero candidate
increment v in $D_n$, given the ordered pair $(0,v)$ the
common corner is uniform on their intersecting binary boxes.
On changed sites the shared corner is forced and elsewhere
the two equal choices have equal weight. No third candidate in
this list is a scalar multiple of v. Indeed at a nonzero
coordinate of v only zero and that coordinate of v are possible.
Conditional on including v, any other candidate thus has
inclusion probability $(N-7)/(7^n-7)$. Summing first over all
nonzero v, the expected sum of probabilities of a third word
over the included v is bounded by
$$
 (\mathbb E B-1)2^n (N-7)/(7^n-7).
$$
Markov and concentration of B give an exponentially small
fraction after division by B, simultaneously with the ordinary
corner claim. Equal inputs have probability $1/B$ given a match.

Finally the fraction of increments of weight below $n/2$
is exponentially small by the same first moment argument and
the binomial tail for a uniform ternary vector. At each changed
position, J equals the first input's U with probability
$(1-r)^2/((1-r)^2+r^2)>1/2$ independently conditional on
the pair and corner. Majority vote recovers the order. The
entropy conclusion follows by revealing the error flag and
using at most $2n\log7$ nats on error.

## Quantifying sign loss

Put $L_*=\Theta(C_7)$ and let $m(z)$ be the limiting minimum
energy base of $I+A_1+zA_2$. It exists by products.
For $0\le z\le1/6$ we have
$$
 m(z)\ge (1-z)/L_*+3z/7,\qquad
 m(z)\ge 1/T+2(1+\cos(2\pi/7)/\cos(\pi/7))z/7.
$$
For the first, expand as a mixture with $I+A_1+A_2$.
With j enlarged coordinates, cover each by the seven consecutive
triples of weight one third. Each product of these cliques leaves
at most $\alpha_{n-j}$ independent messages. Apply simplex
elimination before averaging. For the second, lower the coefficient
of $A_1$ to $u+z\cos(2\pi/7)/\cos(\pi/7)$. It is below one and
sets the frequency-three eigenvalue to zero. Frequency one and
two stay positive by the cosine formula (it suffices to check
both endpoints since the eigenvalues are affine). Keep only the
constant mode. Testing a fixed maximum code, taking $z\downarrow0$
and then increasing its length gives $\lim_{z\downarrow0}m(z)=1/L_*$.
A converse using this limit must survive vanishing leakage.

## What an individual channel can measure

Write $s=1+2u$, $P=I+uA_1$, $c=\cos(\pi/7)$ and $L_0=I-A_1/2$.
For the single experiment define $B=2s R_{r,t}R_{r,t}^\top$.
Expanding the bit probabilities gives
$$
 B=s[(1-r)I+rA_1/2]^2+str^2(2I-A_2)/4 .
$$
Here $str^2$ denotes $s\cdot t\cdot r^2$. Direct substitution yields
$$
 P+\kappa L_0-B=\frac{s^2r^2(1-t)}{4u^2}(P-P^2/s)\succeq0,\quad
 \kappa=\frac{s[(1-(1+c)r)^2+t(1-c^2)r^2]}{1+c}.
$$
At fixed t this price is minimized at $r=1/(1+c+t(1-c))$.

At each site allow a fresh choice of r,t and of the next unused
site after seeing the previous reports, with $\kappa\le k$.
Then the collision matrix of the full transcript multiplied by
$(2s)^n$ is bounded in PSD order by $(P+kL_0)^{\otimes n}$.
Induct backwards, multiplying each continuation by the outer
product of its local likelihood column on the queried coordinate.
The bound on unqueried sites is common to all branches. On a
uniform separated code of size M the log collision probability
relative to uniform transcripts is at most
$$
 \log(T^n/M)+n\log(1+k).
$$
For $0\le k\le 2u$ the same bound with an additional $o(1)$
holds for the linear example with $M=N$, by entrywise comparison
to $(1+k)P$ and the soft sum. The individual collision estimate
therefore misses the extensive hard entropy seen by the opposite
experiment. The open task is to bound the matched law itself.

[Exact checks](../checks/opposite_bits.py) · [Review](../phase3_audit/REVIEW.md#g281--opposite-bits)

## Testing the far mass without reading the second word

In the calibrated perfect-sign experiment, with r the smaller
root and fixed orientation, retain only the first input X and
the common report. Write U for the first corner bits recovered
as $W+J-X$ modulo seven. Define
$$
 b=\frac{(1-r)^2}{(1-r)^2+r^2},\qquad
 d_*=\frac{\mathbb E\,\#\{i:J_i=U_i\}-n/2}{b-1/2},
 \qquad R=H(U|X)-(n-d_*)\log2.
$$
All quantities use the law conditional on matching. Then with
$g(v)=h_2(v)+v\log2$,
$$
 0\le R\le J(p)\le n g(\min\{2/3,4R/n\}).
$$
Indeed $d_*$ is the expected distance by the vote calculation.
Given both words, U has independent fair bits on equal sites
and forced bits elsewhere, hence $R=I(Y;U|X)$.
Expand this information in Y coordinates, retaining just $U_i$
in each term. Given X and earlier Y symbols, the conditional
distribution of $Y_i-X_i$ is a ternary vector q. The three
conditional laws of $U_i$ have Bernoulli parameters $0,1/2,1$.
Pinsker bounds this information below by twice the variance of
the parameter, at least $(1-\sum q_j^2)/4\ge(1-\max q_j)/4$.
Encoding the most likely choice versus the two alternatives
bounds the conditional entropy by $g(1-\max q_j)$. Sum and use
concavity. This uses no independence of the increments themselves.

In particular for any sequence with $H(p)/n\to\log T$ and
vanishing normalized surprisal deviation, vanishing $R/n$ is
equivalent to vanishing capped mass at every fixed positive
exponent in the [far-pair test](ADAPTIVE_GAIN.md#a-test-using-only-far-pairs).
It would prove equality. Conversely equality supplies such laws
by uniform codes. A uniform positive lower bound for $R/n$
near that entropy, with the same deviation condition, would
give strictness. The calibration still requires solving the
finite scaling problem. No assumption on the rarity of observing
a match can replace this conditional estimate.
