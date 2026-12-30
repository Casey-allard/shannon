# A sharp law for choosing positions on the fly

[Reading order](READING_ORDER.md) exposed a short tag that lets a
reader find an inefficient set of coordinates. [Peak masks](PEAK_MASKS.md)
used the same block positions at all nodes. We drop both assumptions.
Every branch chooses where to put its next block. The ordinary
zero-error decoder sees the whole word, with no side channel.

Use natural logs, $C=\log\Theta(C_7)$ and $L=\log(7/2)$. A reader
on a uniform codeword X queries k distinct coordinates, possibly
choosing each from previous answers. Answers are $Y=X+$ independent
fair bits modulo seven. Let S be the final unordered mask, and V the
transcript including any independent reader randomness.

**One sequence** of separated codes of rate C satisfies
$$
 I(X;V)=\min(kL,nC)+o(n)
 \qquad\text{whenever } I(X;S)=o(n).
$$
The reader knows the code. No budget or menu is fixed in advance.
For $k/n\to t<C/L$ there is a quantitative inequality
$$
 I(X;V)\ge kL-I(X;S)/\lambda-o(n) \tag{1}
$$
for every fixed $\lambda>0$ satisfying
$$
 \lambda(L-C)\le C,\qquad 1-t+t e^{\lambda L}\le e^{\lambda C}. \tag{2}
$$
The penalty is sharp on these trees for small positive t. We give
a matching moment formula for the whole tree class and a criterion
for the **unrestricted** capacity below. These results do not compute C.

## Objects and two simultaneous counts

Let $n=d^2$. Each node offers B choices of d letters forming a
separated code, with $r=(\log B)/d\to C$. It assigns those letters
to an ordered tuple of d unused positions, specified before the
choice at that node. Each leaf has mass $B^{-d}$. Different leaves
are separated at their first divergence. For existence, independently
at each node choose a uniform ordered tuple among remaining positions
and a fresh uniform translate of a fixed maximum d-code.

Fix S and write $q_j$ for the number of S positions visited in block
j of a path, $b_j=\sum_{\ell\le j}q_\ell$, and
$$
 W(X,S)=\max_{0\le j\le d}(Lb_j-rjd).
$$
There are at most $(d+1)^d=\exp(o(n))$ possible count strings.
For each S and string fix a reading y on S. Let $N_j$ count compatible
j-prefixes matching the counts through j, and $f_j$ be the fraction
of **all** j-prefixes matching the counts without any reading condition.
Both start at one. Simultaneously for all choices we can ensure
$$
 N_j\le 2B e^{-Lq_j}N_{j-1}+5nB,\qquad
 f_j\le 2p_j f_{j-1}+5nB^{1-j}. \tag{3}
$$
Here $p_j$ is the hypergeometric probability of $q_j$ hits when
sampling d among $n-(j-1)d$ with $k-b_{j-1}$ marked. Use feasible
strings only. Conditional on earlier levels, the contributions to
$N_j/B$ across eligible parents are independent in [0,1] with means
at most $e^{-Lq_j}$ by uniform translation. For $B^{j-1}f_j$
they are indicators of the required count with means $p_j$.
For either sum Z the conditional exponential moment at one is at most
$\exp((e-1)\mathbb EZ)$ using the conditional mean. The chance of
exceeding twice that mean plus $5n$ is at most $e^{-5n}$.
There are at most $8^n$ masks with readings and subexponentially
many count strings and stages. This proves simultaneous existence.

Put $\mu=B^d e^{-Lk}$, the mean list under uniform readings.
The first recurrence by multiplication by $\exp(Lb_j-rjd)$ gives
$$
 N_d/\mu\le \exp(W+o(n)). \tag{4}
$$
Indeed the error factor is at most $2^d(1+5nB)$. The other recurrence
gives for every j
$$
 f_j\le \exp(o(n))\sum_{i=0}^j
 e^{-rid}\prod_{\ell=i+1}^j p_\ell. \tag{5}
$$
The term $i=0$ is the initial mass. Later terms account for small
populations where a relative concentration bound fails.

## Exact moment exponent for this class

For a fixed mask, write $N(y)$ for the whole list and put
$$
 \Gamma_\lambda(S)=7^{-k}\sum_y (N(y)/\mu)^{1+\lambda}.
$$
For $0\le i\le j\le d$ set $b=\min(id,k)$. Let Z count the hits in
$(j-i)d$ draws without replacement from $n-id$ positions with
$k-b$ hits (zero for an empty sample). Define
$$
 P=\max_{i\le j} e^{-rid+\lambda(Lb-rjd)}
 \mathbb E e^{\lambda LZ}.
$$
For every fixed $\lambda>0$ the designed tree satisfies
$$
 \max_{|S|=k}\Gamma_\lambda(S)=P\exp(o(n)). \tag{6}
$$
The lower direction holds on **every** such tree, including different
node codes and position rules, at the same B.

For the upper bound split N by count strings. Convexity costs at most
$(d+1)^{\lambda d}$. Bound the power $\lambda$ for each class by (4)
and use $\mathbb E_y N_d/\mu=f_d$ for the remaining power. Thus
$$
 \Gamma_\lambda(S)\le e^{o(n)}\mathbb E_X e^{\lambda W(X,S)}
 \le e^{o(n)}P. \tag{7}
$$
For the second inequality replace the maximum by a sum over j
after exponentiating. Apply (5) to the count strings through j.
At a term i, enumerate the subexponentially many initial histories
through i. The remaining product of probabilities gives exactly a
sample without replacement given $b_i$ early hits. The total hit
count through j is stochastically increasing in $b_i$. Moving a hit
from the remaining population into the prefix increases the prefix
by one and removes at most one sampled hit under the natural coupling.
Thus $b_i=b$ is worst. This proves (7).

Conversely fix one i-prefix. Include as many of its sites as possible
in S, then choose the remaining sites uniformly from outside it.
For each z restrict to this subtree and to paths with z hits between
i and j. Write p for their mass under the original uniform law.
There are $p B^j$ retained j-prefixes. Each fixes $b+z$ masked
letters, so their union of possible readings has uniform measure at
most $p\exp(rjd-L(b+z))$. The true probability on this union is at
least p. Jensen gives
$\Gamma_\lambda(S)\ge p\exp(\lambda(L(b+z)-rjd))$
for each z, also trivially for zero mass. Over masks,
$\mathbb E p=B^{-i}\Pr(Z=z)$ by conditioning on each path.
Sum over z and divide by at most $n+1$ to get (6).

## Consequences for the exact rate

For any fixed $0<t<1$ and $\lambda>0$, define
$$
 A(t,\lambda)=\lambda^{-1}\log(1-t+t e^{\lambda L}).
$$
For the trees in (3), $\log\max_S\Gamma_\lambda(S)=o(n)$ at
$k=\lfloor tn\rfloor$ precisely when (2) holds. For sufficiency
the remaining population after b hits has hit fraction at most
$k/n$. By [Hoeffding's comparison for sampling without replacement](https://www.cs.rpi.edu/academics/courses/spring06/random/hoefding.pdf#page=17)
the term in P is bounded by
$$
 \exp\{id[\lambda(L-r)-r]+(j-i)d\lambda[A(k/n,\lambda)-r]\}.
$$
For necessity use $i=j=\lfloor k/d\rfloor$ to test the first inequality.
For the second take $i=0$ and $jd/n\to x>0$ sufficiently small.
At every draw the conditional hit probability is at least
$t-x-o(1)$, so the exponential moment is bounded below by the
corresponding independent moment. Strict failure at t persists at
$t-x$ for small x. This necessity uses the tree lower bound alone.

There is a version involving no unknown rate in the **test**.
For $0<\lambda\le1$ take the supremum of t for which there exist
trees as above along unbounded d with any integer B and vanishing
normalized log worst moment. Then
$$
 t_*(\lambda)=\frac{\exp(\lambda C)-1}{\exp(\lambda L)-1}.
$$
Indeed $r\le C$ always, and $\lambda(L-C)\le C$ already follows
from $C\ge\log3$. At $\lambda=1$ this gives
$\Theta(C_7)=1+\tfrac52 t_*(1)$. The count tested is an ordinary
collision on the worst fixed-size projection, with no Bernoulli
averaging or prescribed number of messages. The restriction to
branching trees is essential in the lower argument. Such trees
can be built from arbitrary inner codes, which is why the resulting
threshold still characterizes the unrestricted capacity.

This identifies a concrete target. At some $t<(T-1)/(7/2-1)$
a uniform exponential collision excess on these trees implies
strictness below $T=\vartheta(C_7)$. Vanishing excess along trees
for t approaching that value proves equality. (6) warns that estimates
using only branch counts and uniform placement already attain their
optimum at each available inner rate. Improving the capacity bound
needs constraints on the inner labels or a construction of them.

## Adaptive readers

Condition on V and the realized count string. The conditional support
is included in the corresponding compatible list in (4). The count
string costs $o(n)$ bits even without knowing the mask in advance.
Consequently
$$
 H(X|V)\le nr-kL+\mathbb E W(X,S)+o(n).
$$
For each S compare the posterior of X given S to its original law
tilted by $\exp(\lambda W(X,S))$. Nonnegativity of divergence and
(7) give
$$
 \lambda\mathbb E W(X,S)\le I(X;S)+\log P+o(n).
$$
Here we used the second bound in (7), uniform over fixed masks.
This proves (1) and the matching upper bound on information follows
from fresh noise and full decoding.

For every $t<C/L$ some small positive $\lambda$ works by differentiation.
If $k/n\to t\ge C/L$, thin the final unordered S uniformly to
$\lfloor t'n\rfloor$ coordinates with $t'<C/L$. Mutual information
of this smaller set with X cannot increase. The residual support
proof uses just the smaller set and its values, even though it need
not be a causal transcript by itself. Thus V supplies at least
$t'nL-o(n)$ information for sublinear mask information. Let $t'$
increase to $C/L$. Subsequences handle varying fractions.

At the other extreme read the blocks in tree order, decoding each
whole block before querying the next. The answers give
$kC+o(n)$ information and the mask is determined by the completed
choices, so $I(X;S)\le kC+o(n)$. When $t>0$ is small enough that
(2) holds at $\lambda=C/(L-C)$, (1) forces equality in this last
estimate. Thus the constant cannot be reduced on this sequence.
Unrestricted readers defeat all trees of this form.

The estimates specialize to the pentagon with $L=\log(5/2)$ and
$C=\log(5)/2$, using products of diagonal pairs at even d. They
also apply to nonlinear separated inner codes without structural
assumptions. The 367 product supplies an explicit sequence with
$r=\log(367)/5$ on multiples of five, replacing C by r in (1) and
(2). The readout counts require the uniform two-output model and
are not asserted for general graphs.
