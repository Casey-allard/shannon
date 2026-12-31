# Two thresholds for the same erasures

Use the [translated tree](PREFIX_NOISE.md) of a fixed separated
base of length d and rate $R>1$, uniform leaf X, $n=md$.
Let Y add independent fair bits to X modulo seven. Reveal the
sites A with independent probability r. Set $B=\log(7/2)$,
$r_*=\log R/B$, and condition throughout on the chosen tree unless
averaging it explicitly. Write
$$
 F_A=7^{|A|}\sum_y p_{Y_A}(y)^2,\quad
 G_A=D_{\rm KL}(Y_A\Vert U_A),\quad
 f_n(r)=\mathbb E_A G_A .
$$
The [EXIT area method](https://arxiv.org/abs/1505.05831)
suggests studying the derivative. Here the outputs at revealed
sites still contain additive noise. We compute the transition
without assuming coordinate symmetry.

## Typical masks and the critical window

At block boundaries t put $S_t=B|A\cap[t]|-t\log R$ and
$W=\max_{t=0,d,\ldots,n} S_t$. For every tree,
$$
 W\le G_A\le\log F_A .
$$
Indeed the revealed prefix has at most
$R^t2^{|A\cap[t]|}$ possible outputs. Use marginalization and
Jensen. With probability tending to one over translations,
simultaneously for every A,
$$
 \log F_A\le W+O_d(\log(n+1)).
$$
Apply the order-two prefix noise estimate to all $2^n$ masks,
with uniform seven-letter noise on omitted sites. In the Bernstein
union bound there replace the factor 2 inside the logarithm by
2n. There are $m 2^n 7^n$ stage, mask and output triples,
giving failure probability at most $1/(2n)$. The prefix
maximum on every noise path is exactly $e^W$.

Differentiate the independent inclusion polynomial, with
$A_{-i}$ drawn on sites other than i. Then
$$
 f'_n(r)=\sum_i\big(\log7-H(Y_i\mid Y_{A_{-i}},A_{-i})\big).
$$
Conditioning shows convexity and each term lies in $[0,B]$.
The integral of the derivative is $n(B-\log R)$ because
separation makes the full bit boxes disjoint. The law of large
numbers for the prefix walk gives $f_n(r)/n\to(Br-\log R)_+$
on any sequence of good trees. Convexity gives derivative limits
zero below and B above the transition after division by n
(also at the endpoints by the slope bounds).

Continue on any such sequence of good trees, including for
the posterior conclusions below. For fixed real h,
$$
 \frac{f_n(r_*+h/\sqrt n)}{\sqrt n}
 \longrightarrow B\,\mathbb E\max_{0\le x\le1}
 \{\sqrt{r_*(1-r_*)}\,\mathcal B(x)+hx\}.
$$
Here $\mathcal B$ is standard Brownian motion. Apply the
functional central limit theorem at $r_*$ using common uniforms
to change the density. The centered difference of partial sums
has maximal second moment $O_h(\sqrt n)$ by the martingale
maximal inequality, negligible after scaling. The same inequality
for the original walk gives uniform integrability. Rounding to
block boundaries costs at most Bd. The limit has derivative B
times the expected maximizing time by almost sure uniqueness
and bounded difference quotients. Convex secant bounds therefore
give this limit for $f'_n(r_*+h/\sqrt n)/n$. At h zero the answer
is $B/2$ by time reversal and sign symmetry.

Below the transition a random site's posterior input given the
other revealed outputs approaches uniform in mean total variation.
Above it the posterior approaches the set of point masses.
Indeed the output divergence is continuous on the input simplex.
Its minimum occurs only at uniform input since averaging a cyclic
shift with the identity is invertible on an odd cycle. Its maximum
requires a single input by strict concavity of entropy and distinct
shifted bit laws. Compactness then gives both conclusions.

## Fixed slack and the mean collision

For each A,
$$
 \mathbb E_{\rm tree} F_A\le e^{Bd}\sum_t e^{S_t}.
$$
Two paths agreeing through t cost at most $R^{-t}$ in probability.
Their shared sites contribute $e^{B|A\cap[t]|}$ to the normalized
collision, the differing block contributes at most $e^{Bd}$,
and subsequent independent translations average to one. Include
equal paths at t equal to n. Below $r_*$ the expected KL over
trees and masks is $O_{d,r}(1)$. Apply Jensen to the logarithm
over trees and bound $\log\sum_t e^{S_t}$ by
$\lambda^{-1}\log\sum_t e^{\lambda S_t}$. For small
$0<\lambda<1$ the block exponential moment is less than one
by negative drift, so Jensen over masks gives a bounded geometric
sum. Above $r_*$ subtract $S_n$ and reverse the increments.
The same proof bounds the mean of $G_A-S_n=H(X\mid Y_A)$
for fixed A averaged over A and trees. By convexity at any fixed
interior slack the corresponding mean total slope defect is
bounded too, using a secant halfway toward the transition.

In contrast, averaging F itself over masks uses the one-site
kernel $(1-r)J+r(7/2)(I+A_{C_7}/2)$. This follows by counting
overlap of two bit boxes. Its diagonal is $1+5r/2$. Thus the
joint mean of F over masks and trees is bounded below the
threshold $r_2=(R-1)/(5/2)$ by the preceding pair estimate,
and grows exponentially above it by the diagonal. At $r_2$
it has order m by [many cuts](MANY_MASK_CUTS.md) and the same
pair estimate. The proof applies since the bit kernel is a
normalized Gram matrix (substitute T equal to 7/2 and u equal to 1/2) dominating J with adjacent entry $7/4>1$.
Strict concavity of log gives $r_2<r_*$. In between, typical
logarithmic cost stays bounded in mean while the mean collision
grows exponentially. A sharp entropy transition alone cannot
supply a lower bound on the base rate deficit.
