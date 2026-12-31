# A single unweighted graph for a slope interval

Write $T,L,\beta,B=41/61$ as in [the interior theorem](INTERIOR_SLOPE.md).
Use $G=C_7$, $F_b=g-be$ and
$a_{y,b}(j)=(6\sqrt{y_jy_{j+1}})^b/3$ from [SHORTEST](SHORTEST.md).
Put $P(b)=\sup_{n\ge1,p} F_b(p)/n$, so $P\ge0$ by triples.
Use $.64\le b<\beta$, $s=3(7/6)^b$, $h=\log(T/s)=(\beta-b)L$.
The floor domain Y consists of seven-letter probability laws with
all entries at least .01.

**Theorem.** Take any integer k with $320\le kh\le321$.
Construct a graph U by replacing each word x in $G^{\boxtimes k}$
by an independent set of size
$$
 \ell(x)=\lfloor D W(x)\rfloor,\qquad
 D=\lceil s^k\rceil,\qquad
 W(x)=\max_{y\in Y}\prod_{i=1}^k a_{y,b}(x_i).
$$
Join two sets completely exactly when their base words are adjacent.
Then
$$
 P((b+\beta)/2)>0
 \quad\Longrightarrow\quad\Theta(U)>2^{156}D
 \quad\Longrightarrow\quad P(b)>0. \tag{1}
$$
Both positive implications yield actual finite codes. In particular
a proof of $\Theta(U)\le2^{156}D$ for even one such b implies
$\Theta(G)<T$ by G271. Excesses for b approaching $\beta$ imply
$\Theta(G)=T$. A fixed b does not decide the limiting question.
Computing $\Theta(U)$ remains an unbounded-length problem.
The graph is extremely large. This is a structured proof target,
not a proposal to enumerate its words.

The dependence on precision is $k=O(1/(\beta-b))$. Rounding
the marginal independently at each site and then charging for a
list of possible parameters would add a logarithmic factor in
this argument. We avoid it by retaining the entropy cost of using
an atypical parameter. The constants are conservative.

## The graph and physical codes

Uniform y gives $W\ge s^{-k}$, so $DW/2\le\ell\le DW$.
The ordinary Lovász bound here is necessarily loose. U contains
at least $D/(2s^k)$ clones of every word. The uniform subgraph
with the minimum clone count is the strong product with an
edgeless graph. Monotonicity and multiplicativity therefore give
$\vartheta(U)/(2^{156}D)\ge e^{320}/2^{157}>e^{211}$.

If u is the empirical distribution of the word after fair output
noise, then
$$
 \log W=-k\log3+bk(\log6+\max_{y\in Y}\sum_j u_j\log y_j).
$$
A maximizer has $y_j=\max(.01,c u_j)$ with c chosen to normalize,
by the first derivative on the free coordinates. The graph can be
specified by the histogram alone for multiplicities. Adjacency
still uses the actual words. For rational b the floors can be
checked by integer powers.

In a strong power of U, choose independently one uniform clone
per (block position, base word), shared across all messages.
Retain only words using selected clones. Their projection is
injective and separated, since equal letters now use the same
clone. Give each projected word weight equal to the product of
its clone counts. Its retention probability cancels this weight,
so some selection has weight at least the original cardinality.
Conversely lift a separated base code with all clone choices.
Thus independence equals the maximum product-weight sum.
Directly projecting before selection can fail when different
clones at a shared letter supply the only separation.
No homogeneity of an arbitrary spectral point is assumed.

If $P(b)>0$, the supremum is unchanged when taking
$\log Z_b(S,y)/n$ over separated codes and $y_i\in Y$. Indeed
[SHORTEST](SHORTEST.md) bounds this expression above by the
pressure. For the other direction round conflicts, use actual
marginals, delete any low site and reoptimize as in G273.
More explicitly, conflict rounding gives a separated law of
at least the original F. Its actual parameters give $\log Z\ge F$
by Gibbs. At a low site the deletion lemma gives $Z'\ge Z/A$
with $A\le1$. Normalizing the remaining weights gives a law with
$F'\ge\log Z'$. Repeating preserves at least the full original
numerator while length can only decrease. The same proof works with a different exponent in the
stated range.

Repeat a physical length-n weighted code k times. Permute the
coordinates to bring the k copies of each site together. The n
blocks thus have weight product at least $(D/2)^n$ times the
original k-copy weight. Summing and taking roots gives
$$
 \log(\Theta(U)/D)\ge kP(b)-\log2\quad(P(b)>0). \tag{2}
$$
For $b'=(b+\beta)/2$, a positive $F_{b'}$ gives a separated
interior law by deletion. Equation (1) of G273 and $F_{b'}>0$
imply $e/n>L(B-\beta)/(B-b')$. Therefore
$$
 P(b)>(b'-b)L(B-\beta)/(B-b')>.37 h .
$$
Use $B-\beta>B-.653$ and $\beta-b<.013$. Now (2) gives the
first implication in (1).

## The cost of varying y

For a separated code with positive weighted sum and parameters
$z_i\in Y$, normalize the word weights to a probability law.
Let $\mu_i$ be its actual fair output marginals and let u now
denote the uniform seven-letter law. We claim
$$
 \log Z_b \le nh-\tfrac1{2000}\sum_i\|z_i-u\|_2^2. \tag{3}
$$
By Gibbs and [G271](OUTPUT_SLOPE.md) (6), the left side is at most
$nh-\sum_i[D_i(\mu_i)+bD(\mu_i\Vert z_i)]$ where $D_i$ is
G271's nonnegative coverage deficit. Here we used $e\le nL$.
At one site write $c$ for the maximizing coverage vector in G271,
$t=\min c_j$, and $q=1/(1-\beta)$.

* For $t\ge.16$, the proof of [G273](INTERIOR_SLOPE.md) gives
$\sum c_j^{61/20}\le7(2T/7)^{61/20}$ even without a marginal
floor. Hence $D_i(\mu)\ge(B-\beta)D(\mu\Vert u)$ by subtracting
the two entropy brackets evaluated at this same c. Pinsker and
the triangle inequality give coefficient at least $(B-\beta)/4$.
* Otherwise choose j minimizing c. If $\mu_j\ge.005$, then
$w_j=t^q/6<.001$ and G271 gives
$qD_i\ge\mu_j\log(\mu_j/w_j)-\mu_j+w_j
\ge.005(\log5-1)$. This exceeds $.0005q$.
If $\mu_j<.005$, then $D(\mu\Vert z)\ge
(z_j-\mu_j)^2/(2z_j)\ge.00125$ by integrating the scalar
second derivative $1/x$ up to $z_j\ge.01$.
In either case use $\|z-u\|_2^2<1$.

This proves (3). At $\beta$ the same estimate has zero first term.

## Regrouping without charging for every type

Set $m=100\lceil\sqrt{k}\rceil$ and take the grid in Y of
denominator m. In the optimization of W keep all active floor
entries fixed. Round the rest by largest remainders, with errors
at most $1/m$ and sum unchanged. At the maximum the first-order
term vanishes on that face. The second derivative of the weighted
logarithms costs at most $bk/(2m^2\cdot.01^2)\le1/2$. Thus W is
at most $e^{1/2}$ times the maximum over the grid.

In a power of U replace these maxima by sums independently for
each block. On each resulting product interpolate (3) with the
bound by pressure, using weight $0<\lambda\le1$ on (3).
Each grid sum costs at most
$$
 \sum_z e^{-\lambda k\|z-u\|_2^2/2000}
 \le (1+200\sqrt{2000\pi/\lambda})^6.
$$
Drop the seventh square and extend each other coordinate to
the whole integer lattice after rescaling by m. For any shift
the count in a centered interval of radius r is at most $1+2r$.
Integrating the Gaussian level sets gives the displayed bound
since $m/\sqrt{k}\le200$. Taking roots yields
$$
 \log(\Theta(U)/D)\le\tfrac12+
 k[(1-\lambda)P(b)+\lambda h]+
 6\log(1+200\sqrt{2000\pi/\lambda}). \tag{4}
$$
At $\lambda=1/8$ and $P(b)=0$ this is below $156\log2$.
Conversely a finite code above the threshold forces a grid tuple
violating the bound $\log Z_b\le0$, since otherwise the very
same interpolation applies to that code. Normalizing those
physical weights and applying G273 completes (1).

For any k, letting $\lambda=1/k$ gives pressure approximation
with additive error $O((1+\log k)/k)$ after dividing by k and
clipping at zero. The fixed $\lambda$ test works at smaller k
near criticality because (3) pays for the grid.

## Vertex count

For $z\in Y$, AM-GM gives $\sum_j a_z(j)\le
(6^b/3)\sum z_j^b$. The second derivative of $x^b$ on $(0,1]$
is at most $-b(1-b)$, hence
$\sum a_z\le(7/s)\exp[-\|z-u\|_2^2/2000]$
using $b(1-b)/(2\cdot7^{1-b})>1/2000$.
Use the same rounded grid, sum the products over words, and
use $D\le2s^k$. Then
$$
 7^k\le |V(U)|\le 2e^{1/2}(1+200\sqrt{2000\pi})^6\,7^k.
$$
The ratio bound is independent of k. The graph still has
exponentially many vertices.
