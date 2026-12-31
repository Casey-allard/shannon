# Optimal path colorings can carry full cycle capacity in every class

Let q be odd and at least five, $b=(q-1)/2$, and $P_q$
the path obtained by opening the cycle between 0 and $2b$.
Use strong powers throughout. A proper coloring of $P_q^r$
needs at least $2^r$ colors by the product of edges, and
coordinate parities suffice. Write
$$
 J_r=\max_{\text{proper }2^r\text{-colorings }c}
          \min_{\text{colors }i} \alpha(C_q^r[c^{-1}(i)]).
$$
Then
$$
 \boxed{\lim_{r\to\infty} J_r^{1/r}=\Theta(C_q).}
$$
The same limit holds if we replace the minimum by the average
or maximum. The parity coloring itself gives $b^r$ for every
class, since the odd symbols are independent and the even
symbols induce just one edge and isolates. The latter graph
has an independent set of size b and a partition into b cliques.

## Construction with exact finite cost

Fix any separated code $A\subseteq C_q^m$. For binary shifts
$v\in\{0,1\}^m$ the translates $A+v$ are disjoint. Indeed,
$a+v=a'+v'$ implies $a-a'$ has all coordinates in
$\{0,\pm1\}$, forcing $a=a'$ and $v=v'$. Let f return the
unique shift on this union and zero elsewhere. Let
$g(x)_i=\lfloor x_i/2\rfloor\bmod2$ on standard representatives,
and let $\pi$ be coordinate parity. All sums inside colors are XOR.

Write $r=km+s$, $k\ge2$, $0\le s<m$. Split a word into k
m-blocks $x_1,\ldots,x_k$ and an s-letter tail. Color it by
$$
 c_j=\pi(x_j)\oplus f(x_{j+1})\quad (1\le j<k-1),\qquad
 c_{k-1}=\pi(x_{k-1})\oplus g(x_k),\qquad c_k=\pi(x_k)
$$
and the tail parity. Distinct path-confusable words differ in
parity in their **last differing block** and agree later. They
therefore receive different colors.

Fix any desired color. Choose $x_1\in A$ freely and for
$1\le j<k-1$ take
$$
 x_{j+1}\in A+(\pi(x_j)\oplus c_j).
$$
Use the terminal word $x_k=c_k+2(\pi(x_{k-1})\oplus c_{k-1})$
with ordinary integer operations outside XOR. Its coordinates
lie between 0 and 3. This enforces every prescribed color.
In the tail choose any of b mutually separated symbols of each
required parity. Two distinct selected words are separated on
the cycle by their **first differing block**, since there they
use the same translate of A, or they first differ in the tail.
The terminal word is determined by the previous block.

Consequently $J_r\ge |A|^{k-1}b^s$. First let r tend to infinity
for fixed m and A, then take the supremum of $|A|^{1/m}$.
Every class has cycle independence number at most $\alpha(C_q^r)$,
proving all three limits. In particular the equivalence holds
even restricting to this form of coloring with arbitrary f.
One can also take $m=\lfloor\sqrt r\rfloor$ and optimal bases
to obtain an explicit sublinear dependence on future coordinates.

## All pairs of opposite parity

There is an additional exact restriction on any optimal path
coloring. Each class meets every product of adjacent edges once.
The incidence vector of any even-odd pair is an alternating sum
of the consecutive edge vectors along the path between them,
starting and ending with a plus sign. The coefficients sum to
one. By multilinearity, the class meets **every** product of
even-odd pairs once. Conversely this property for all classes
implies properness. Thus the coloring also works on the strong
power of the complete bipartite graph between the two parities.
The result above allows full cycle rate under this additional
simultaneous separation and exact completion requirement.

## Consequence for closing paths

In the [balanced relaxation](PATH_SPLIT.md) on five or seven
letters take $\delta>0$ and $B(\delta)\le\Phi_q(L)$.
Use the product of the coloring above and an asymptotically
optimal coloring on the remaining cycle suffix. The number
of colors is unchanged in exponential rate. Use the balanced
prefix pool construction and trim each color to equal size.
This attains rate $B(\delta)$ before closing. Keep $J_r$
cycle-separated path words per path color using a maximizing
coloring (or the same rate via the triangular construction).
Distinct suffix colors already separate via their disjoint
prefix sets. Within a color the cycle suffix separates different
cycle words and the retained path words separate different path
words. Thus the retained fraction has r-th root tending to
$2\Theta/q$. The repaired rate is
$$
 B(\delta)(2\Theta/q)^\delta=\Theta.
$$
No repair of an initial code of this rate can have a larger
limiting retention base, by the unrestricted capacity bound.
This is the best attainable retention among such initial families.
The [worst-case guarantee](PATH_SPLIT.md#restoring-all-deleted-edges-by-pruning)
is smaller. The retained fibers need not remain balanced.

The construction imports an arbitrary input code. Using it
with optimal input codes proves equivalence only. To improve
the lower bound one needs a separated subset larger in rate
than what the input construction supplies. For a converse it
suffices to bound one poorly performing color for **every**
choice of the maps, including those encoding arbitrary bases.

## Small counterexamples that motivated the construction

A direct geometric proof of a parity ceiling fails even in
two dimensions. On the five-letter path one transversal of the
edge products is
$\{00,34,02,22,20,14,42,40\}$. Index the four edges by their
left endpoint. Each symbol covers its incident indices.
If the singleton index of each boundary symbol is expanded to
$\{0,3\}$, words 00 and 34 overlap at index pair $(3,3)$,
although they are separated in the cycle. This does not by
itself refute the proposed size bound.

Here is a size counterexample for all odd $q=2b+1\ge5$.
Set $m=2b$. In the parity coloring of triples flip the wildcard
bit on four lines
$$
 (*,0,0),\quad (*,0,m),\quad (0,m,*),\quad(m,m,*).
$$
Every product of path edges meets at most one line, and then
in an edge whose colors are swapped. Thus it still sees every
color exactly once. In class 000 start with the cube of
positive even symbols. Remove both $(*,m,m)$ and $(m,m,*)$
from this cube and insert
$$
 (0,m,1),\quad (i,0,m)\ (i=1,3,\ldots,m-3),\quad
 (m-1,0,0),\quad (m,m,j)\ (j=3,5,\ldots,m-1).
$$
All inserted points have color 000 and only removed points of
the cube could conflict with them, by the two fixed coordinates
of each line. Within each line the odd symbols are separated.
For pairs of lines in displayed order the separating coordinates
are respectively $3,1,3,1,1,3$ for pairs $12,13,14,23,24,34$.
This gives $b^3-(2b-1)+2b=b^3+1$ words. For the seven other
classes take products of all odds for bit one and positive evens
for bit zero, except that class 001 uses the evens below m in
its middle coordinate. They avoid all switches and have size
$b^3$. Thus even the average can strictly improve over parity.

[Finite replay](../checks/triangular_colors.py) checks the
switches, color memberships, separation and all path edge
products for five and seven, and tests both directions of the
three-block construction on the pentagon diagonal code and
a three-letter independent set in the heptagon.

## A single recursive branching constraint suffices

Read words in reverse. Say that a parity tree allows at each
node one parity of children, chosen as a function of the exact
prefix so far. It need not use all those children. Let $F_n(k)$
be the largest size of a cycle-separated code covered by k such
trees, allowing empty trees. Each triangular color is one parity
tree in this order. Conversely a single tree extends to an
optimal coloring class by XORing each parity with the parity
prescribed at that node, completing unvisited nodes arbitrarily.
First difference proves properness on the path.
Therefore $F_n(1)^{1/n}\to\Theta$.

This differs from the [ordered tree](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ORDERED_TREE.md)
where separation is required at the first difference. Here a
first difference of 0 versus $2b$ leaves a genuine obligation
to separate later. In fact
$$
 F_{n+1}(1)=(b-1)F_n(1)+F_n(2),\qquad F_0(k)=1\ (k\ge1).
$$
An odd root gives $bF_n(1)$. An even root gives $b-1$
isolated symbols and two adjacent endpoints. The endpoint
suffix sets must be disjoint with separated union and can
realize any two-tree code by assigning each word to one
covering tree. This attains the displayed expression, which
dominates the odd choice. In particular $F_1(1)=b$ and
$F_2(1)=b^2$ since $F_1(2)=b$. The switched example achieves
$b^3+1$ in one tree by reading the middle symbol first.
Indeed on the selected subset in order $(y,x,z)$, y is even,
x is odd exactly at $y=0$, and z is odd exactly when
$y=m$ and $x\in\{0,m\}$. This proves the strict increase
starts in dimension three for single trees.

The quantity requiring control is now explicit. For
$\rho_n=F_n(2)/F_n(1)$ we have
$$
 \log\Theta=\lim_{N\to\infty}\frac1N
 \sum_{n=0}^{N-1}\log(b-1+\rho_n).
$$
In particular an eventual uniform bound
$\rho_n\le T-b+1-\varepsilon$ implies strictness. Reaching or
exceeding $T-b+1-o(1)$ for every sufficiently large n implies
equality. Neither condition is asserted necessary, and no
convergence of the individual ratios is assumed.

### Two roots

Let $M_n$ maximize $\sum_i |S_i|$ over q suffix sets, each a
separated single-tree code of length n, with adjacent sets
around the cycle disjoint and completely separated. Then
$$
 F_{n+1}(2)=\max\{(b-1)F_n(2)+F_n(4),\ M_n\}.
$$
Two even roots give the first expression by assigning any
four-tree union across the two endpoints, two trees per
endpoint. Two odd roots yield $b F_n(2)$ and cannot improve
this. A mixed pair gives exactly $M_n$. Summing adjacent
inequalities yields $2 M_n\le q F_n(2)$. The coefficient $q/2$
is too large for a converse at T. This test only counts each
edge separately. It omits that each $S_i$ must serve both
incident edges with the very same words.

On the pentagon at n equal to one, the five words
$(i,2i\bmod 5)$ give $M_1=5$ and attain this edge bound.
The same examples show $F_2(2)/F_2(1)=5/4>\sqrt5-1$.
A small-length ratio can therefore exceed its putative
asymptotic target. No inference about eventual alternation
between the two branches follows from these examples.

## A necessary mixed-root test with many trees

Let $D_n(k)$ denote either $F_n(k)$ or the maximum induced theta
of a union of $k$ parity trees. Put $D_n(0)=0$. For theta, a
clique of prefix letters reduces to the suffix union because
repeated suffixes are adjacent true twins. Keep one copy to
obtain the lower bound, and copy its orthonormal representation
to all twins for the upper bound. This is the mechanism of
[W14.0](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen6/wild/gen6_proposal.md)
with the clique on the prefix side. It gives the same one-tree
recursion by additivity over disconnected components.

The one-tree rate $R$ exists by concatenation and satisfies
$\Theta(C_7)\le R\le T=\vartheta(C_7)$, with equality on the
left for $F$. A strict upper bound for the induced one-tree rate
would therefore suffice without any additional covering lemma.

Fix $g=1/4$ and put
$$
 A_n=\max_{k\ge1}D_n(k)/k^g.
$$
The maximum exists since $D_n(k)\le T^n$.
Subadditivity gives $D_n(k)\le kD_n(1)$, hence
$D_n(1)\le A_n\le T^{n(1-g)}D_n(1)^g$.
In particular $R=T$ iff $A_n^{1/n}\to T$.

Assume $R=T$. Along an unbounded sequence of lengths,
$A_{n+1}/A_n\ge T-o(1)$, since an eventual fixed deficit would
compound. Choose a maximizing tuple at each such $n+1$.
Its tree count $k$ has $\log k=o(n)$ by $A_{n+1}k^g\le T^{n+1}$.
Write $p$ for the fraction of even roots, assigning empty trees
arbitrarily. Let $U$ be the union and $V$ its independence
number or theta, respectively. Then
$$
\frac{V}{k^g A_n}\le
\min\left\{3+\tfrac12(2p)^g,\ 2+(2p)^g+(1-p)^g\right\}.
$$
Indeed six mixed-parity edges of the cycle each use at most
$k$ suffix trees and the wrap edge uses at most $2pk$.
Sum their bounds and divide by two. For theta the fractional
cover is valid by restricting a maximizing theta-body point
to each edge fiber. Explicitly, with unit vectors orthogonal
on edges and a common unit handle, the sum of squared overlaps
on each restriction is at most its theta. Each word occurs twice.
For the second bound use edges 60, 12 and 45 and singleton 3.
It follows that
$$
p\ge \tfrac12[2(T-3)]^4-o(1),\qquad
1-p\ge (T-2-2^{1/4})^4-o(1).
$$

Thus it suffices to prove a uniform contraction below $T$ for
the displayed normalized value along all sequences with
$\log k=o(n)$ and both fractions above half these positive
thresholds. This is a sufficient condition. The rate alone does not bound
each successive ratio. At $p=1/2$ the fractional edge test allows $7/2$.
On five it allows $5/2$ and the known theta rate is attained.
The missing step must use compatibility across edges.
