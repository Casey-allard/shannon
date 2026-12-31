# Reattaching the two symbols on one side

Use the [four-set identity](TERMINAL.md#exact-optimization-on-the-four-middle-sets).
The earlier corner bound counted a fixed first or last section
in isolation. It missed a competitor of the **same total length**.
The two symbols can both be put after the middle words, or both
before. There is also a comparison at longer lengths if the
record is chosen to control future growth.

Write $K_j$ for the maximum separated size with parity predictable
both ways, of rate $R=\Theta(C_7)$ by the [grid](BIDIRECTIONAL.md).
Fix $j\ge2$, $M=K_j$, $P=K_{j-1}$ and $L=K_{j-2}$. For a
maximizing quadruple use lower-case letters for sizes, with $u$
for the corner $C$. Thus
$$
 M=4a+2d+2e+u,\qquad 2a+d\le P,\qquad 2a+e\le P .
$$
These last inequalities fix one isolated endpoint.

## A matching discount in the same-length comparison

Take the bipartite graph on copies of $A$ and $D$, joining
equal or confusable middle words. Write $\nu_D$ for its maximum
matching size and $\delta_D=a-\nu_D$. Define $\nu_E,\delta_E$
likewise. Then
$$
 M\ge4a+5d+\delta_D,\qquad M\ge4a+5e+\delta_E .
$$

For the first inequality append two symbols. In each position
take the three groups $\{2\},\{4\},\{0,6\}$. Distinct product
cells separate. Each of the four cells without a wrap uses $A$.
Each of the four with exactly one wrap uses $D$, choosing the
wrap symbol to identify one of its two reverse rules. In the
double wrap take a largest separated subset of $A\cup D$. Its
size is $a+d-\nu_D$ by bipartite matching duality since within
each part the words are separated and duplicate copies conflict.
It uses at most three reverse rules. Encode them by distinct
pairs in $\{0,6\}^2$. All middle words satisfy the same forward
rule and both appended parities are constant. In reverse the
two actual symbols specify the cell and rule. Within each cell
the middle words already separate. Reversing the construction
proves the other inequality. The two middle sets need not be
disjoint.

Consequently
$$
 u\ge 3d-2e+\delta_D,\qquad u\ge3e-2d+\delta_E,
 \qquad 3u\ge M-2P+\delta_D+\delta_E .
$$
Indeed adding the first two gives $2u\ge d+e+\delta_D+\delta_E$,
and $M\le2P+d+e+u$. In particular $u\ge\max(d,e)$.

At strict records of $K_j/c^j$ for $c=3.317$,
$$
 \boxed{u>1.456163 L+(\delta_D+\delta_E)/3}
$$
since $(c^2-2c)/3=1.456163$. This improves the previous factor
1.051489. The two conflict graphs of the corner together require
deleting more than $0.456163L$ words to restore both predictions.
At least one graph has a matching larger than $0.2280815L$,
using the [complete bipartite components](TERMINAL.md#a-discrete-version-with-no-optimization-over-probabilities).

The bound without the discounts holds for every maximizing code
at such a record. Both endpoints must be even. Copying a larger
isolated section to the other one in either direction preserves
maximality and leaves the corner unchanged. Use the discounts
for the resulting quadruple.

The two physical matchings also have to share at least
$$
 \nu_D+\nu_E-a\ \ge\ a+d+e-2u
 = (M-5u)/2-a > (4.5012445 L-2.5u)
$$
vertices of $A$ at a record. In particular, either $u>1.7L$
or more than $0.2512445L$ words of $A$ are used on both sides.
If a partner in $D$ differs from the word of $A$, the first
difference must be 0 versus 6 since $A\cup D$ shares a forward
tree. For $E$ the same holds at the last difference. Equality
of words is possible and should not be counted as a wrap.

## Choosing records to test longer competitors

For any $\epsilon>0$ and large integer $N$ maximize over $i\ge0$
$$
 \log K_i-i\log R-\epsilon |i-N|.
$$
A maximizer $j$ exists since $K_i\le R^i$ by repeating a code
in independent blocks and taking the rate limit. Its distance from $N$
is $o(N)$ at fixed $\epsilon$, by comparison with $i=N$ and the
rate limit. For every integer $s\ge-j$ at this same $j$,
$$
 K_{j+s}\le K_j R^s e^{\epsilon |s|}.
$$
We may take unbounded $j$ with $\epsilon\downarrow0$ by diagonal
choice with $j\ge2$. Eventually $K_{j+s}\le M(3.318)^s$ for
**every** $s\ge0$ since $R e^\epsilon<3.318$ by the Lovász
upper bound. If $R>c$, eventually $R e^{-\epsilon}>c$ and
these are also strict records at $c$. This avoids assuming successive ratios converge.

For example, now attach two symbols at **each** end, grouping
both pairs as above. For zero, one or two wraps the numbers of
cells on a side are $4,4,1$. Use $A$ for no wraps on either
side, $D$ for wraps only on the right, $E$ only on the left,
and $C$ for wraps on both sides. The first wrap on each side
can encode the rule for that side. For the no-wrap case use
the common one-tree rule. This is valid because $E\cup C$ has
two forward rules and $D\cup C$ two reverse rules. In particular
$$
 10M-24a+15u=16a+20(d+e)+25u\le K_{j+2}.
$$
Hence at the chosen records $15u\le24a+(3.318^2-10)M$.
This is an upper constraint on the very same corner. Together
with the lower bound it is still consistent with the product
counts $a=L$, $d=e=(T-2)L$, $u=(T-2)^2L$ at $M=T^2L$ and
$P=TL$, $T=\vartheta(C_7)$, when the discounts vanish.

### Retaining all physical unions

There is a stronger table form. Index rows by the three sets
$A\cup D,E\cup C,A\cup D\cup E\cup C$ and columns by
$A\cup E,D\cup C,A\cup D\cup E\cup C$. Let $H_{rs}$ be the
largest separated size in the **intersection** of row and column,
using indices 0,1,2. For $k\ge0$ put
$$
 v_k=(2^k, k2^{k-1},3^k-2^k-k2^{k-1}).
$$
These count cells of length $k$ with zero, one and at least two
wraps. The row sets use at most one, two and three forward trees
respectively, the column sets the analogous reverse trees.
Consequently for all $k,l\ge0$
$$
 v_k H v_l^\top\le K_{j-2+k+l}\le
 M R^{k+l-2} e^{\epsilon |k+l-2|}
$$
at the chosen records. Indeed take a largest separated subset
independently in each cell pair. Use the left cell to encode
its row's forward rule by wrap choices and the right cell for
its column's reverse rule. For a given cell the assignment from
rule index to wrap choices is fixed across **all** opposite
cells. All added letters have constant parity. This proves
separation and both predictions, including when the two unions
contain common words not in the designated original set.

For $k=l=1$ equality on the left forces the leading two-by-two
submatrix to be exactly $((a,d),(e,u))$ in row order. Entries
$H_{02},H_{20}$ are $d+\delta_D,e+\delta_E$. Write
$H_{12}=u+f$, $H_{21}=u+g$, $H_{22}=u+h$. For instance $f$
counts the number of unmatched words of $E$ in a maximum
confusability matching against $C$. All three increments are
nonnegative. For $k=l=2$ the sharper pressure is
$$
 10M-24a+15u+4(\delta_D+\delta_E+f+g)+h\le (3.318)^2 M .
$$
In particular at these records if $R>c$, using $3u>M(1-2/c)$
and $M>c^2L$ gives
$$
 a>\frac{c^2}{24}\left[5(1-2/c)-(3.318^2-10)\right]L>0.447L.
$$
The table is a necessary test. It does not assert that its
entries can be chosen independently.

## A separated control for the previous deletion test

The following example addresses the smaller earlier threshold.
It satisfies the original corner size and exceeds even the new
**deletion** threshold. It makes no claim to exceed the new
size threshold or be a maximizer.

Take the two-sided lengths $j$ above with $\epsilon\to0$, now
without assuming $R>3.317$. Write $i=j-1$. From the one-end
identity choose $U,V$ with $2|U|+|V|=K_j$ in one common forward
tree, $U$ in one reverse tree and $V$ in two. Put $b=|V|$.
Let $m$ be the matching number of the reverse conflict graph
on $V$. Since deleting $m$ vertices leaves one reverse tree,
$b-m\le K_i$ and $b\ge K_j-2K_i$.

Use nine pairs $W$ given by their last symbol and allowed first
letters. At 2 use 0,2,4, at 4 use 1,3,5, at 0 use 0,2 and
at 6 use 5. This set is separated including across 0 and 6.
It has one reverse rule. Its forward conflict graph is complete
bipartite on the five even-first words $W_0$ and four odd-first
words. Take middle sets
$$
 (A,D,E,C)=(W_0\times U,W_0\times V,W\times U,W\times V).
$$
These satisfy all four constraints by concatenating the rules.
The reconstructed length $i+4$ code has size $19K_j$, hence
capacity rate, but $K_{i+4}\ge27K_j$ by appending free ternary
letters. Its corner has size $9b$. To restore both predictions
a subset of it must fix first parity and use a reverse independent
subset of $V$. The reverse rule on $V$ cannot depend on an earlier marker.
Both conditions suffice. Thus the exact number of
deletions is $9b-5(b-m)=4b+5m$.

With the actual shorter denominator $K_{i+2}$ we obtain along
this sequence
$$
 \liminf \frac{9b}{K_{i+2}}\ge\frac{9R-18}{R^2}>1.066,
 \qquad
 \liminf \frac{4b+5m}{K_{i+2}}\ge\frac{9R-23}{R^2}>0.595.
$$
Indeed $K_i\le K_j e^\epsilon/R$ and
$K_{i+2}\le K_j R e^\epsilon$. Both functions increase over the
[known interval](OCEAN_HULL.md), so use $3.258<R<3.318$.
This argument requires no convergence of consecutive ratios.
It illustrates why the next test should retain actual maximizing
sections and their simultaneous constraints.

For the pentagon there is only one isolated even letter. The
same attachment gives $M\ge a+3d+\delta_D$ and its reflection.
At rate $\sqrt5$ the limiting corner lower coefficient from
$(M-P)/2$ is $(5-\sqrt5)/2>1$. A forced excess alone is thus
consistent with equality. The construction imposes no linearity
assumption on keyed products and uses no multiplicativity assertion
for W32.3 or the Haemers graph.

[Finite checks](../checks/reattach.py) cover the control, rational
constants and the cell construction. The rate arguments are analytic.

## Why the normalization by the ambient optimum matters

Even the entire table can realize the product ratios internally.
Fix a rational $1<x\le2$ and integers $p\ge q>0$ with
$x=(p+q)/p$. Form a left marker set $W$ of words consisting
of a first letter 0 or 3 followed by a unique even string in
$\{0,2,4\}^t$. Give 0 exactly $p$ strings and 3 exactly $q$,
all distinct, with $3^t\ge p+q$. Call the 0 part $W_0$. This
set $W$ is separated, has one reverse rule and has two forward
parts with all cross pairs in conflict. Use its reversal on the
right. In between put a common maximum two-direction code $Q$
of length $n$. Take
$$
 A=W_0 Q W_0^{\rm rev},\quad D=W_0 Q W^{\rm rev},\quad
 E=W Q W_0^{\rm rev},\quad C=W Q W^{\rm rev}
$$
with independent choices in each concatenation. These are nested
as $A=D\cap E$, $D\cup E\subseteq C$. All are separated and
the four prediction conditions hold. Thus
$$
 a=p^2K_n,\quad H=a(1,x,x)^\top(1,x,x).
$$
All extra matching terms vanish. With $\lambda=2+x$,
$$
 v_k H v_l^\top=a f_k f_l\le a\lambda^{k+l},\qquad
 f_k=2^k+x(3^k-2^k).
$$
Indeed $f_0=1$ and $\lambda f_k-f_{k+1}
=x(x-1)(3^k-2^k)\ge0$. The two weighted conflict sums both
equal $(x-1)(2+x)a$ by cutting on the smaller marker group.
The reconstructed family has rate $R$ at fixed $p,q$ as $n$
grows. But the true middle maximum is at least
$3^{2(t+1)}K_n$ by free even padding, so $a$ is at most one
ninth of it. Thus an argument based on these ratios with a
freely rescaled denominator misses the decisive comparison.
At the selected records the two-sided pressure already requires
$24a\ge 15u-(3.318^2-10)M$ with $M$ the actual maximum.
