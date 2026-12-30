# All centers can share the same small masks

[Small masks](SMALL_MASK.md) counted many partners with separators
in disjoint small sets around a typical center. Test whether
simultaneous compatibility of these partners could alone distinguish
the target. Here even all centers can use the same masks. Unlike
an isolated star, all demanded pairs coexist in one separated code.
The mechanism is the first sine mode of a path.

## Alternating halves of a wave

Work in the coordinates of [Melody](MELODY.md). The line generated
by $(1,1)$ in the degree-22 graph induces a heptagon, since doubling
or tripling gives a nonedge. On this line V restricts to the ordinary
heptagon kernel: the step $(1,1)$ is the third physical unit and its
other ternary lifts would require the first two physical coordinates
of a nonzero kernel vector to be ternary. The kernel generator in
these coordinates is $(-2,-1,1)$, making this impossible.
Thus the same construction works directly in the physical graph.

Use the path 1 through 6 on the cycle. Put $u=1/(2\cos(\pi/7))$,
$x_j=\sin(j\pi/7)$ and $c=\sum_{j\text{ odd}}x_j^2$.
The even sum equals c by reflection. On each path edge oriented
from odd j to even k set
$$
 P(j,k)=u x_j x_k/c .
$$
The sine recurrence gives marginals $x_j^2/c$ and $x_k^2/c$.
The two marginal entropies are equal, say H. Taking logs of the
density gives $H(P)=H-\log u$. Thus the conditional entropy in
**each** direction is $-\log u$.

Take integer edge counts totaling N with frequencies tending to P
by rounding. Use the odd and even type classes of the resulting
marginals. Both are independent and have size $\exp(NH+o(N))$.
Every member of either class has $\exp(-N\log u+o(N))$
partners of this joint type in the opposite class, by multiplying
the multinomial coefficients within its letter groups. Every such
pair is strictly adjacent everywhere. Its V weight is $u^N$.
The total weight per center therefore has logarithm $o(N)$.
With bounded rounding error the loss is at most polynomial by
Stirling since all five edge probabilities are positive.

## Shared masks

Prepend any growing sublinear number b of binary tags in letters
0 and 2. For each of the $2^b$ patterns use the odd class for
even parity and the even class for odd parity. Distinct tags
separate, and a fixed tag uses just one independent class.
Every center now has b disjoint singleton masks: flipping any
one bit gives all the partners just counted, with that bit their
only separator. Distinct masks have disjoint partner sets.
The weight outside each mask from the other tags is zero except
for that flip. All these statements concern actual pairs, so
Gram positivity of any order on the resulting configuration holds.

The rate is $e^H\le3$, below even the physical lower bound.
The projected lists after deleting the tags have exponentially
many confusable pairs per word despite having a two-coloring.
This is why the [local energy test](LOCAL_ENERGY.md) uses
coloring rather than assuming a small number of collisions.
This example does not satisfy the full increment inequalities
in Small masks. It defeats the common-center count and even
requiring subexponentially large total weight in the sense
of root at least one, for these designated masks. It does
not prescribe the masks inside every arbitrary window.

## Even the normalized weighted edge marginals can be large

The polynomial loss above matters when comparing the cross terms
to the diagonal. We can remove that loss for one common mask
in an **unweighted** code. Keep the two path alphabets and let
$z_j=x_j/\sqrt c$ on each. Regard z on each half as a unit
vector, and let R be the odd-to-even block of V. Then
$Rz_{even}=z_{odd}$ and the transpose identity holds, by the
sine recurrence. The block is a contraction by the Gram
interpretation, since each half is orthonormal.

On each side take $a=z^{\otimes N}$, retain only entries with
$$
 |\log a_x+NH/2|\le N^{2/3},
$$
multiply by $D=\exp(NH/2+2N^{2/3})$, and round down to integer
multiplicities m, zero off this window. Then $m/D=a+o(1)$ in
Euclidean norm. Indeed the discarded squared mass tends to zero
by Chebyshev on independent letters with probabilities $z_j^2$,
and on retained entries relative error is at most
$\exp(-N^{2/3})$. All multiplicities are at most
$\exp(3N^{2/3})$. Thus
$$
 \|m_o\|^2,\quad \|m_e\|^2,\quad
 m_o^\top R^{\otimes N}m_e
       \quad\text{are each }D^2(1+o(1)).
$$

Implement the copies by prefixing b binary tags in separated
letters, with $2^b$ at least twice the maximum multiplicity
and $b=o(N)$. Use disjoint halves of the tags for the two
alphabets, and for each word use the first m tags of its half.
Reusing tags within a half is legal by independence. This
unweighted code has size $M=\exp(NH+o(N))$ since all nonzero
entries are between one and $\exp(o(N))$ and their squares
sum to $\exp(NH+o(N))$.

Erase the tag mask I. In the normalized V pairing the two same-side
totals are the squared norms, and the cross total is twice the
mixed pairing. All nonzero cross terms use strict edges at **every**
remaining site and all same-side terms use equality throughout.
Thus the strict-edge probability at each remaining site tends to
$1/2$. With t the relevant letter theta, $F(I)=(4+o(1))D^2/(M t^b)
=\exp(-o(N))$. This realizes the weighted marginal and mass tests
jointly, for both the physical graph and degree 22. No assumption
of a capacity-achieving family is used.

The stronger increment test detects the failure quantitatively.
In each remaining position the limiting ratio is
$$
 \frac{(\sum_{j=1}^6 z_j)^2}{4t}
 =\frac{\cot^2(\pi/14)}{7t}.
$$
Indeed replacing that factor by $J/t$ gives exactly this ratio
before truncation (the other cross contractions equal one),
and its bounded operator norm on six symbols makes the errors
uniformly $o(1)$. Here $c=7/4$ by the sine square sum. The
ratio is below 0.84 even for physical $t=T$, and smaller for
the quotient. This separates the two tests on the same examples.
