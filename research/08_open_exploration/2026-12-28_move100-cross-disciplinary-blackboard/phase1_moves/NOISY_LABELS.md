# What changing the padding inside a placement costs

[Tree padding](TREE_PADDING.md) prices fixed seeds by neighborhood
volume. [G251](../G251.md) proposes choosing different suffix padding
patterns depending on an earlier separated prefix. This preserves
separation within a placement. The issue is whether the whole
placement can block as little space as one fixed pattern.
Use [Clues](CLUES.md#proof), not a fresh assumption on the code.

## A rate restriction independent of wiring

Write $T=\vartheta(C_7)$, $t=\log T$. For any separated C let
$\Delta=nt-\log|C|$. Take X uniform in C and Y its noisy observation
under the ternary channel W of Clues. The last paragraph of that
proof at zero conditional divergence gives
$n\log 7-H(Y)\le14\Delta/15$.
The support of Y is the whole neighborhood, so its fraction is at
least $\exp(-14\Delta/15)$. Conditioning on any deterministic label
J of X and averaging gives
$$
 H(J\mid Y)\ge H(J)/15-14\Delta/15.                            \tag{1}
$$
Indeed the mean deficit of the fibers is $\Delta+H(J)$, so
$I(J;Y)\le14(\Delta+H(J))/15$.

For every seed of Tree padding, $\lambda\le(14/15)(t-r)$.
Thus **if** $\Theta=T$, the right side of (1) in Tree padding
is at least $1/14$ for every seed. This is a lower bound on
that upper estimate, not on the true slope. More generally if C
is covered by L pieces whose individual neighborhood fractions
are at most v, then
$$
 \log|C|\le nt+\log L+(15/14)\log v.
$$
This follows by summing the individual size bounds, even for
overlapping pieces. A construction with $L=\exp(sn+o(n))$ pieces
and $v\le\exp(-sn+o(n))$ therefore pays at least $s/14$ from t.
It need not pay this if it exceeds the reciprocal-volume count.

## Why the prefix cannot freely hide the pattern

Use X,Y as above on a separated prefix of length m. Each X determines
a pattern J on l suffix sites, with h sites fixed to specified letters
and the others free. Block using the entire ternary prefix neighborhood
of each X times its suffix cylinder (ternary around fixed letters,
unrestricted elsewhere). Let V be the union of these blockers. Draw
Z uniformly in the suffix cylinder, independently of Y given J.
With $b=\log(7/3)$ and prefix deficit $\Delta$,
$$
 \log(|V|/7^{m+l})\ge -bh-14\Delta/15+I(J;Z\mid Y).
$$
Indeed $(Y,Z)$ lies in V and $H(Z\mid J,Y)=l\log7-bh$.
If $\Delta=o(m+l)$, then keeping the nominal volume exponent
$-bh+o(m+l)$ forces $H(J)=o(m+l)$.

To see this, the eight possible pattern symbols give distinct
one-site laws for Z. Conditional on J the output sites are
independent. Expand $H(Z\mid Y)$ by the chain rule and further
condition each term on previous pattern symbols to obtain
$$
 I(J;Z\mid Y)\ge\sum_i I(J_i;Z_i\mid Y,J_{<i}).
$$
For a fixed positive input entropy threshold, mutual information of
this one-site channel has a positive minimum above the threshold by
compactness and distinctness. Thus sublinear total information forces
sublinear $H(J\mid Y)$, and (1) finishes.

This conclusion survives any restriction of the prefix to a subset
with sublinear log size loss. In particular if each prefix has the
same number of proposed suffixes and a placement retains fraction
$\eta=\exp(-o(m+l))$, restrict to prefixes retaining at least
$\eta/2$ of their suffixes. Their fraction is at least $\eta/2$.
A most frequent pattern there occurs on fraction $\exp(-o(m+l))$
of the original prefixes and its fixed letters persist among
$\exp(-o(m+l))$ of all retained words. For L such placements use
the heaviest retained one. Provided it has that retention guarantee,
the atom argument in Tree padding reappears up to subexponential
factors. This leaves open smaller actual blockers, larger placement
counts and positive prefix deficit. The compactness proof gives no
uniform linear information ratio as the pattern entropy goes to zero.

The argument uses the heptagon constant in Clues. For pentagons the
same square-root norm proof works with smaller nonconstant multiplier
and diagonal sum. Keyed optimal blocks are allowed. There is no
Schläfli assertion or change to W32.3.
