# Overlap on the core and corner together

The [previous split](REATTACH.md) allowed a large corner to absorb
the same-length comparison without charging the two matchings
incident to that corner. The one-symbol-longer comparison charges
them on the **same maximizer**. This removes the split.

Use the [intersection table and selected records](REATTACH.md#retaining-all-physical-unions).
Assume $R=\Theta(C_7)>3.317$. At unbounded lengths $j$ we have
$M=K_j>11.002489 L$ for $L=K_{j-2}$ and $K_{j+1}\le3.318 M$.
Fix any maximizing [quadruple](TERMINAL.md#exact-optimization-on-the-four-middle-sets)
there. Write $s=d+e$, so $M=4a+2s+u$.

## Two comparisons

For each of $AD,AE,CD,CE$ take any maximum bipartite matching
between the indicated sets, joining equal or confusable words
on separate copies. Let $x$ sum the two matching sizes incident
to $A$ and $y$ the two incident to $C$. Let $O_A,O_C$ count
words covered by both incident matchings on their respective sides.

Adding the table comparisons for $(0,2),(2,0)$ gives
$2M\ge10a+5s-x$. Adding those for $(1,2),(2,1)$ gives
$6.636 M\ge20a+15s+10u-2x-y$. Indeed the last column
above the diagonal has entries $a+d-\nu_{AD},u+e-\nu_{CE}$
where $\nu$ denotes matching size, and the last row interchanges
$D,E$. Substitution gives
$$
 x\ge M/2-2.5u,\qquad
 2x+y\ge .864M-10a+2.5u .
$$
Since $y\le s$, the latter implies $2x\ge .364M-8a+3u$.
Add 1.2 times the first inequality and use $x\le2a$ to get
$$
 2a\ge x\ge .30125 M-2.5a,\qquad
 \boxed{a>.7365555 L}.
$$
Also $O_A\ge x-a$ and $O_C\ge y-u$. Add 0.6 times the
first comparison to the second and subtract $2.6a+u$. Thus
$$
 \boxed{2.6 O_A+O_C\ge1.164M-12.6a
 > .206897196 L+12.6(L-a)} .
$$
Here $a\le L$ because $A$ obeys both predictions. In particular
one side has more than $.05747 L$ double hits.

## What an identical match buys

Put $T=D\cap E$ and $I=|A\cap C\cap T|$. There are injections
from $T$ into $A$ and into $C$ along equal or confusable pairs.
Indeed the domains for $H_{00}$ and $H_{11}$ are exactly
$A\cup T$ and $C\cup T$. Their separated maxima equal $a,u$
by optimality. If a subset of $T$ had fewer neighbors on either
side than its own size, replacing the neighbors by this subset
would improve that entry. Hall's theorem applies. Likewise
$A\cap C$ injects separately into $D,E$ via $H_{01},H_{10}$.

An identical edge is isolated in its bipartite graph since each
side is separated. Thus all $I$ common words count on both sides.
Each other double hit has a distinct-word incident match or
belongs to $T$ and has a distinct-word injection edge to the
opposite side. In the latter case the opposite side lacks that word.
In particular, if $B_A,B_C$ count double hits with such witnesses,
then
$$
 3.6I+2.6B_A+B_C=2.6O_A+O_C .
$$
Since $I\le a$, the weighted distinct-word contribution is at
least $1.164M-16.2a$, strictly positive for $a<(1.164/16.2)M$.
This counts hit vertices with witnesses, without any claim that
the witness edges form one matching. A distinct confusable $AD$
pair has first difference 0 versus 6 by the common forward rule,
and an $AE$ pair has that last difference by the reverse rule.
A distinct $T$ to $A$ injection pair has both properties.
No such single-rule conclusion follows for $C$ alone.

## Four simultaneous tests

For middle length at least two let $F,G$ reflect the first and
last letter respectively by $z\mapsto6-z$. For $i,k\in\{0,1\}$
use
$$
 (A,G^kD,F^i E,F^i G^k C).
$$
These remain maximizers. Reflecting the last letter on $D,C$
preserves separation within each and acts by a common relabeling
on the reverse rules of their union. In the forward rules for
$A\cup D,E\cup C$ it only changes a final symbol within parity.
The first-letter operation follows by reversal. Therefore the
sum of the four identity counts is exactly
$$
 \sum_{w\in A}\sum_{i,k=0}^1
 1_D(G^kw)1_E(F^iw)1_C(F^iG^kw).
$$
An endpoint in $\{0,6\}$ halves the maximum possible contribution
of that word since the two images conflict within the relevant
set. With both endpoints there, at most one orientation contributes.

Even four tests can see only identities in a separated control.
In the [nested markers](REATTACH.md#why-the-normalization-by-the-ambient-optimum-matters)
give the larger group the fixed first letter 3 and the other
group 0, retaining globally distinct even tails. Use the 3 group
as the core marker. Under either reflection the smaller sets
remain nested inside the larger ones on every incident edge,
with $D\cap E=A\subseteq C$ in each orientation. Every maximum
matching consists entirely of identities. The core still has
at most one ninth of the ambient optimum, violating the new
record requirement. The control rules out inferring distinct
pairs from the symmetries alone.

The [finite checks](../checks/overlap_exchange.py) test the algebra,
injections and control. The constants use two isolated even letters
specific to the heptagon. The pentagon has one. The Hall argument
needs no linearity even for nonlinear keyed products, and makes
no graph-product multiplicativity inference for W32.3 or $G_{27}$.
The remaining question is whether actual maximizing sections can
support this much identity and distinct-word overlap at once.
