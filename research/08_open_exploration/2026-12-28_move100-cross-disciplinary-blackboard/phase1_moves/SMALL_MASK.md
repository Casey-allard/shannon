# One small mask exposes edges at every remaining site

[Melody](MELODY.md) multiplies a signed certificate on a prescribed
linear set and counts even exceptions. Here we need no product sign
assumption. Use the signed certificate at one site after choosing a
common mask from the ordinary kernel. This gives a different test
even on the entire nonnegative SDP relaxation.

Let A be the degree-22 quotient, $t=T^3/7$. Take any trace-one,
entrywise nonnegative PSD matrix P zero on distinct strong edges
of $A^n$, with $\langle P,J\rangle=t^n e^{-d}>0$. Let V be the
ordinary nonnegative dual with diagonal one from Melody, and K its
unit-diagonal signed dual. Thus
$$
 V\succeq J/t,\quad K\succeq J/R,\qquad R<5.19<5.20<t .
$$
On strict edges $1/8<V<9/10$. Indeed there are one or two ternary
lifts by the [integer enumeration](../checks/melody.py), at most
one of weight one since the period has full support, and each
weight h contributes $u^h$ with $1/2<u<0.56$. The upper estimate
follows from $u+u^2<0.9$.

For a mask I pair P with the tensor having $J/t$ on I and V
elsewhere. Call the result $F(I)$. The summands are nonnegative.
PSD order gives monotonic decrease from one to $e^{-d}$, the
first endpoint by edge zeros. Minimize
$$
 \log F(I)+|I|/1040.
$$
Then $|I|\le1040d$ and for **every** remaining i,
$F(I+i)/F(I)\ge e^{-1/1040}$.

Normalize the summands of $F(I)$ to a probability on pairs.
All separating sites are inside I. Write $p_i$ for the probability
of a strict edge at i outside I. Replacing V there by K gives a
pairing at least $(t/R)F(I+i)$ by PSD order. It gives at most
$F(I)(1+7p_i)$ since K is nonpositive on nonedges, equals one
on the diagonal and is at most one on strict edges. Therefore
$$
 1+7p_i\ge(t/R)e^{-1/1040}>
 (520/519)(1039/1040)=1039/1038.
$$
In particular $p_i>1/7266$ simultaneously. This is a single
law, without choosing the mask anew for each queried site.

## Consequence for codes and a failure test

If $d=o(n)$, put $q=n-|I|$. With probability at least $1/14532$
the pair has at least $q/14532$ strict edges outside I by the
mean bound. Each such summand before normalization costs at most
$(9/10)^{q/14532}P_{xy}$. Hence the sum of P on those pairs is at
least
$$
 e^{-d}(10/9)^{q/14532}/14532.
$$
For the normalized outer product of a code this is a lower bound
on the average number of partners. Repeated deletion below half
that bound leaves a nonempty induced subgraph of at least that
half minimum degree by counting deleted edges. All these partners
are separated only inside the same sublinear mask. For mixed codes
apply the [spectator compression](../G210.md#review) first. In
that case the entries are weighted by the spectator dual and the
same lower bound holds for the unweighted count since the dual
entries are at most one and vanish on separated spectators.

If all supported pairs have at most h strict edges, the mean
bound gives $n\le1040d+7266h$. This also applies to mixtures of
signed tensor proposals once the final primal is feasible. If
strict edges never occur one can instead pair K at one site at
a time against J on earlier sites and identity on later sites
to obtain $R^n$ by PSD domination and the support condition.

The test needs a genuine one-letter Schrijver gap and a positive
ordinary dual on strict edges. Neither the heptagon nor the
pentagon has that gap, so this does not prohibit pentagon equality,
including nonlinear switched examples. No such hypotheses are
imposed on W32.3 or the Haemers control. A large collection of
weighted near contacts can still exist. The estimate gives no
upper improvement without an incompatible constraint on that
same law, and unrestricted physical codes still have the
[projection surplus](../G210.md#what-survives-on-unrestricted-codes).

## Many disjoint masks

Minimize over subsets of an arbitrary prescribed window W. Only
the increment tests inside W are needed. Thus the same result
holds with $q=|W|-|I|$ counting strict edges in W outside the mask,
and all separators still confined to I globally. For instance start
with all sites, remove just I and repeat until fewer than half
remain. Under $d=o(n)$ each mask is nonempty for large n since the
unmasked law is diagonal. This gives at least $n/(2080d)$ disjoint
masks, each with exponentially many partners on average differing
on at least $(n/2-1040d)/14532$ strict edges. No common high-degree
vertex is asserted. Even after forbidding any half of the sites as
possible separators, one can still find such a mask in the other
half (rounding the available half up).

### A common center for codes

In fact for each fixed k, all but a vanishing fraction of codewords
have k disjoint sublinear masks, each giving that word at least
$\exp(cn)$ partners with at least $n/30000$ strict edges, for
$c=\log(10/9)/60000$. Here the masks can depend on the word.
Choose their size allowances successively. Starting with $s=0$,
let $L=\sum_{j\le s}\binom{n}{j}$ and set the next allowance to
$\lceil1040(d+\log L+2\log n)\rceil$, then increase s by this
allowance. Each of finitely many steps keeps $s=o(n)$.

Indeed for a fixed previously used union of size at most s (before
the increase), consider words having no such next mask outside it.
If they number at least a fraction $1/(Ln^2)$, their subcode has
deficit at most $d+\log L+2\log n$. Apply the window result on
the remaining sites to that subcode. The average partner bound
exceeds $\exp(cn)$ and $q/14532>n/30000$ for large n, a
contradiction. Union bounding over the L possible histories of
used sites and k steps proves the assertion. This strengthens the
common-center conclusion for fixed k while allowing larger masks.
It gives no compatibility between the different partner sets
beyond membership in the same code.
