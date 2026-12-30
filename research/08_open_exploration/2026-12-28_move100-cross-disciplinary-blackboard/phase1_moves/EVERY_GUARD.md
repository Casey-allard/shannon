# One erasure anywhere can cause an exponential jump at full rate

[Shared lines](SHARED_LINES.md) · [G243](../G243.md) · [Exact replay](../checks/every_guard.py)

[Guard score](GUARD_SCORE.md) controlled counts by the number of
erased sites at a suboptimal rate. Gemini proposed using a different
indexed pair of translated bodies for each erased data coordinate.
The assumption that the extra index escapes the test can be removed.
We get an exponential factor in **word length** at every singleton
erasure, at any attainable limiting root above 7/3.

Let F be separated on d sites, size M. Some translate F+s has at
least $L=M^2(3/7)^d$ ordered cross pairs confusable with F, since
this is the average over s. Fix such a shift. Take $k=O(\log d)$
with $2^k\ge d+1+4k$. Use k header sites and d+1 data sites.
In the binary k-cube reserve a disjoint edge in each direction.
When choosing an edge at most $2(k-1)$ candidate edges are spoiled
by earlier endpoints, out of $2^{k-1}$. Also reserve d+1 other
vertices. Encode header bits as 0 and 3.

Use one pair of branches for each of $n=k+d+1$ coordinates i.

* For a header i use the two endpoints of its reserved edge. Use
  F and F+s on the first d data sites, with final data site zero.
* For a data i use its reserved vertex in both branches. Write 0
  or 3 at i, and F or F+s respectively on the other d data sites.

Call i the guard for that pair. Different pairs are separated by
their headers. Within a pair the two branches are separated by
the guard and each branch is separated internally. The uniform law
has $E=1/(2nM)$. Deleting **any** site i makes the designated
branches contribute at least $2L/(2nM)^2$ to the new energy, a
factor at least $M(3/7)^d/n$ over E. The effective root tends to
the root of F. This works at true capacity by taking maximum F,
irrespective of the Lovász equality decision.

To include genuinely rare adjacent alternatives, expand just the
guard in every branch from 0 to the pair 0,1 or from 3 to 3,4,
with fair independent choice. Cross-guard pairs remain separated.
Distinct headers from different pairs also stay separated since
the two expanded sets are cross separated. Thus the hard energy
and the jump bound remain unchanged. Every word has an adjacent
alternative on exactly one site, its guard. At each site the
probability of such an alternative under an ordinary draw is 1/n.
The alternative is comparable in mass even if both translated
bodies share a word. The unrestricted label bound of Shared lines
charges just one pair per word here. On C5 use 0 and 2 for the
unexpanded construction and replace 3/7 by 3/5. The expansion
requires cross-separated edges and fails on C5.

**Scope.** This does not satisfy the uniform thickness hypothesis.
To make this explicit choose F in one sum-mod-seven class first,
losing a factor at most seven. Thus a data letter cannot vary alone
within F. At a data site in another data pair, the fixed header
and that pair's guard identify the branch. Those lines are singletons.
Hence rare alternatives and explosive erasure sensitivity coexist
even at optimal rate. Establishing an obstruction from the jump
requires an additional hypothesis. The general proof target must
handle singleton lines since *every* separated code can be thinned
into a fixed sum class at this same bounded cost.

## Direct target after the counterexample

For $T=\vartheta(C_7)$ and $A_d=\alpha(C_7^{\boxtimes d})$,
put $D_d=d\log T-\log A_d$. The active question is whether
$\inf_d D_d/d=0$. One can restrict to a single sum class when
studying limiting rates. No positive-density conditional freedom
may be assumed. On the construction side, for any law p the
hard energy $p^t M^{\otimes d}p$ can be converted to at least its
reciprocal in separated words by merging conflicting atoms.
Thus an explicit sequence with energy $T^{-d}e^{o(d)}$ would
settle equality. On the converse side one must charge a linear
deficit on every separated set, even a single sum class. A strict
gap alone would leave the matching rate to find.
