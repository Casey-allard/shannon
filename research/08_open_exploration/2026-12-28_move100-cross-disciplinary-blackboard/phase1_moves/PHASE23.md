# Mixing weighted phases with the first six-choice ambiguity

[Overlap23](OVERLAP23.md) left a concrete opportunity: four fixed squares allow six further messages but the surviving alternatives may need seven colors. [G147](../G147.md) proposed replacing whole rings by seven classes of **unequal** sizes. We allow both changes simultaneously, including arbitrary mixing at every cut. The old count of distinguishable choices ignores the phase distribution. Charging only the average size instead underprices an alphabet concentrated at a single phase.

## Result and scope

Let $H=C_7$, $P=K_1$. Write $F\to G$ here for a map that preserves every distinction, so $F$ can be encoded in $G$. At each use the new inventory maps into the old one times $H$. Start with a point. Allow any disjoint union of the following confusability graphs:

* Points, and arbitrary graphs $R$ with $\alpha(R)=2$.
* Rings $H[c]$ with seven independent classes of arbitrary sizes $c_i\ge0$, all possible edges between neighboring classes, no other edges. This includes $H$. Missing edges between neighboring classes would impose additional distinctions and are **not** assumed equivalent for reuse as inputs.
* Any $F$ with $\alpha(F)=6$ admitting $F+4P\to H^2$. In particular this includes each full residual after fixing four members of a ten-packing, and subalphabets retaining six choices.

Then $M_n\le (129/40)^n$ for the number of finally distinguishable messages. This is **3.225**, below the known lower bound for the unrestricted channel. The same ceiling holds for a fixed inventory renewed with multiplicative gains under this rule. This excludes $23/7$ in this class without imposing linearity, periodicity or a bound on inventory size. It does not exclude more general graphs.

## The phase count in a square

Place a multiset of labels in $H^2$, requiring any two confusable placements (including coincident ones) to have neighboring labels on $H$. **At most 21 labels fit.** Three separated rows labeled by column attain 21. This is a count of labeled alternatives before resolving the remaining confusion.

Here is a reproducible finite proof. Any wrapped two-by-two box carries at most two labels since the label graph is triangle-free. Any adjacent pair of rows therefore carries at most seven. At equality, each column contains one occurrence in the strip: adjacent column totals sum to two throughout, and the cycle is odd. The seven labels follow a closed walk of length seven on $H$, so all seven steps have the same sign. This holds for columns as well.

If 22 fit, delete any excess to keep exactly 22. Some row pair is full by averaging. Put it first and put its heavier row first by reflection. Reduce that binary row under column rotation and reflection. The next row is its complement. The [strip verifier](../checks/fold23.py) enumerates all extensions by nonnegative integer rows satisfying the box bound including wrap. For a partial board of $h$ rows and mass $m$, at most $7(8-h)$ is available in the remaining adjacent pairs, which must account for $2(22-m)$ plus the two boundary row masses. This is the only numerical pruning. On the 19539 resulting boards the orientations of all full strips already contradict one another or the neighbor rule. Give the first strip the identity labeling by label symmetry and try both signs and all seven translations on each subsequent strip. Reject only inconsistent labels or nonadjacent labels at confusable positions. Uncovered cells need no tests. An independent direct search assigning domains of seven possible labels to single cells, propagating neighbor constraints and branching on nonsingleton domains, also excluded 22.

An isolated point can be counted as **two** coincident neighboring labels. Labels from different disjoint groups can use a common alphabet, since no conflict between groups is possible. Consequently in a square with $b$ independent points and $N$ phase labels we always have $N+2b\le21$.

## The first six-choice regions

Every such $F$ maps to $H+3P$. Consequently $\alpha(FH)\le19$. By projecting the four external points and relaxing to all remaining positions it suffices to test the full regions. The [checker](../checks/renew23.py) reduces the four fixed positions by translation, coordinate exchange and reflections to 90 cases. In 84 the remaining distinction graph has six colors, giving six points that fit in $H+3P$. In the other six the checker gives explicit maps to $H+3P$, testing every required distinction. This takes [G148](../G148.md) beyond its two examples. The checker also proves the bound on the next use independently. In the other six, suppose 20 messages fit, deleting any extras. Adjacent last-letter rows have combined size at most six, so the seven pair deficits sum to two. Distributing the two units yields 28 possible row size vectors. The checker tries all separated row sets of those sizes and propagates reachability from each initial row, requiring each union to be separated **and disjoint**, including the closing pair. None closes. No bound on larger powers is used.

## Price of a phase distribution

Let $t=129/40$, $\delta=t-3$ and $b=(7+2\delta)/t$. Charge one per point, $b$ for a nonbipartite distinction graph with independence two and $6+\delta=t+3$ for a non-six-colorable six-choice group. In either colorable case use the independence number and relax to that many points. For the ring let $N=\sum c_i$, $a=\alpha(H[c])$, $d=(N-2a)_+$. Charge
$$
 v=a+(t-3)d=\max\{a,(7-2t)a+(t-3)N\}.
$$
This dominates independence and is subadditive under splitting by the displayed maximum and $7-2t>0$. Moreover $H[c]\to dH+(a-3d)P$.

To see this, every independent set of phases extends to a triple, so $a$ is the maximum weight of a triple. Deleting any phase leaves two alternating triples. Thus $d\le\min c_i$. Remove $d$ full rings into different containers. The remaining counts have independence $a'=a-3d$ and total $N'=N-7d\le2a'$. They can be partitioned into $a'$ cliques. Indeed rotate a maximum triple to $0,2,4$. Match all outside vertices to adjacent members of that triple. For Hall's condition on phases $1,3,5,6$, any subset excluding at least one of $5,6$ is independent, so replacing its neighbors in the triple proves the inequality. The pair $5,6$ has disjoint neighbor sets in the triple. Any larger subset containing both sees all three phases and $N'-a'\le a'$. It suffices to check whole classes, since vertices in a class have identical neighbors. Pair the matches and leave the unmatched triple vertices single. This proves the relaxation at exactly the assigned price.

## One expansion

Relax the input as above, using $H+3P$ for a six-choice defect. Split the output groups by receiving container. Split rings retain their induced counts. For a genuinely split nonbipartite two-choice group, the total independence of the pieces is at least three. Substitute that many separated representatives. For any colorable group do the same with at least its independence number.

**Correction to a failed premise.** I initially assumed a split of a six-choice defect must have total independence at least seven. G148's map disproves that: a map may separate previously confusable vertices. Instead charge each piece of a six-choice group its independence $k$ plus $\delta$ if its distinction graph needs more than $k$ colors. This pays the original price: either the independence sum increases or some piece still needs extra colors, since disjoint color palettes combine. We only charge such pieces when measuring output. They need never be expanded separately. All prices per representative are at most $b/2$ since $d\le a/3$, $t/3\le b/2$ and $2+\delta\le b$.

* In $H$ the price is at most $t$ by the three-position argument of Overlap23. A phase group with positive $d$ needs at least three choices. A piece with a coloring defect charged $\delta$ either consumes all three choices or is excluded by the four-vertex path argument when two choices and another point are present. Below three choices use the ratio bound.
* In $H^2$ a total of at most nine choices costs at most $9b/2<t^2$. At ten, every piece with independence at most five is colorable at independence by the square fact. With a six-choice defect the remaining four choices are colorable by that fact, so the cost is at most $10+\delta<t^2$. Otherwise replace all phase groups with $d=0$ by their actual separated representatives. For each positive-$d$ group $N=2a+d$, so the phase count gives $20+\sum d\le21$. Cost is at most $10+t-3<t^2$.
* In $RH$ six or fewer choices cost at most $3b<tb$. At seven, each row contributes one chosen representative by Overlap23. The proof there excludes nonbipartite two-choice pieces. A phase group restricted to an adjacent pair has independence at most two, so at least one phase is missing. It has $d=0$ on that pair. Summing sizes of the seven parts gives $2N\le4a$, because each pair's independence for that group is at most its selected count there. Every piece charged a color premium must have independence at least three by the same two-choice argument, so there are at most two. The cost is at most $7+2\delta=bt$.

This proves the result. The pentagon has a different square maximum and full-strip length. No graph-independent bound follows. The seven diagonal words with the complement fit the allowance $bt=7+2\delta$.
