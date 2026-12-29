# Let the other copy distinguish the pair

[PRUNE](PRUNE.md) ruled out adjusting sizes and stopping choices in the fixed twenty rows. Here a change to the rows themselves gives a shorter table and an improvement. On the [707 words](THREE.md#a-construction-on-707-words) the certified rate per five uses rises from above 367.522567 to **above 367.522878**. The [sparse coefficient](RARE_MARKERS.md) rises from above 1.102869 to **above 1.102928**. These gains remain below what is needed to improve the full Ocean rate.

## A cancellation

In [REUSE](REUSE.md) the last five rows all have 00 at sites three and four. Their first symbols are 2 and 3. Gemini G128 observed that their exits are separated from the fifteen ordinary rows. More is true. Drop site five from the ordinary rows and replace all five continuing rows by one row with a blank second site. The new table is

~~~
0022 0043 2133 4233 1322 3422 0*01 0*14
0*30 3212 3231 2324 2343 2002 2020 2*00
~~~

Indeed both 2*00 and 3*00 separate from each ordinary row. Their first labels are confusable so we keep only one. The blank is available to an arbitrary independent filler. This is a replacement, not an addition to the completed table in PRUNE. The 238 minimal configurations contacting one row there count possible label contacts, not the number of physical words that would be lost.

There is a general reason the proposed isolated continuation can be discarded. At the true weighted capacity price the two heavy first letters have equal weight. In the five continuing rows their removal leaves a separated family on sites two and five, since sites three and four are identical. Its normalized mass is at most one by the [partial-pattern argument](RARE_MARKERS.md). This reasoning holds for any replacement with the same common sites and a pairwise confusable first label set with that weight. At a trial price a larger mass would already give a witness on the remaining sites alone. A separate upper bound on the full physical alphabet is unnecessary.

## Pairing without a shared fourth site

Take two copies. If their last digits are $i,j$, keep the pair exactly when
$$i=2j+2 \pmod 5.$$
Erase both last digits. This gives **51** six-site patterns. Within each copy, different rows confusable after erasure must have had last digits at distance two. If the two pairs being compared differ in only one component, the bijection forces that component's last digit to be unchanged, so erasure cannot lose separation. If they differ in both, multiplication by two interchanges distances one and two, so both copies cannot lose separation.

This proof uses only the role distances. More generally, two tables can be combined by deleting one nonblank column in each, retaining a bijection on roles which never carries a separated pair to a separated pair. The retained pairs must be tested with actual role weights. The distance condition alone says nothing about the gain.

## Reproduction

Run the [integer and rational checker](../checks/contract.py) from this campaign.

~~~bash
python3 -I -B checks/contract.py
~~~

Use the [G119 joins](../G119.md#codex-extension-by-balanced-recursion) with zero through nine common prefixes, reserving disjoint intervals as in REUSE. For the sixteen rows use leaf counts $(8,27,8,39)$, with the last vector rotated left by two. At noncore price 335.52265 the sum exceeds one by more than $3.45\cdot10^{-7}$. For the paired rows use $(8,27,8,5,30,5)$ without rotations. At 335.522878 the excess is above $9\cdot10^{-8}$. Each join rounds down to multiples of $10^{-24}$. All rows consume at least one block. Increase the price slightly by continuity and fill the unused sites in order by induction on the number of available blocks, then restore the 32 common choices by free placement.

For the slope calculation, replace each tree by the small-scale comparison from RARE_MARKERS. Use $b=.109$ at $t/1024$ followed by ten doublings, rounding denominators upward. The paired row intensities are
$$
 (.11960,.40509,.11966,.07349,.45538,.07373).
$$
Assuming $c\le1.102928$ gives excess above $2.62\cdot10^{-6}$, impossible at the normalized capacity price. The four-site intermediate comparison already gives $c>1.102885$.

Exploratory checks at the previous sizes found no gain from reassigning a single column of the original table, including exposing its top two children and retaining the common repeats. The successful cancellation changes two columns together. In a separate floating calculation, projecting one column from each of two Ocean terminal triples and selecting compatible pairs among those projections did not reach mass one for any of the six column choices at the tested final state. That calculation is a search diagnostic only. Ocean's terminal roles have a different separation graph.

## Three tables and an arbitrary chain

Feed a third table into the first column of the 51 patterns. For incoming digit $i$ keep only rows with last digit $2i$ and delete both digits. The same comparison proves separation. The checker verifies all 9,045 pairs in the resulting 135 patterns. Leaf counts $(2,5,2,27,7,5,30,5)$ give excess above $2.31\cdot10^{-7}$ at 335.522973. Intensities
$$
(.02879,.07823,.02880,.39880,.10947,.07518,.44929,.07554)
$$
give excess above $5.9\cdot10^{-7}$ under $c\le1.102951$. Thus the two restricted lower certificates rise to **367.522973** and **1.102951** respectively.

**No length of this chain reaches the full benchmark by this score.** Set the noncore price to $3.25885888402^5-32$, even slightly below today's threshold. A base vector is any unrotated binary tree of [G126](../G126.md#all-binary-splits) at that price, with blank weight one. Allow arbitrary sizes and splits and finite common repeats without an extra stopping choice. Start each of two chains at any cyclic rotation of a base vector. At each step take two fresh arbitrary base vectors $b,c$ and replace the current vector $u$ by
$$
 F(u,b,c)_i=\sum_{(r,s,t,2i)\text{ in the sixteen rows}} u_r b_s c_t,
 \qquad b_*=1.
$$
Indeed if two output digits differ by two, the erased digits differ by one and could never have certified separation. The final test on the two outputs $v,w$ is $\sum_i v_i w_{2i+k}$ with arbitrary shift $k$, also allowing interchange of the chains. This includes the original pairing because the output index of digit $j$ is $3j$. All such scores are at most one.

**Proof.** Use downward convex hulls in the nonnegative orthant. The twelve pairs in [chain.py](../checks/chain.py) give side generators $B$ by $(x,h)\mapsto(x,x,h,h,x)$ after division by $10^7$. For sizes through 115 the checker interpolates the G126 bounds between successive points. For larger sizes G126 gives $x\le1/2$ and $h\le1-3x/2$, covered by the segment between the first and last points. Finite truncations only decrease entries.

The first section of [chain.txt](../data/chain.txt) lists 112 vectors $U$ in the same units. Their downward convex hull contains all 60 rotated generators and all $112\cdot12^2$ outputs $F(U,B,B)$. Monotonicity and affinity separately in each variable propagate the containment. In particular the constant blank term stays one under a convex combination. All 62,720 ordered terminal tests on $U$ pass by direct multiplication.

To check containment, append the five negative unit vectors to $U$. Section two lists bases by zero-based index. Section three selects a basis per target in checker order. Solve in that basis by cofactors. Require nonnegative coefficients and sum at most one over the original generators, which suffices by downward closure. The generation heuristic took a polygon over the base curve, iterated the maps, rounded up and discarded dominated points. Only the supplied integer witnesses enter the proof. A coarser polygon passed the initial alignment but overshot one on a different shift.

Run `python3 -I -B checks/chain.py` from the campaign. This tests a whole unbounded family under the specified wiring. Internal permutations, feeding derived outputs into several columns, physical refinements and arbitrary heptagon codes remain outside this upper test.
