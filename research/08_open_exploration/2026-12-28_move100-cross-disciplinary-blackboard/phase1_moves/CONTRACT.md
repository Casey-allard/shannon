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
