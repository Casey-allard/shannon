# Can a flip at a phase split buy rate?

The [offset test](../G113.md#a-gain-of-four-and-the-missing-offsets) discarded a whole line. Instead keep track of which signed lines can meet, allowing both orientations. This is specific to the heptagon and its complementary label. A slope means a finite difference modulo seven.

## Local rule and global closure

By [saturation](PHASE_LIFT.md#whole-boxes-and-local-changes), each full cell has $y=\sigma u+b$ with $\sigma=\pm1$. Two cells sharing two distinct assignments must agree. Sharing just one at $u=r$ permits a flip
$$
 (\sigma,b)\longmapsto(-\sigma,b+2\sigma r).
$$
The alternative is to keep the line. Around a loop the number of flips must be even and their successive physical pivots must obey
$$r_1-r_2+r_3-r_4+\cdots-r_{2m}=0\pmod7.$$
These conditions are sufficient for return to the starting line. They impose no check on interfering pairs elsewhere.

A realizable loop has lines $u,-u,u+1,2-u$ and pivots $0,3,4,1$ in order. Place the four groups on corners of a square of side two in two prefix coordinates. Put the shared assignment of each successive pair at its edge midpoint, and its five private assignments at each corner. Pad the other three prefix coordinates by zero. This gives 24 separated occurrences. The four corners alone carry 28 by using one diagonal everywhere. **A closed flip loop can lose messages.** More generally, if every pair of confusable prefixes with their occurrences lies together in some saturated cell, each physical row already gives an ordinary code. To beat seven times the ordinary maximum requires a same-row conflict in cells of load below seven.

## How many lines can matter?

Consider a separated family of 2,573 occurrences from [G113](../G113.md). Assume all its $(u,y)$ pairs lie on at most four signed lines, including occurrences in partially filled cells. This last assumption is a restriction. For each physical pair of rows $i,i+1$ the prefix conflict graph maps to the ordinary cycle by $y$. If a label is absent, the graph is bipartite, so either it has at most 734 vertices or one extracts 368 ordinary words. The seven pair sizes sum to 5,146. With at most three lines each pair sees at most six labels. Therefore **three lines always give the extraction**.

For four parallel lines a missing offset suffices. Otherwise reflect the label so at most two slopes are negative, and translate both axes to place an intersection at zero. The lines now include $u,-u$. The [checker](../checks/phase_flips.py) enumerates the remaining two. It uses either missing labels as above or a cover of the pairs by seven cliques of $C_7\boxtimes\overline{C_7}$. Such a cover gives seven ordinary codes by assigning each occurrence to one covering clique. To find a cover, anchor the seven colors on $y=u$. Each other line uses each color once, with physical position equal or adjacent to its anchor. Try all these permutations, enforcing compatibility within colors. A shared point must have the same color because it conflicts with every other color placement on its own line.

Only 14 normalized choices survive both tests. In each, **exactly one** adjacent row pair can see all seven labels. With three positive slopes the circular distances among their offsets are 1, 2 and 3. With two of each sign the two within-sign distances are 1 and 2 in some order. The loop above realizes a surviving line pattern.

Unless 368 is extracted, that exceptional pair must carry at least $5146-6(734)=742$ occurrences. Applying [component extraction](../G114.md#adjudication) to this pair needs at least eight deletions to make it bipartite, hence at least 56 occurrences in nonbipartite components. If the latter count is $p\le99$, the pair alone beats the current rate by [mixed substitution](../G115.md#adjudication), since for $t=3.258858884$,
$$
 (742-p)/2+pt/7\ \ge\ 371-99(1/2-t/7)>t^5 .
$$
This is a sufficient test, not an existence assertion. The pair would itself be a useful certificate without the full six-coordinate lift. At 100 the displayed estimate no longer suffices. No argument here bounds unrestricted Shannon capacity from above.

Run python3 -B checks/phase_flips.py from the campaign. It verifies the loop by direct pair checks, the covers by compatibility, and the rate comparison by rational arithmetic.
