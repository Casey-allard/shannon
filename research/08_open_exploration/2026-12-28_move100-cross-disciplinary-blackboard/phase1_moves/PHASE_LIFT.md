# When seven integer places cannot be assigned seven notes

[G113](../G113.md#a-gain-of-four-and-the-missing-offsets) asks for a separated family of 2,573 occurrences $(x,u,y)$ with $x\in C_7^5$, physical note $u\in C_7$ and complementary label $y\in\overline{C_7}$. Such a family would give $\Theta(C_7)\ge(2573/7)^{1/5}>3.25887985$. We found **2,574 counts** passing every output-cell bound. They cannot be decoded, even after one deletion. This is a counterexample to the sufficiency of an integer packing test, not a lower bound.

## Whole boxes and local changes

Write $B_x=x+\{0,1\}^5$ modulo seven. With multiplicity $v_x$ each cell $z$ has load
$$
 L_z=\sum_{x:z\in B_x}v_x\le7.
$$
Indeed within such a cell, across any two consecutive $u$ values all labels must be pairwise adjacent in the ordinary heptagon, so there are at most two occurrences. Sum over the seven pairs. The same argument applies to any clique of prefixes, all of which sit in some cell. At load seven every consecutive sum is exactly two. Odd periodicity makes every individual count one. Neighboring labels therefore walk once around the heptagon with constant sign, since seven signed unit steps adding to zero modulo seven must all agree.

Take the [Ocean](OCEAN_AUDIT.md) seed $W=N\cup A\cup D$ of 367 words including the exits. Its boxes are disjoint. Let $S_j$ consist of all prefixes meeting at most $j$ seed boxes. Every prefix meets at least one.

* The 637 words in $S_2$ have a [367-cell cover](../data/phase_cells.txt). Thus no changes confined to these prefixes permit more than 2,569 occurrences. Their ordinary capacity in five-note units is exactly 367, by the same cover and the seed.
* The 2,152 words in $S_3$ allow more counts. From the starting multiplicities $7\,1_W$, let $D_0$ be the total deficit on W and $I$ the total outside it. Assign the [positive prices](../data/phase_prices.txt) to cells in the original seed boxes, zero elsewhere. Their sum on each old box is at most 100,001. Their sum on every new box in $S_3$ is at least 93,879. By summing the load constraints against these prices, $93879 I\le100001D_0$. Thus a net gain of four requires $D_0\ge62$ on this domain. Changing the labels without decreasing a prefix count frees no priced space. No such price is asserted on the remaining prefixes.

The cell sets and prices came from linear programming, maximizing the minimum price on new boxes for bounded price on old boxes. Only the checked integers matter. Adding five-cycle constraints within each old neighborhood, including extensions with independence at most two, left the numerical objective unchanged. This computation is not used as a bound.

## The overlap condition

Unlike the [offset test](../G113.md#a-gain-of-four-and-the-missing-offsets), which groups words by the two final symbols, retain which saturated cells share the **same** prefixes. Define a binary matrix $H$ with one row per distinct saturated prefix set and one column per positive prefix seen in those rows. For each physical last note $i$, let $b_i(x)$ count its occurrences over prefix $x$. Necessarily
$$
 H b_i=\mathbf1,\qquad b_i\in\{0,1\}^{\text{columns}},\qquad \sum_i b_i=v
$$
on those columns. These are ordinary integer equations. Reduction modulo two gives a quick obstruction. Whenever a unit vector at $x$ belongs to the binary row span, all seven entries $b_i(x)$ have the same parity. Each is zero or one, so $v_x$ must be seven by positivity. This argument does not assume a prescribed orientation, symmetry, or limit on the number of contacts.

The [count profile](../data/phase_counts.txt) has mass 2,574 on 967 prefixes. It has 1,282 distinct saturated sets covering 962 prefixes, and binary rank **962**. This would force every covered multiplicity to be seven. In fact 890 of them are strictly smaller. The search used an order-five signed cyclic symmetry of the seed for the counts. The contradiction allows arbitrary asymmetric physical assignments.

For a shorter check, each line of [the parity certificate](../data/phase_parity.txt) lists saturated output cells whose rows sum modulo two to a singleton of multiplicity between one and six. We extracted these by tracking row operations and removing all prefixes touched by each selected contradiction. The eleven supports are disjoint. In any repair, each support must lose at least one occurrence, even if new prefixes anywhere in the full space are permitted. Otherwise its old cells stay saturated with exactly the same members and multiplicities, so the contradiction persists. Thus at least eleven deletions from this profile and ten insertions are needed to reach 2,573. This cost and the earlier 62 refer to different starting profiles.

The [second profile](../data/phase_exact_counts.txt) has exactly 2,573 occurrences on 932 prefixes, all covered by 1,246 saturated sets of binary rank 927. Its [nine disjoint contradictions](../data/phase_exact_parity.txt) require nine deletions.

For each saved list of cells, compute the set of prefixes occurring an odd number of times over the whole search domain. Let $x$ be the original singleton, $q$ the total new multiplicity on the other odd prefixes and $s$ the sum of cell deficits. For $h$ cells impose
$$|v_x-7(h\bmod 2)|\le7(s+q).$$
When the right side vanishes the same parity sum forces each physical indicator to equal the parity of $h$. Otherwise the inequality is automatic. Both old profiles fail. New solutions can fail on different rows, so the search also checks the full binary row span before accepting a profile for further study.

## What the next search tests

For some physical row the size is at least 368. Its per-prefix counts $m_x$ lie between zero and $v_x$. On each cell the row total $m$ obeys $m\le2$ and $L_z-6\le m\le8-L_z$. The lower inequality pairs up the six remaining rows. For the upper inequality sum the two adjacent edge bounds meeting this row and two disjoint edges covering the other four rows. These conditions also hold for singleton prefixes. A separate test uses that some adjacent pair totals at least $\lceil 2(2573)/7\rceil=736$ and has cell loads at most two. Neither test suffices to decode. The target is to realize the labels, with the counts only a necessary screen.

## Verification

From the campaign with OCEAN set as in the [audit](OCEAN_AUDIT.md#reproduction), run

~~~bash
python3 -B checks/phase_lift.py "$OCEAN/pairpass3/strongest.json"
~~~

The [checker](../checks/phase_lift.py) uses Python integers. A second reviewer checked the argument and scope. The equalities use seven odd rows and the triangle-free heptagon. We infer no numerical claim on the calibration graphs. The [optional search](../checks/phase_candidates.py) takes the same input plus counts, row, row-symmetric or marked, using OR-Tools on Wick. Counts, marked and row-symmetric impose the signed rotation on the variables they track. Row tests do not require the full sevenfold profile to exist. Candidate selection can change with solver order. Only the saved profile and certificates enter the proof.
