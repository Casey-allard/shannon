# How much can three notes carry?

[Phase substitution](../G94.md#adjudication) · [Transposition test](../G95.md#adjudication) · [Two-note checker](../checks/phase_rows.py) · [Partial checker](../checks/phase_partial.py)

G94 and G95 independently proposed spending one input phase to coordinate several output notes. M100.202 assumed every phase transposed one common phrase set. Here the seven sets can be unrelated, with individual notes left open in arbitrary patterns.

**Theorem.** For $a\in\mathbb Z_7$ let $F_a$ consist of words in $\{0,\ldots,6,*\}^3$. Two labelled words must separate at a commonly fixed note whenever their phases are equal or differ by two or three steps, excluding self-comparison. At $t=3.25855$,
$$
 \sum_a\sum_{w\in F_a} t^{3-d(w)}\le 7t^2 ,
$$
where $d$ counts fixed notes. Thus the averaged phase substitution certificate cannot improve even this threshold. It is below the [audited rate](EXTERNAL.md#extending-the-final-forest). The same inequality holds for every $t$ between this threshold and $T$ by the log-convexity argument in G94 (convexity in log rate suffices). Equality in the displayed test is possible by copying the phase and leaving two notes free. With no stars there are at most **73** labelled words. Neither conclusion gives a ceiling on unrestricted codes or rules out correlated substitutions across several input notes.

## The two-note maximum is 21

Project to a seven-by-seven board, retaining multiplicities. Two occurrences in equal or neighboring cells (king moves with wraparound) must carry adjacent phases. Any two-by-two window therefore holds at most two occurrences since there is no triangle of phases. Two adjacent rows contain at most seven points by summing over neighboring column pairs. At equality every column pair has two points, hence every column has one by oddness. The phases in these columns form a closed walk of seven unit steps on the heptagon. The sum is odd and divisible by seven, forcing all steps to have the same sign.

If 22 were possible, the seven row-pair deficits from seven would sum to five. Choose a saturated pair as the first two rows, normalize its phases to the column numbers, and choose its binary first row up to cyclic shifts, reversal and swapping the two rows. The swap is reflection across their common boundary. [Enumeration](../checks/phase_rows.py) extends by every row satisfying the window bounds and the remaining deficit, including wraparound. On each of 19,539 boards, start every remaining occurrence with all phases possible. Repeatedly delete values without an adjacent phase at a neighboring occurrence. An empty list always results. This is a necessary test and needs no sufficiency assumption. An earlier diagnostic included 435 larger boards in the count of 19,974. The committed checker uses exactly 22. The lower example is $(a,j)$ at phase $a$ for $j=0,2,4$.

An independent reviewer recovered 21 by a different enumeration. In phase order $0,2,4,6,1,3,5$, each cyclic triple has a disjoint independent union of size at most ten. Indeed a pair of rows in an ordinary separated square holds at most three, giving at most ten overall. At size 22 the seven triple deficits total four. The independent check used a tight triple, its possible partitions, and extension to the other phases. The proof above does not depend on that run.

## Two-note slices with blanks

Call a two-note word with one blank a stripe. Filling means expanding each blank independently by $0,2,4$, preserving separation. Counts in this section refer to filled size $21-d$.

1. If there are $l>0$ all-free words, then $l\le2$. One consumes nine places and leaves only the two neighboring phases. Their other words form an ordinary separated square together, so contribute at most ten. Two all-free words consume eighteen and leave nothing. Thus $d\ge l+1$.
2. **Crossed stripes cost at least one place.** If both directions occur, place one stripe of each direction at phases zero and one by symmetry. Phases three and five must avoid both and each other. Their combined points lie in a four-by-four rectangle outside the two forbidden neighborhoods and contribute at most four by tiling with four two-by-two windows. Delete the smaller of these two phases, of size at most two. In the cyclic phase order above the other six split into two consecutive triples. Each contains exactly one of phases zero and one. Within either triple, a stripe fills three points of a column or row. No other word in the triple can meet that line or either neighbor, by separation before filling. The four remaining lines give at most six more points. Total size is at most $2+9+9=20$. This argument from independent review replaces an enumeration.
3. In a crossed slice, parallel stripes have pairwise separated fixed letters. Their phases all neighbor a phase of the other direction, hence are equal or at distance two. In particular there are at most three per direction.
4. If $p$ parallel stripes satisfy $p>2d$, their fixed letters are **distinct**. Fill everything except those stripes. Restrict their free axis to each adjacent pair of letters and delete that axis, keeping each stripe once per restriction. Total size over the seven restrictions is $2(21-d)+p>42$. Each restriction has at most seven by the one-dimensional window argument, and a size-seven one has one occurrence per letter. All $p$ stripes occur in it.

## Three-note counts

An all-free triple leaves only two neighboring phases, whose other words together form an ordinary partial code. The sum of $T^{-d(w)}$ on that code is at most one by the [wave handle](WAVES.md) and orthogonality. Thus the weight is at most $t^3+T^3<7t^2$ (use $T<3.32$).

Otherwise let $a_i$ count words fixing only axis $i$, $b_i$ words free only on $i$, and $c$ full words. Write $h=\sum a_i$, $B=\sum b_i$ and $A=9h+3B+c$. For each axis $i$ and each adjacent pair of letters keep the words fixed there in the pair or free there, erase that axis and fill remaining blanks. Separation survives, so each resulting two-note slice has size at most 21. The sum of its seven deficits is
$$
 D_i=147-2A-3(h-a_i)-b_i.
$$
Indeed a word free on $i$ contributes seven times its remaining expansion, compared with six for twice its full expansion. In particular $A\le73$. The target weight is
$$
 W=A+(t^2-9)h+(t-3)B.
$$
For $A\le63$ each filled unit has weight at most $t^2/9$, so $W\le7t^2$.

For $h>0$ there are at most two occupied one-letter directions, since representatives from three would require a phase triangle. In one direction alone there are at most seven by the one-dimensional window argument. With two directions each has at most three as in the crossed-stripe argument. Now $D_i\ge3a_i+\mathbf1_{a_i=1}$. The all-free occurrences in these slices total $2a_i$, with at most two per slice. When $a_i=1$ they occupy two different slices. Also for $a_i=0$ and $a_j>0$,
$$
 3D_i\ge 2b_j.
$$
Indeed every occurrence from $b_j$ in a slice across $i$ crosses a stripe from $a_j$, so at most three such occurrences can appear and the slice costs a deficit. The [rational check](../checks/phase_partial.py) loops through $64\le A\le73$, sorted $a$ and all $b$ with $b_i\le147-2A-3h-\mathbf1_{a_i=1}$ and $9h+3B\le A$. These inequalities exclude $W>7t^2$ for $h>0$.

## Comparing the two projections of every stripe class

Now $h=0$. The same integer bounds leave 31 sorted cases with $W>7t^2$, all at $A=69,70,71$. Here is the remaining finite test, with no phase guessing.

Fix axis $i$ and write $m=b_i$. Let $r_l$ count filled contributions from words **fixed** at letter $l$ on that axis. For the two other axes $j,k$, let $x_l,y_l$ be the numbers before filling from $b_j,b_k$ fixed there. Then
$$
 r_{l-1}+r_l=21-m-d_l,\qquad 3(x_l+y_l)\le r_l,
$$
where $d_l$ is the deficit of this slice. Enumerate nonnegative $d$ of sum $147-2A-m$. The odd cycle gives $2r_l=\sum_{s=0}^6(-1)^s(21-m-d_{l-s})$. Rotate to the least $r$, a permissible relaxation since only rotation-invariant summaries will be compared. Enumerate all $x,y$ of the given totals under the displayed caps. The adjacent sums of $x,y$ are the two stripe counts. If both are positive require $d_l>0$ and each count at most three.

The same class of $n$ words free on one axis produces two marginal arrays $x,x'$ on its fixed axes. For each array save five numbers.

- $C$ is an adjacent-pair cover cost of its support. Use half of each edge for full support. Otherwise cut at a missing letter and cover each first uncovered letter with its successor.
- $S$ counts supported letters and $P$ is the largest adjacent sum.
- $U$ is the largest adjacent sum exceeding twice the corresponding deficit, or zero if none.
- $V$ is the largest adjacent sum when the other stripe direction occurs in the same slice, or zero if none.

With primes for the opposite marginal, the necessary tests are
$$
 n\le2CC',\qquad P\le2C',\qquad U\le S',\qquad V\le C'
$$
and their reversals. The first two follow by covering with two-by-two windows of capacity two. The third uses distinctness in item 4 above. The last uses separation in item 3. Keeping the pair of summaries together on each of three axes, the checker tests every mutually compatible triple of pairs. None survives. This completes the bound for partial words.

## Scope and next test

This excludes the entire one-input, three-output averaged weight test, including heterogeneous phase shapes, stars, and products of these substitutions whose weight sums multiply. It does not automatically extend to substitutions chosen jointly across notes. The heptagon matters twice, in the winding of saturated rows and in the seven-phase triple partition. Neither step assumes a general graph theorem about W32.3, the pentagon (including keyed codes), or the Haemers graph.
