# No two-input three-output improvement, even without symmetry

**Theorem.** With the [diagonal convention](DIAGONAL.md), $M(3,2)\le157$. Thus the guaranteed increment $M(3,2)/49$ is at most $157/49<3.205$. In particular the proposed 160 occurrences cannot coexist. This ceiling concerns the two-input substitution. It gives no upper bound on unrestricted capacity by itself.

[G99](../G99.md) investigated intersections of winding strips. [The stripe and wave arguments](STRIPE.md) tested translation symmetry. We remove the fixed phase assumption by first letting each input row choose its own triple, then comparing local copies of coordinates even through incomplete strips. Neither the stripe integer programs nor the census of 33-word cubes is used.

All letters are residues modulo seven. An edge is an adjacent pair. Two strings are confusable if they agree or are adjacent in every coordinate. Occurrences carry two input letters and three output letters. Confusable outputs of distinct occurrences require distinct confusable inputs. In particular over an output edge cube all input labels are distinct and form a clique of size at most four. Restricting one output to an edge and erasing it preserves this rule, including multiplicities of output locations.

## A limit on input concentration

Fix an output edge on the third coordinate, forming a slab with remaining coordinates $X,Y$. Call it dense at size at least 46. In a dense slab **no input edge in one coordinate can contain 22 occurrences**. If it did, retain 46 occurrences including 22 of them. Write $r_i$ for counts by the first input letter. We use the [one-input square upper bound 21](PHASE_ROWS.md#the-two-note-maximum-is-21) twice.

* On three separated rows $i,i+2,i+4$, keep just the second input letter. For confusable outputs the row must agree, so the retained labels are distinct and adjacent. Thus $d_i=21-r_i-r_{i+2}-r_{i+4}\ge0$.
* In each row independently select a triple of separated second letters of maximum total multiplicity. Keep just the first input letter. Confusable outputs now require distinct adjacent rows. Averaging over triples in each row gives $\sum_i\lceil 3r_i/7\rceil\le21$.

The deficits sum to nine. Two successive triples cover all rows except one, giving $r_{i-1}=4+d_i+d_{i+1}$. The [checker](../checks/slabs.py) loops over the 5,005 weak compositions of nine, retains 217 profiles passing the second inequality, and finds maximum adjacent sum 17. This contradicts the retained 22. Both input axes admit the same argument. The bound 17 here is for the retained size 46.

## Each dense slab assigns the two directions to different inputs

Call the seven strips fixing a $Y$ edge horizontal, varying $X$. Define vertical strips symmetrically. Two consecutive faces of a strip (two successive values of its varying letter) have combined size at most four. So each strip has size at most 14. The sum of deficits from 14 in either direction is at most $98-2\cdot46=6$. In particular each strip has at least eight occurrences and at least four strips in each direction are heavy, of size 13 or 14.

By the [winding argument](DIAGONAL.md#what-a-positive-increment-needs) every heavy horizontal strip copies $X$ onto exactly one input by a map $X\mapsto\pm X+c$. For clarity, on either input coordinate adjacent faces together project inside an edge. If a face is empty, lift the remaining path to integer steps of size at most one. Otherwise choose representatives around the ring and lift their steps. A nonzero winding requires seven equal signed unit steps, forcing each face projection to be a singleton by its two neighbors. In the zero winding case extend the closed lift to every symbol of each face using its unique signed offset from the representative. Adjacent faces lift consistently since their union lies in an edge. If both coordinates lift, parity in each preserves distinctions within consecutive faces. Each of four bit pairs can then occur at most three times, contradicting 13. If both wind, each face has at most one occurrence.

The other input ranges in one fixed edge on the whole strip. Indeed each face has at most two labels, at least six consecutive faces have two, and consecutive double faces use the same edge. Any singleton is also within that edge.

At a heavy horizontal and heavy vertical crossing, at least three occurrences lie over the common square, since any two consecutive faces of a heavy strip have at least three. Each input therefore takes two values there. If the strips copied the same input coordinate, their other input edges would coincide. At least $13+13-4=22$ occurrences would lie over this input edge, impossible by the concentration bound.

Thus all heavy horizontals copy the same axis $a$, and all heavy verticals the other axis $b$. Moreover all horizontal maps agree. At each heavy vertical they send its $X$ edge to the fixed $a$ edge of that vertical. Two dihedral maps agreeing on two distinct edges as sets coincide. Likewise the vertical maps agree. Write the common prescriptions as $a=f(X)$ and $b=g(Y)$.

## How far each prescription extends

Consider $a=f(X)$. An error can occur only at a row $Y=y$ with neither incident horizontal strip heavy. Those two light strips consume at least four deficits. At most one other strip is light. On one side of $y$ the next two strips are therefore heavy. Reflect if necessary so these are the edges starting at $y+1,y+2$.

Row $y+2$ is doubly covered. Its input $a$ equals $f(X)$, and its input $b$ lies in both fixed edges $g(\{y+1,y+2\})$ and $g(\{y+2,y+3\})$. Hence at each $X$ this row has at most one occurrence. The strip starting at $y+1$ has at least 13 occurrences and six or seven double faces. Consequently row $y+1$ has occurrences at every $X$ with at most one exception, and none missing if that strip is full.

If a neighbor is missing at $X=t$, only $X=t\pm1$ in row $y$ can have errors. All other positions see both $f(X-1)$ and $f(X+1)$ on the neighboring row, forcing $f(X)$. At either possible error position at least two of the three neighboring values remain, leaving at most one incorrect $a$. The other input ranges over at most two symbols in a cell, so there are at most two erroneous occurrences there.

If two rows are uncovered then at least three strips are light, all heavy strips are full and the argument gives no errors. Likewise if any horizontal strip has size at most ten, an uncovered row would require a second light strip and again all heavy strips would be full. In summary:

* Errors occur on at most one row, at at most two positions two steps apart, each with at most two erroneous occurrences.
* A strip of size at most ten in this direction makes the prescription exact everywhere.

These statements hold with either choice of varying coordinate.

## Compatibility across perpendicular slabs

Take any two dense slabs $S$ fixing a $Z$ edge and $U$ fixing a $Y$ edge. Their common strip has size $L\ge8$ and varies in $X$. Suppose they disagree on which input copies $X$. Then the same input $a$ has prescriptions $f(X)$ from $S$ and $h(Z)$ from $U$.

At occurrences satisfying both, $X$ lies in the edge $f^{-1}(h(\text{fixed }Z\text{ edge}))$. Thus there are at most four such occurrences in the common strip. The $h(Z)$ errors occur at one possible $X$ and at most one of the two consecutive $Z$ values, hence at most two occurrences. The $f(X)$ errors contribute at most four. This gives $L\le10$. But now the strip of size at most ten in $S$ makes $f(X)$ exact, giving $L\le6$, a contradiction.

This comparison of one input at a time repairs an earlier gap. Merely finding some heavy intersection for each pair of directions would not guarantee a consistent choice of three slabs.

## Conclusion

At 158 occurrences, summing slab sizes in any fixed direction gives $316>7\cdot45$. Choose one dense slab in each direction. Every pair agrees on its common varying coordinate. Each slab assigns its two varying coordinates to distinct inputs, forcing three pairwise distinct input coordinates. Only two exist. Deleting excess occurrences handles all larger sizes.

The seven-step winding and the two-note square bound are specific to this channel. No ceiling is inferred on the pentagon, its keyed codes, W32.3 or the Haemers graph. For reproduction run both `python3 -B checks/phase_rows.py` and `python3 -B checks/slabs.py` from this campaign. The geometric argument is written, with the arithmetic and the square enumeration checked separately.
