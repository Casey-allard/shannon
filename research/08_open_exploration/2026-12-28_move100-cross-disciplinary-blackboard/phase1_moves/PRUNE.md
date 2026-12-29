# What must change in the twenty-pattern construction?

[G126](../G126.md#adjudication) left short trees open. [INTERFACES](INTERFACES.md) allowed the physical marker contacts to matter. Here are two separate tests for [REUSE](REUSE.md). They address the possibility of changing the times of the decisions or filling unused positions without disturbing the old assignments.

## Price of every choice of six trees

**The twenty rows cannot certify the current benchmark by adjusting sizes, binary splits, repeat counts or final common runs alone.** Use exactly the five intervals and rotations of REUSE with arbitrary nonempty unrotated binary trees replacing its six $V_n$ occurrences. Apply the same group rule to every use of a given interval. Permit any finite number of common prefix copies at each join and an optional extra stopping choice after exhausting all reserved copies. It may be assigned to both labels of any pentagon edge. Also allow arbitrary common prefixes from the 32 isolated letters at the leaves with the same stopping convention. Weight unused positions by one. The total pattern weight at $R=3.25885888402^5$ is at most one. This is a bound on this particular certificate, not on arbitrary codes over the physical letters.

Write $E_i$ for the indicator of labels $i,i+1$ modulo five. A stopping choice can be shared between them since they need no separation from one another. At a leaf, with $p=32/R$, the sum for $m$ reserved sites is bounded coordinatewise by
$$
 (1-p^m)(5,5,330,330,5)/(R-32)+p^m E_i .
$$
This follows from the geometric series. Without the core, working at $R-32$ gives the first vector directly. At a join with children $a,b$ use
$$
 p=a_0b_0,\quad
 N=(a_0 b_3+a_3 b_0,a_1 b_3+a_2 b_1,a_2 b_2,a_3 b_3,a_4 b_2+a_3 b_4).
$$
The same formula uses $N/(1-p)$ in place of the first vector. The original finite expression $N\sum_{j<m}p^j+p^m E_i$ is monotone. If $p=1$ on the extreme inputs below, $N=0$.

**Pruning.** Every unrotated subtree is dominated by a convex combination of edge indicators and ordinary unlimited-repeat trees, possibly with fewer leaves. For ordinary trees write the weights as $(x,x,1,1,x)/y$. Their nonconsecutive pair sums are at most one by $y\ge1+x$ and $y\ge2x$ (for $x\le1$ the first suffices, for $1<x<1.5$ the handle in G126 gives the second by Bessel, and for $x\ge1.5$ use its induction).

For two mixtures the normalized join is a mixture of the normalized extreme joins with weights proportional to the product probabilities times $1-p$. A zero denominator on an extreme pair contributes zero numerator. Joining ordinary trees gives another ordinary tree. With either child $E_2$ the other child passes through unchanged. For another edge indicator the table lists the output numerators as entries of the other vector $v$, with dots for zero. Divide by $1-v_0$ in rows 0 and 4 and by one otherwise.

| Edge index | Left child fixed | Right child fixed |
|---|---|---|
| 0 | $v_3,v_3,.,.,.$ | $v_3,v_2,.,.,.$ |
| 1 | $.,v_3+v_1,v_2,.,.$ | $.,v_2,v_2,.,v_4$ |
| 3 | $v_0,.,.,v_3,v_2+v_4$ | $v_0,v_1,.,v_3,v_3$ |
| 4 | $v_3,.,.,.,v_2$ | $v_3,.,.,.,v_3$ |

Each is dominated by a mixture of edge indicators using the nonconsecutive pair bounds. For instance on the right in row 3 use mass $v_3$ on 34 and the balance on 01. On the left in row 3 cover 0 and 3 by 40 and 34 respectively, assigning their slack to either edge. This proves the induction. The same argument permits switching between different such child pairs after a common prefix, since each new choice is a convex mixture of the normalized exit and the continuation.

**Finite envelope.** By the fractional cover in G126 every ordinary tree of size at least 116 is dominated by a mixture of edge indicators. For the remaining sizes [prune.py](../checks/prune.py) checks dominance by interpolating between consecutive points of a rational polygon in the two coordinates (light weight, heavy weight). Its endpoints are $E_2$ and the average of the other four edges. This leaves only six additional vectors. They need not themselves be achievable.

The outer score is multilinear in the first four positions and the last vector, including a constant for blanks. For the last rotated join test both the edge stops and its normalized value on the last two inputs. Monotonicity and the same mixture identity justify the enlarged envelope. The checker reads the original twenty patterns and tests 1,786,202 inequalities by integer multiplication. Run from this campaign with Python 3.11 or later.

~~~bash
python3 -I -B checks/prune.py
~~~

## Filling the terminal choices and checking every physical input

Here is a complementary **maximality** result. Use the fixed disjoint intervals of REUSE. At a leaf reserve a positive number of sites. Before an ordinary letter allow the 32 common choices on each preceding site, leaving later sites blank. Add the all-common choice to both labels 2 and 3. At each ordinary join reserve any positive number of child pairs, use the usual common 00 repeats and a normal exit, and add the entire run of common pairs to both 2 and 3. At the last special join only, put that terminal run in 4 and 0 before its final rotation. These additions preserve separation. At the first differing repeat count, 00 separates from every exit. Identical terminal runs shared across labels occur only on adjacent labels. The same argument works at the leaves. Every completed message still occupies at least one site.

**No additional partial message on this layout can separate from every old message after these completions**, even using arbitrary words from the whole five-pitch channel, with arbitrary blanks. This refers to the completed layout. It does not preclude deleting and replacing messages or changing how the remaining space is filled.

Call a label touched if some partial choice in it fails to separate from the candidate. Fill candidate blanks arbitrarily, which can only make separation easier. Skip a common prefix as long as the input touches it. The [exact check](../checks/complete_reuse.py) finds 9,271 five-pitch words touching no common word. Their inclusion-minimal sets of touched labels are
$$
 P=\{014,012,034,23\},
$$
where strings denote sets. Exhausting the leaf with common choices gives 23 as well. At a join pick contained child sets from $P$. If both include 0, continue using 00. Otherwise collect every exit label with a pair in the Cartesian product. Each result contains a member of $P$, so this holds for all ordinary binary trees. In the last rotated join the analogous list after rotation is $\{034,014,234,12\}$, including the rotated terminal 12. Every one of the $4^5$ combinations across the five intervals touches an entire row. Disjoint intervals let the witnesses coexist. This proves the assertion without assuming a product distribution for the candidate.

Use the [pinned Ocean inputs](OCEAN_AUDIT.md#reproduction) from the Ocean directory.

~~~bash
python3 -I -B "$checks/complete_reuse.py" "$tmp/atoms.json"
~~~

Together these results point to changing the actual row choices conditional on earlier physical letters. Neither a maximal family nor a price bound for a fixed table decides the capacity.
