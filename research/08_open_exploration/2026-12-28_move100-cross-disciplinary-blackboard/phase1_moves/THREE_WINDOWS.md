# A free middle interval in a three-part code

The [G119 construction](../G119.md#codex-extension-by-balanced-recursion) paired two equal trees and always used both. Allow three different trees and let each message leave any subset of them unused. This gives **above 367.521234 per five-note block** on the 707 words of [THREE](THREE.md#a-construction-on-707-words). The supremum of the resulting test is at most 367.521235. These figures use a fixed internal ordering. A rotation inside the third tree then raises the lower rate to **above 367.521452**, still below the audited Ocean rate.

## Construction

Build three balanced trees with 14, 28 and 39 leaves, respectively. Use the five binary join rules in G119, with zero through nine copies of the common prefix at each join. In each part choose a group according to one of the following nine strings.

~~~
000  210  420  131  341  0*3  322  234  203
~~~

The middle part of 0*3 is entirely free. Against 000, 210 and 420 the final groups 3 and 0 separate. Against 131 and 341 the final groups 3 and 1 separate. Against the remaining three strings the initial group 0 separates from 3 or 2. Every other pair also has two nonconsecutive labels at some common position. Here and throughout, a separated group pair has cyclic distance two on five labels.

Reserve a fixed interval as long as the longest expansion of each tree. Pad shorter expansions by free blocks. Thus the three start positions agree across messages. Within a tree the unequal-length guarantee from G119 still applies. Distinct possibilities for a single string separate by an internal choice. Two different strings separate even when some earlier part is entirely unused. This proves separation using the original channel without giving the receiver any length or phase information.

At $r=335.521234$ assign each occupied noncore block cost $r^{-1}$, each free site cost one, and sum over physical choices. For each leaf the weights are $(z,z,h,h,z)$ with $h=330/r,z=5/r$. For children $(h,z),(v,w)$ the new pair is
$$
 (hv,hw+zv)\sum_{i=0}^9(zw)^i.
$$
The [rational check](../checks/three_weights.py) rounds both components down to multiples of $10^{-24}$ after each join. The sum of the nine products exceeds $1+1.6\cdot10^{-7}$. By continuity increase $r$ slightly. For any length at least the total reserved layout, fill all free sites and the tail in order with a noncore code of the remaining size. Each pattern uses at least one block. Induction on length gives at least $c r^n$ choices for some $c>0$. Choose common positions freely and restore the 32 shared words there, giving $c(32+r)^n$ by the binomial theorem. The per-note rate exceeds 3.2587908.

## Scope and upper test

Take any three fixed binary trees with arbitrary positive numbers of leaves and any finite prefix caps. Keep the displayed orientation of the five groups at every internal join. Allow any separated family of length-three patterns on the five labels and stars, with all choices independent within each group. This includes any permutation of the parts and any separate cycle symmetry at their roots. The claim concerns the sum-of-products rate test with this separation rule. Extra physical separations, independent relabeling inside trees, message-dependent trees and four or more parts remain outside it.

At $R=335.521235$ replacing every prefix sum by its geometric limit increases both outputs. Write $x=z/h,y=1/h$ for those limits. For $n$ leaves, $x=n/66$ regardless of tree shape. At a split $i+j=n$,
$$
 y=y_i y_j-ij/4356.
$$
The check below proves positivity at every join, which also verifies convergence of the geometric sums by induction. Compute lower bounds $b_n$ on all $y$ by taking the minimum over all splits and rounding down to multiples of $10^{-24}$ through $n=229$, starting at $R/330$. Set $a=b_{115}/115$. The checker verifies $b_n\ge an$ for $115\le n\le229$. For larger $n$, use induction.

* If both children have size at least 115, the lower bound is $(a^2-1/4356)ij\ge a(i+j)$ since $1/i+1/j\le2/115$.
* For $i\ge115$ and $j<115$, use $(b_j-1)/j\ge1/115+1/(4356a)$ to obtain $ai b_j-ij/4356\ge a(i+j)$.

Thus for $n\ge115$ both $h$ and $z$ are bounded above by the pair $(1/b_{115},115/(66b_{115}))$. The resulting 115 pairs are rounded **up** to multiples of $10^{-11}$. This reduction follows from the induction, with no assumed tree cutoff.

The [integer enumeration](../checks/three_outer.cpp) builds the separation graph on all $6^3$ strings. It enumerates maximal cliques by pivoting on a candidate or already excluded vertex. Every new maximal clique must include some remaining vertex outside the pivot's open neighborhood, since otherwise the pivot could be added or the clique was already covered. Moving each processed vertex into the excluded set prevents duplicate branches. Nonnegative weights make maximal cliques sufficient. There are 167,089,496 such families and 21,167 distinct polynomials after grouping the digits into background, small and star. Each string accepts at least eight of the 125 cyclic output cells, with disjoint accepted sets inside a clique. Thus at most 15 terms contribute, fitting the four bits per coefficient. Products and sums fit in 128 bits since $15(10^{11})^3<2^{128}$.

For each rectangular region of the three index ranges, bound each variable by its largest value in that range. Discard polynomials already bounded by one, bisect a longest range for the others and require all singleton regions to pass. Every region passed. The all-star pattern has weight one and gives no strict gain. This bound is specific to the stated grammar, with no assertion about the capacity of the full channel or a calibration graph.

## Crossing that ceiling by changing orientation

Keep the nine strings above. Use balanced trees of 10 and 28 leaves for the first two parts. In the third part take balanced trees of 4 and 39 leaves. For a vector of five groups let $\sigma$ present them in the order $2,3,4,0,1$. If $J$ denotes the binary join in G119, use
$$
 \sigma J(\text{tree}(4),\sigma\,\text{tree}(39)).
$$
The rotation preserves separation and the unequal-length guarantee. Keep the same bound of nine common prefixes at every join. The changed order within the join makes the five weights asymmetric. For left and right vectors $L,D$ each parent weight is the sum of $L_iD_j$ over its listed digit pairs, multiplied by $\sum_{t=0}^9 (L_0D_0)^t$. At 335.521452 the rational checker gives excess above $1.5\cdot 10^{-7}$, so the same transfer gives a per-note rate above 3.25879122.

This is a concrete failure of restricting the search to a single internal orientation. There is no assertion of optimality for the rotated construction. Both codes are physical lower constructions based on the heptagon seed, and the upper calculation bounds only the fixed-orientation test. Neither supplies a universal obstruction for the calibration graphs.

### Reproduction

Run from this campaign on Wick with the GNU C++ library. The checker uses its bitset iteration functions.

~~~bash
tmp=$(mktemp -d)
python3 -I -B checks/three_weights.py > "$tmp/weights"
g++ -std=c++17 -Wall -Wextra -O3 checks/three_outer.cpp -o "$tmp/check"
"$tmp/check" < "$tmp/weights"
unlink "$tmp/check"
unlink "$tmp/weights"
rmdir "$tmp"
~~~
