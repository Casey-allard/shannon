# Reusing insertion regions across arbitrarily many blocks

[Four windows](FOUR_WINDOW.md) yields many competitors for a cut.
For any separated C of length n take $A\subseteq C$, $V=N(A)$,
$D=C\cap N(V)$ and $B=C\setminus D$. Write $\Theta(V)$ for
capacity of the induced confusability graph, zero for the empty set.
Then
$$
 \Theta(C_7)^n\ \ge\ |B|+\Theta(V).                          \tag{1}
$$
This right side is exactly the capacity on $B\cup V$. All cross
pairs separate. On r blocks, use every pattern of V positions and B
positions. Different patterns separate at a differing block. Within
one pattern with j V positions, distinct B strings already separate,
so the exact count is $|B|^{r-j}\alpha(V^{\boxtimes j})$. Sum over
patterns. The binomial theorem gives the upper rate immediately.
For the lower rate use $\alpha(V^{\boxtimes j})\ge c_s s^j$ for
every $0<s<\Theta(V)$ with some $c_s>0$, by repeating a finite
witness and padding the remainder. Take roots then $s\uparrow\Theta(V)$.

Thus even **one** witness of size W in j powers gives the root
$(|B|+W^{1/j})^{1/n}$. To beat a proposed lower endpoint t the test
is $W^{1/j}>t^n-|B|$. Merely exceeding $|D|$ beats the starting
code's root, which may be lower than t. Using only the all-V pattern
as a replacement and then passing to a limit misses the binomial
gain. Conversely exact maximal size of C in one block implies
$\alpha(V)\le|D|$, and does not imply $\Theta(V)\le|D|$.

Translation averaging on all powers gives $\Theta(V)\ge v\Theta(C_7)^n$,
$v=|V|/7^n$. If $\Theta(C_7)=T=\vartheta(C_7)$, then
[Edge survival](EDGE_SURVIVAL.md#improving-the-transfer-exponent)
gives $v\ge(|A|/T^n)^{11/12}$ for nonempty A and hence
$\Theta(V)\ge |A|v^{-1/11}$. In (1) this does not contradict
equality by itself. The translation bound already gives at least
as much under that hypothesis.

## A ceiling for interval restrictions of the 367 seed

Use [these 367 words](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json).
On each of their five coordinates take either all seven symbols
or one cyclic interval of length 1 through 4. At least one coordinate
must be restricted. Keep **all** seed words meeting the conditions
as A. Then
$$
 \boxed{\vartheta(V)\le |D|.}                              \tag{2}
$$
This is a computer-assisted finite cover proof. It does not assume
the seed is maximum. It implies a statement about unbounded lengths.
Take a Cartesian product of any number of these cuts, with a possibly
different nontrivial restriction and isometric copy of the seed in
each block. Both neighborhoods and D factor. The cover bounds multiply,
so even arbitrary correlated insertions in powers of the product V
cannot improve the starting root by (1).

## Proof of the certificate

The [checker](../checks/window_cover.py) checks pair separation,
then forms a bit mask for each word's neighbors in D, using
coordinatewise distance at most two. Union over the selected words
gives D exactly. The following covers bound theta by monotonicity,
multiplicativity and subadditivity on vertex covers.

1. A header interval of width 1 or 2 reaches at most four consecutive
   symbols, covered by two edges. Width 3 or 4 reaches at most six,
   covered by three edges. An unrestricted coordinate costs at most
   $T<3318/1000$. The checker rounds the product upward to an integer.
   For each starting position it groups widths 1 and 2, or 3 and 4.
   If the shorter choice already has enough blockers to pay for the
   common cover, any combination of those extensions is also certified
   by inclusion. Otherwise it splits until decided.
2. Empty masks cost zero. Each separate ternary box costs at most
   $2^5$ by a product of edge covers.
3. For the remaining masks cover a coordinate by four edges starting
   at $t,t+2,t+4,t+6$ modulo seven. On each edge, project the union
   of boxes meeting it down to the remaining coordinates. Its product
   with the edge covers that portion even when some boxes meet only
   one endpoint. A center meets edge $x,x+1$ precisely when its
   symbol lies in $x-1,x,x+1,x+2$. Recurse on the filtered centers.
   Take the best of the valid covers across coordinates, offsets
   and individual boxes. A nonempty zero-coordinate projection
   costs one.

The exhaustive count is $29^5-1=20,511,148$ interval descriptions.
The four branches (common box bound, empty, individual cubes,
recursive cover) certify respectively 9,924,404, 5,512,724,
5,065,422 and 8,598 descriptions.

The exclusion is for the indicated V and B. It does not cover
arbitrary subsets inside an interval, mixed restrictions across
blocks, unrestricted seed factors, or the entire unblocked region
$U=G\setminus N(B)$ which can be larger than V. Equation (1) holds
with U in place of V, even for an arbitrary separated B. The
[unrestricted seed](LABEL_RETURN.md) covers the entire torus and
$T^5>367$. A productive test must compare the new region's capacity
to the full price $t^n-|B|$. No claim is made about changing Ocean's
schedule.
