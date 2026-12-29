# The diagonal profile test has an exact converse

Keep the [profile](PROFILES.md) admissibility rule. Confusable output labels require confusable inputs, including equality in both alphabets. Change the mixed kernel to charge only equal inputs. Unlike B168, we can use a joint auxiliary graph on the entire input. This avoids any assumption about a complementary spectral value at one letter.

Let $G=C_7$, $c=\Theta(G)$ and $T=\vartheta(G)$. For $r\in[3,7/2]$ and a probability law on occurrences of length-$m$ inputs $x$ and length-$j$ outputs $z$, set
$$
 E_0=(7/r)^m\Pr[x=x',\ z\sim z']
$$
for independent draws with closed confusability. Then
$$
 c\le r\quad\Longleftrightarrow\quad E_0\ge r^{-j}
 \text{ for all }m,j\ge0\text{ and admissible laws}.
$$

### Exact finite value

Write $M(j,m)=\alpha(G^j\overline{G^m})$, taking the complement **after** the strong power. Then the minimum of $E_0$ is $(7/r)^m/M(j,m)$. Indeed, on admissible pairs the charged event coincides with closed confusability in this mixed graph. Motzkin–Straus gives the lower bound. Conversely every independent set here is admissible since a confusable output pair requires distinct confusable inputs. Uniform weights attain equality.

For all nonnegative $m,j$ one has
$$
 \frac{M(j,m)}{7^m}
 =\inf_W \frac{\alpha(G^j W)}{\alpha(G^m W)}
 \le c^{j-m},
$$
with nonempty finite graphs $W$. This is the transitive case of the reciprocal [relative fractional independence number](https://www.sciencedirect.com/science/article/pii/S0012365X26003596). The [finite join](TRANSFER.md#one-minimizing-point-for-every-auxiliary-graph) gives the inequality against each ratio. Take $W=\overline{G^m}$ to attain it by the diagonal and theta. For the final bound take $W=G^q$ and iterate $M(j,m)/7^m\le a_{q+j}/a_{q+m}$, where $a_i=\alpha(G^i)$. If $j>m$, step up from $m$ by $j-m$ and take roots. If $j<m$, step up from $j$ by $m-j$ with the reciprocal inequality. Both use Fekete, without any limit of successive ratios.

For $j\ge m$ this suffices when $c\le r$. In the other direction we can go beyond theta. For $m\ge j$,
$$
 M(j,m)=7^j2^{m-j}.
$$
For each output edge cube (a product of adjacent pairs), the occurrences over that cube have distinct inputs which form a clique in $G^m$. Thus they number at most $2^m$. Summing over all $7^j$ cubes counts each occurrence $2^j$ times. Conversely take every output and copy it into the first $j$ input coordinates, filling the remaining coordinates independently from fixed edges. This proves the bound for $j<m$ throughout $r\le7/2$. Necessity already follows at $m=0$ using ordinary codes. No new upper bound follows without a test over unbounded output lengths.

### Rigidity of saturation

Every maximum independent set in the case $m\ge j$ is the construction above up to coordinate permutations and letter dihedral symmetries. This assertion concerns sets, not all optimal probability laws.

All output cubes saturate. The input image of each is an entire edge cube since its projections have size at most two. For $j=0$ this suffices. Otherwise fix adjacent pairs in all but one output coordinate. Let $B_t$ be the set of inputs over the resulting face with the remaining output symbol equal to $t$. Then $B_t,B_{t+1}$ are disjoint and their union $C_t$ is an input edge cube. Odd periodicity forces all $|B_t|=2^{m-1}$. The $C_t$ cannot be constant, since then the two halves would alternate around an odd cycle.

Two distinct consecutive cubes intersect in at least half their size. They must therefore differ in just one axis, and their common face is exactly the shared $B_t$. The other half in each is the opposite face. Propagating forward, every $B_t$ is a face perpendicular to that same axis with the same other edges. Indeed in a new cube containing such a face, all two-element projections are already fixed. The remaining symbols take seven unit steps around the heptagon, hence all steps have the same sign. So the map taking output cube indices to input cube indices carries every coordinate line onto a coordinate line with slope $+1$ or $-1$. Index each edge by its starting symbol in the positive cyclic order.

Any two intersecting output cubes have intersecting input cubes. Each output vertex occurs, since the sums of occurrence counts on cubes are constant and the incidence operator is a tensor product of invertible $I+\mathrm{shift}$ matrices on the odd cycle. Thus input cube indices differ by at most one in each position whenever output indices do. Two parallel neighboring lines must use the same moving input axis, since otherwise a constant would have to be within one of every heptagon symbol. Their orientations agree by the same argument applied to the difference of opposite slopes. Their phases also agree since shifting one line parameter by $0,1,-1$ must always leave differences in $\{0,1,-1\}$. Connectivity propagates this throughout the grid. Distinct output axes use distinct input axes, since otherwise two simultaneous steps could add to two. Unused input axes are constant on the cube grid.

Intersect the cubes containing an output vertex. The copied axes each prescribe a single symbol, and the remaining axes range over the fixed edges. Every allowed input in this intersection occurs since the constant vertex counts are $2^{m-j}$. This proves rigidity.

### Guaranteed increments

For fixed positive $d$, the numbers $M(m+d,m)/7^m$ increase weakly in $m$ since the infimum restricts the auxiliary graph to a multiple of $G$ at the next step. They lie between $a_d$ and $c^d$. Any witness of size $M$ is usable repeatedly. From a length-$n$ ordinary code with $n\ge m$, join its first $m$ letters to the complementary labels by a uniform translation. Some translation yields at least $M/7^m$ times the size in length $n+d$. Thus even an improvement witnessed at a very long input length pays that initial cost just once.

### A one-sided delay

The [delay](TRANSFER.md#delaying-the-second-component) works with one side grouped into a disjunctive power. For nonempty $Y,Z$,
$$
 \Theta(Y\vee Z)\ge\alpha(Y^{\vee k} Z^k)^{1/k}.
$$
Transmit successive $k$-blocks as $(y_i,z_{i-1})$ with fixed boundaries. If the first differing pair fails to separate in the output, its $y$ words agree or have some adjacent letters. Hence the current $z$ words separate in some position. To avoid separation at that position in the next block the next $y$ letters must be adjacent, forcing another separation in $z$. The final fixed $y$ words make this impossible. Taking arbitrarily many blocks proves the estimate.

For $Y=\overline G$, $Z=G^{d+1}$, the right side is $M((d+1)k,k)^{1/k}$. It converges to $7c^d$ by the upper bound just proved and the product lower bound $7^k a_{dk}$. Thus this entire family of delay inputs has a known ceiling in terms of the ordinary capacity. Improving the single-block grouping obstruction by increasing delay block size need not yield a new rate.

### Why the mixed test remains stronger

For $D=aI+bA_G$ with $a+b=2$ and $B=a+2b=7/r$, expand on confusable outputs as a product of factors $b+(a-b)1_{x_i=x'_i}$. Deleting unused inputs preserves admissibility. Hence the original energy has the rigorous bound
$$
 E\ge\sum_{s=0}^m\binom ms b^{m-s}(a-b)^s/M(j,s)
 \ge r^{-j}\left(b+(a-b)/B\right)^m
$$
when $r\ge c$. The last factor has base $(2+b^2)/(2+b)<1$. This recovers the first-failure constant in G82 once per input. A proof with no loss needs joint information about these different projections. The diagonal equivalence alone does not give the mixed converse.

### What a positive increment needs

Write $r_{m,d}=M(m+d,m)/7^m$ and $B_m=f(\overline{G^m})(c/7)^m$ for the [selected point](TRANSFER.md) minimizing $G$ first. The reviewer observed
$$
 r_{m,d}\le c^d B_m/B_{m+d}
$$
by applying the join inequality with transitive graph $G^{m+d}$ and external graph $\overline{G^m}$. Thus if the increasing sequence reaches $c^d$ in the limit then $\limsup B_{m+d}/B_m=1$. The upper bound is immediate and a strict deficit for all sufficiently large $m$ contradicts $B_m\ge1$ by iteration. The known root limit $B_m^{1/m}\to1$ does not exclude persistent upward jumps.

For $d=1$, take a witness of size $r7^m$. Fix an output axis and choose edges in all $m$ other output axes. Form the seven faces $B_t$ as in the rigidity argument, now with no saturation assumed (here $B_t$ denotes a set). If
$$
 \sum_t |B_t|>3\cdot2^m,
$$
then exactly one input coordinate copies the varying symbol up to dihedral symmetry on the entire line of faces.

To see this, project each nonempty face onto an input axis. Adjacent projections together form a clique. If a face is empty, lift each remaining path to the integers preserving unit steps and equality. Otherwise select one symbol per face and lift the steps around the cycle. A nonzero net step forces all seven steps to agree, and the adjacent constraints then force every projection to be a singleton. With zero net step the lift closes. In either liftable case extend from representatives to all symbols of each face using the unique signed step of size at most one. Across neighboring faces this is consistent since any triangle of mutually confusable symbols lifts with zero sum, and the union of the two faces projects into one edge. Reduction modulo two thus preserves distinctions inside each consecutive pair of faces.

If every axis lifts, binary folding into $2^m$ strings gives at most three occurrences per string since neighboring faces have disjoint images and each individual face maps injectively. If two axes wind, each face has at most $2^{m-2}$ inputs. Both contradict the displayed inequality. With one winding axis the bound is $2^{m-1}$ per face. Averaging over edge choices gives mean line size $r2^m$. Thus at least $2(r-3)$ of the lines on **each** output axis exceed the threshold. In particular an increment above $13/4$ needs a strict majority of such lines in each direction.

Two checks distinguish this local conclusion from a global assignment. For $m\ge1$ any fixed input axis, output axis and dihedral relation can account for at most $7 M(m,m-1)$ occurrences. Fix the output letter and erase it and the prescribed input letter. The remaining pairs are still independent, and there are seven choices. Also, if any input projection on all occurrences can be folded to a bit preserving distinctions on confusable output pairs, split by this bit and erase that input. Then $r\le2 M(m+1,m-1)/7^m\le 2T^2/7<13/4$. Neither argument forces local copy relations to agree across different lines.
