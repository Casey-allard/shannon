# Linear repair costs a positive rate on selected sparse maps

[Local flexibility](FLEXIBLE.md) · [B131](POOLS.md) · [Physical target](../phase3_audit/RESET.md)

**Written theorem using two external results.** There is a B131 sequence and $c>0$ such that eventually **every** linear map $Q:\mathbb F_7^{3m}\to\mathbb F_7^r$ of rank at most $cm$ has a nonzero physical missed difference in its kernel. Hence a repair depending arbitrarily on only $o(m)$ linear measurements cannot work, even with partial fibers allowed. Indeed the conflicting pair $0,x$ has identical measurements. Every affine subspace of codimension at most $cm$ contains such a translated pair. This does not exclude a general dense independent set.

B158 and B159 changed the output basis. We now keep the original signing and wiring. The two ingredients are locally adjustable differences and a way to choose well-separated adjustments after seeing the entire proposed map.

## Closing a set of boards

Use the selected sequence of [the tree lemma](FLEXIBLE.md). Keep a fixed distance constant $\delta_*$ from B131. For a board set $U$ let $h(U)$ count repeated hits, the sum over rows of the number of hits beyond the first. We can additionally require for each fixed $0<\eta<1/34$
$$h(U)\le(1+\eta)|U|\qquad(|U|\le\tau_\eta m),\qquad \tau_\eta=\exp(-O(1/\eta)).$$
Indeed in [B131's union bound](POOLS.md#expansion-with-a-uniform-constant) replace $1/34$ by $\eta$ and take $l\ge2/\eta$. For size $s$ the bound is $[C(s/m)^{\eta/2}]^s$ with absolute $C$ from the unchanged pool sizes and bounded degrees. Use $(2C)^{-2/\eta}$ or a smaller constant of the same order. Require these high-probability events for successive fixed parameters in the diagonal selection. The original distance estimate is retained separately.

Fix large odd depth $D$, set $L_0=20(D+2)$, $\eta=1/(4L_0+2)$. At a marked set $U$ call rows hitting it touched. Repeat the following additions in any order.

* Complete any twice-hit triple by adding its last board.
* Join distinct touched rows by a simple incidence path through between one and $L_0$ outside boards and previously untouched interior rows whenever possible. Add all its boards.

Allow new seed boards between operations. With $s$ total seeds, a path adds at least one to $h(U)-|U|$, since both endpoints were already touched. A completion adds at least one repeat and one board, so cannot decrease that surplus. A seed costs at most one. Thus the number of paths is at most $s+\eta |U|$. Each completion accounts for two final repeats on a distinct triple. Hence
$$ |U|\le s+L_0(s+\eta |U|)+(1+\eta)|U|/2,\qquad |U|\le4(L_0+1)s.$$
Use this at each prefix. With $4(L_0+1)s<\tau_\eta m/2$, no operation (size at most $L_0$) can first cross half the expansion radius for large $m$.

Start with a nonzero missed difference $x$ having at most $b_D m$ bad boards, available by the positive total mass and the tree estimate. Seed all bad boards. After closure any row with outside and inside boards has exactly one inside board. Outside branches from distinct such rows cannot meet within $4(D+2)$ steps, by path closure (take consecutive touched rows on a shortest connecting path). Self-intersections are excluded by growing girth.

## Simultaneous switches outside the closure

For each outside board choose three possible switches spanning its physical triple. We may prescribe one switch at each of any collection of centers mutually farther than $L_0$ board steps. There is a feasible assignment zero on $U$, with a binary choice at each prescribed center affecting **only that center**. All choices differ from $x$ on at most $11^{5(D+2)}(|U|+\#\text{centers})$ boards.

Here are the boundary details. With no prescribed switch, set $U$ to zero and make the touching rows sum to zero by setting their outside port values to zero. Each such neighboring board sends a full message to its parent row in the original $x$. Use depth $D$ subtrees with leaves fixed to $x$. Fully internal rows already vanish.

If a center is within $2D+4$ steps of $U$, use its unique outward branch from a partially hit row. Set the intermediate ancestor triples to zero and compensate on side branches by the same full-message procedure. At the center's parent row there are two cases.

* On a pair, the center uses port 3, 4 or 5. The [finite check](../checks/flexible.py) supplies three linearly independent differences of physical triples whose two endpoints both give this port a value in $J$ and whose differences on all ports belong to $J-J$.
* On a triple there is an outside sibling, by closure at the boundary and the branch geometry farther out. Use the unrestricted three switches from the check. For either endpoint of the chosen switch the same sibling value can make the row admissible, since the port difference belongs to $J-J$. Realize it with a full message.

For every other row at the center use a child in the same way and set any other child port to zero. Signs only reflect allowed sets. A distant center uses the unrestricted switches on all five rows. The modifications on a boundary branch reach at most $3D+6$ steps from its start. There is at most one near center on each such branch by spacing. The distant balls avoid the basic boundary repairs by distance from $U$, and avoid the extended branches by distance from their prescribed centers. All required subtrees are disjoint where separate choices are made, with leaves fixed. Counting balls using degree at most ten gives the stated bound.

## Choosing centers after seeing the checks

Let $V$ be the span of the images of the outside board blocks under $Q$. We need several bases with separated physical supports. Put $d=36\cdot11^{L_0+1}$ and $K=2d(d+1)$. If some proper subspace of $V$ of codimension $t$ misses fewer than $Kt$ outside blocks (their images are not contained), seed all those blocks and close again. This reduces the dimension by at least $t$. Hence across the whole procedure there are at most $K\operatorname{rank}Q$ additional seeds. Recompute the switches only at the final closure.

In $V^{\oplus12}$ take twelve labelled copies of every outside board's three switch images, one copy per summand. Connect distinct candidates within $L_0$ steps, including those at the same board. Maximum degree is at most $d$. A subset $S$ whose deletion lowers vector rank by $j$ contains at least $Kj$ candidates. Indeed in each summand the surviving span of codimension $t$ misses at least $Kt$ blocks when $t>0$, each requiring a deleted candidate in that summand. Sum over summands.

Apply the matroidal Hall theorem and intersection connectivity bound as stated in [Coherent Colorings of Matroids, Theorems 2.3–2.4](https://arxiv.org/pdf/2612.26857#page=8). For clarity, greedily edge-color the conflict graph with $2d$ matchings. Its stable sets are the intersection of the corresponding partition matroids (at most one endpoint of each matching edge). On $S$ a greedy stable set has size at least $|S|/(d+1)$. Thus the connectivity parameter of the restricted stable-set complex is at least $|S|/(2d(d+1))\ge j$. This checks Hall for every subset, in particular complements of flats. The complex contains a basis of the direct sum, giving twelve bases of $V$ on mutually separated centers.

Realize the corresponding switches simultaneously. The initial assignment has image in $V$ because $U$ is zero. By [Keevash, A proof of the Additive Basis Conjecture, Theorem 1.1](https://arxiv.org/pdf/2612.28575#page=1), over the prime field of order seven the union with repetitions of twelve bases represents every vector by subset sums. Identify $V$ with a coordinate space and choose the subset giving the negative of the initial image. Flipping exactly those switches gives image zero. If $V=0$ no switches are needed.

Finally $b_D$ decays doubly exponentially, whereas $1/\tau_\eta$ and the neighborhood volumes grow at most exponentially in $D$. Choose $D$ first so the bad seed cost fits both the closure budget and less than half the distance budget. Then take $c>0$ small enough that
$$4(L_0+1)(b_D+Kc)<\tau_\eta/2,\qquad
11^{5(D+2)}[4(L_0+1)(b_D+Kc)+12c]<\delta_*.$$
The repaired difference remains nonzero. All constants precede the choice of $Q$.

**Calibration.** The proof requires nonzero missed differences of linear support, tree flexibility and the specific port switches. The pentagon diagonal and nonlinear keyed-flat optimum have no such missed difference. This is not a graph functional or a G27 bound. The primeness and the number twelve enter only at the subset-sum step. The external theorems are used as inputs, without a new proof of either.

## Nonlinear measurements on physical triples

The same result holds with a stronger quantifier. For a possibly smaller $c>0$, take **arbitrary** functions $g_b:J^3\to\mathbb F_7^r$ with $g_b(0)=0$ and $r\le cm$. There is a missed difference $x$ with
$$\sum_b g_b(x_b)=0.$$
To see this, at each stage of closure let $E_b=J^3$ for outside boards except those directly joined to a zeroed board by a pair row. For that case restrict $E_b$ to triples giving a value in $J$ at the corresponding port. There is at most one such constraint, since two touched rows meeting an outside board would require another closure step. When seeds are added and closure repeated, old pair constraints persist or the board becomes internal. Thus the sets only shrink.

On each $E_b$ join triples whose five port differences all lie in $J-J$. The [exact enumeration](../checks/flexible.py) starting at zero reaches all 27 vertices without restriction and all 11 in each of the three restricted cases. Consequently the image differences on edges span the entire span of $g_b(E_b)$ by telescoping from zero. Use a local basis chosen from these edge differences in the matroid argument, increasing $d$ to $12\cdot27\cdot11^{L_0+1}$ and recomputing $K,c$. During rank reduction test containment of the spans of $g_b(E_b)$, so the decreasing-set observation guarantees the same dimension drop. Use the restricted graph only at distance one from a pinned **pair**. For a deeper center whose incoming pair would unnecessarily constrain it, the following adjustment is necessary.

Keep the ancestors through the grandparent zero, but allow the immediate parent board to supply a common offset. If its incoming row is a triple, a sibling can compensate there, so any parent triple is possible and its outgoing port covers the field. If the last two rows are pairs, the middle board has incoming port $i$ constrained to $J$ and outgoing port $j$ toward center port $k$. In one-based numbering the possibilities $(i,j,k)$ are $(3,4,3),(4,3,4),(4,5,4),(5,4,5)$. Require the center edge to admit a **common** offset from
$$\{h_j(Az): z\in J^3,\ h_i(Az)\in J\}.$$
The set is symmetric, so signs do not matter. The checker verifies connectivity on all 27 vertices even with this edge restriction. Choose the local image basis using these edges at those centers before applying Hall. All other middle-board branches can compensate with full child messages. No extra depth is needed. The resulting initial sum lies in $V$, and changing a switch changes only its own summand. The same subset-sum argument proves the stronger statement.

### Color consequence

Let $z$ be any center in physical input space. If a measurement vector $P$ satisfies
$$P(z+x/2)-P(z-x/2)=\sum_b g_b(x_b)\qquad(x\in J^{3m}),$$
then any coloring through $P$ fails for $r\le cm$. The theorem gives a nonzero conflict between these two inputs with equal measurements. This includes arbitrary sums of functions of individual physical triples, **plus arbitrary global quadratic polynomials** over the field, followed by arbitrary joint postprocessing. Centered differences of quadratics are linear. Arbitrary one-letter functions of the old outputs can also be added to the sums: on missed differences the centered difference on each such letter is odd on $J$, hence a scalar multiple of that output difference. In this case the displayed identity need only hold on missed differences.

This uses the seven-element field for the measurements. A short general coloring need not have this form. Neither a universal exclusion of B131 sequences nor a lower bound on unrestricted chromatic number follows.

## What arbitrary independent sets would have to do

Let $E$ be any subspace of physical frequencies of dimension $o(m)$, chosen even after seeing the map. The total missed-difference weight with $x\in E^\perp$ is $e^{-o(m)}$ in the sense that its logarithm is $o(m)$. Indeed apply the linear construction to **each** good starting difference, with $Q$ a basis of $E$. For fixed large odd $D$ the fraction of boards changed is at most
$$\lambda_D+o(1),\qquad \lambda_D=11^{5(D+2)}4(L_0+1)b_D\to0.$$
Changing $j$ boards costs at most a factor $u_*^{-8j}$ in weight (three physical and at most five output letters per board). Each result has at most $\sum_{j\le(\lambda_D+o(1))m}\binom mj 26^j$ preimages. The good starting mass is bounded below by a positive constant. Take normalized logs, first $m\to\infty$, then $D\to\infty$. B131 gives the upper bound.

Normalize this restricted law to a probability and let $f_E$ be its transform. By orthogonality its numerator is the average of $f(\xi+e)$ over $e\in E$, using [the physical transform](FLEXIBLE.md#extensive-physical-characters). Thus $f_E=1$ on $E$, $f_E\ge-\cos(\pi/7)$ everywhere by symmetry, and $|f_E|\le e^{-\Omega_\epsilon(m)}$ at distance at least $\epsilon m$ boards from $E$.

For any physical independent set $I$ define $P(\xi)=|\widehat{1_I}(\xi)|^2/(343^m|I|)$, a probability. Its inverse transform is supported on $I-I$, disjoint from the restricted law. Hence $P*f_E=0$ everywhere. Every translate $A$ of $E$ therefore satisfies
$$P(A)\le\cos(\pi/7)P\{\xi:0<\mathrm{dist}(\xi,A)<\epsilon m\}+e^{-\Omega_\epsilon(m)}.$$
This holds for each fixed positive $\epsilon$. At $A=E$, $P(A)$ is at least the density. Thus at subexponential density even a subspace chosen to capture the low frequencies must leave at least comparable mass just outside it. Sparse vectors can collectively span a large space. This estimate alone does not bound the density exponentially.
