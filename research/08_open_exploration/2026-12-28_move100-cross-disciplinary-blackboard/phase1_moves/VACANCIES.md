# What does seven buy over five plus one?

[Deletion](../G162.md#deletion-test) defeats extracting independent digits. Unlike the [slice relaxation](FIVE_WINDOWS.md), demand actual assignments on the same unused positions. Unlike [low-fugacity expansions](../../../01_spectral_and_upper_atlas/c7_frontier_v2/seminar2/field_fluid_pos1.md), optimize the return around the ring without assuming decay of correlations.

## Eliminate four layers

For any finite nonempty graph H set $a=\alpha(H)$ and $a_j=\alpha(H\boxtimes C_j)$. Equality counts as conflict. Take independent sets A,B,T in H with no cross restrictions. Let $F(A)$ be the vertices outside the closed neighborhood of A, $f(S)=\alpha(H[S])$ and
$$
 W(A,B)=f(F(A)\cap F(B)),\qquad U(A,B)=f(F(A)\cup F(B)).
$$
One free layer between A and B earns W. Two consecutive free layers earn U because their disjoint union must be independent and each member of any such union can go to an allowed side. Thus with $P(A,B)=|A|+|B|+U(A,B)+W(A,B)$,
$$
 a_5=\max_{A,B}P(A,B),\quad
 a_7-a_5-a=\max_{A,B,T}
 \left[ |T|+W(A,T)+W(T,B)-W(A,B)-a
       -(a_5-P(A,B))\right]. \tag{1}
$$
Use cyclic order A,X,T,Y,B,L,R. There are no constraints between nonadjacent layers. Both formulas construct codes in reverse. The last subtraction matters. The [direct walk check](../checks/vacancies.py) gives a maximum of 1 before subtraction for both H equal to the pentagon and H equal to the heptagon. Both net gains are zero.

## A network cut on a given code

Keep A,B,L,R on a pentagon in order A,blank,B,L,R. Put T in an ordinary H packing. Split X and Y between blank and ordinary. Connect occurrences A to Y, Y to X, and X to B by residual conflicts, allowing both directions between Y and X. Delete a minimum vertex cut separating A from B, endpoints eligible. In each surviving bipartite X,Y component two-color the vertices between blank and ordinary. Neighbors of A or B must go to ordinary. No component has forced vertices on opposite sides by the cut. All ordinary vertices are compatible with T by the original channel rule. Thus
$$
 |C|-a-a_5\le\kappa(C)
$$
where $\kappa$ is the cut size, equivalently the maximum number of vertex-disjoint paths by unit vertex capacities. Each surviving path prevents this split. This works for every rotation in every heptagon coordinate. Cuts can overcharge. In H equal to the heptagon put singletons A,Y,X,B at 0,1,2,3 and leave other layers empty. A path exists but (1) gives zero net gain.

## Exact rate transfer

Write $a(n,m)=\alpha(C_7^n\boxtimes C_5^m)$ using strong powers, $s=\sqrt5$, $b=1+s$, $T_7=\vartheta(C_7)$. For H with n heptagons and m pentagons set
$$
 R(n,m)=1+\frac{\text{net gain in (1)}}{a+a_5}.
$$
Start at $(N,0)$. Decrement n, multiply by $R(n,m)$, then independently increase m by one with probability $s/b$. For the product Z of the N factors,
$$
 \Theta(C_7)=b\lim_{N\to\infty}(\mathbb E Z)^{1/N}.
$$
Indeed $a(n+1,m)=R(n,m)(a(n,m)+a(n,m+1))$. Divide by $s^m$ and iterate. The terminal factor $a(0,m)/s^m$ is between $2/s$ and 1 by the pentagon square code and theta. Typical paths alone need not control this expectation. The identity alone saves no computation.

**Thin range test.** Suppose for all sufficiently large n and $0\le m\le\epsilon n$, the net gain in (1) is at most $\delta a$ for fixed $0\le\delta<T_7-b$ and $\epsilon>0$. Then
$$
 \Theta(C_7)\le T_7^{1-q}(b+\delta)^q<T_7,\qquad q=\epsilon/(1+\epsilon).
$$
Expand $a(n+1,m)\le(1+\delta)a(n,m)+a(n,m+1)$ for $\lfloor qN\rfloor$ steps starting with $a(N,0)$ and apply theta to the remaining terms. Hence equality with theta requires arbitrarily large mixed products with $m=o(n)$ where **every** maximizing packing on the added cycle has at least $(T_7-b-o(1))a$ disjoint paths in every orientation of every heptagon coordinate. Take a diagonal sequence of shrinking cones and increasing thresholds.

The unknown is whether the gain persists after replacing deleted vertices and reoptimizing the five layers. A construction must keep it through repeated steps including the cost of choosing compatible anchors. No such estimate is claimed.

For the ten squares supplied by Casey, [the checker](../checks/vacancies.py) finds a path for 3 of 7 rotations along the first coordinate and 4 of 7 along the second. Other rotations split all ten without deletion. A single blocked orientation would give the wrong diagnosis even for an optimum.
