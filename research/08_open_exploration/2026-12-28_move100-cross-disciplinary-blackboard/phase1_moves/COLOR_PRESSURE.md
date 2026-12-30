# A color penalty that tests every coordinate cut

[Shared helpers](SHARED_HELPERS.md) defeat support alone because contacts can be reused without paying for the mass that depends on them. The change from [bounded auxiliary alphabets](VACANCY_SPAN.md) is to keep length fixed and charge for coloring one induced support. This allows arbitrary vector replacements on every cut of the same optimizer, including new exterior positions.

## An exact rate criterion

Write $G_n=C_7^{\boxtimes n}$, $A_n=\alpha(G_n)$, $T=\vartheta(C_7)$ and $c=\Theta(C_7)$. On nonempty induced supports P of this confusability graph set
$$
 F_n(e)=\max_P\frac{\vartheta(P)}{\chi(P)^e},\qquad 0\le e\le1.
$$
Both invariants use the same edges. Theta is the maximum of $\sum_x|\langle h,u_x\rangle|^2$ over unit vectors with $u_x\perp u_y$ on distinct confusable pairs and unit handle h. Indeed a trace-one primal Gram matrix vanishing on edges gives at most this value by normalizing its vectors and applying Cauchy along their sum. Conversely scale each unit by its handle overlap and normalize the total squared norm to one. The squared norm of their sum dominates the score by projection onto h.

Since $\vartheta(P)\le\min(T^n,|P|)$ and $|P|\le\chi(P) A_n$,
$$
 A_n\le F_n(e)\le T^{n(1-e)}A_n^e.
$$
The endpoints are exactly $T^n,A_n$. Product colorings and vectors give supermultiplicativity, so the nth roots converge. Take any maximizer P and put $K_n(e)=\chi(P)$. The finite upper envelope of the lines $\log\vartheta(P)-e\log\chi(P)$ has slope $-\log K_n(e)$ except at finitely many breaks. Integrating **before** taking limits gives
$$
 \log(T/c)=\lim_{n\to\infty}\int_0^1\frac{\log K_n(e)}n\,de.
$$
Thus **strict loss is equivalent to exponentially many colors at one fixed interior penalty along a subsequence**. Indeed $K_n(e)\ge\exp(\delta n)$ implies $A_n\le T^n\exp(-e\delta n)$. Conversely if $c<T$, for every $0<e<\log(T/c)/\log3$ all maximizers eventually need exponentially many colors by
$$
 T^n3^{-ne}\le F_n(e)\le A_n K_n(e)^{1-e}.
$$
If $c=T$, take $e_n\downarrow0$ slowly enough that $\log(T^n/A_n)=o(ne_n)$. Then $\log K_n=o(n)$ and a largest color class has at least $\vartheta(P)/K_n\ge A_n/K_n$ words. Determining the exponent is still open.

## Measuring colors under the optimizing mass

Write $K=\chi(P)$, $M=\vartheta(P)$, $p_x=|\langle h,u_x\rangle|^2/M$. Restriction to any r-colorable B gives $p(B)\le(r/K)^e$ by maximality. Even the graph entropy under p estimates the color cost to additive constant for fixed positive e. For inclusion probabilities $a_x$ of a random independent set, the union of r independent draws has expected mass at most $(r/K)^e$. For $0\le v\le\log K$ take $r=\lceil K\exp(-v)\rceil$. Points with $Ka_x\ge\exp v$ are hit with probability at least $1-\exp(-1)$. Thus
$$
 \Pr_p[\log(Ka_X)\ge v]\le 2^e\exp(-ev)/(1-\exp(-1)).
$$
Integrate the positive part and use a uniformly chosen color for the other direction to obtain
$$
 \log K-\frac{2^e}{e(1-\exp(-1))}\le\min_a\mathbb E_p[-\log a_X]\le\log K.
$$

## One representation on all cuts

Delete b sites J and write Q for the exterior projection. The union of the $7^b$ translates of P shifting J is the full product $G_b\boxtimes Q$. Color each copy separately, assigning overlaps to the first copy containing them. The cost is at most $7^bK$. Theta is at least $T^b\vartheta(Q)$ by tensoring. Maximality at the original length gives
$$
 \vartheta(Q)\le M(7^e/T)^b.
$$
On original words form R with an edge when the words are distinct, their exteriors are confusable (including equal), and $\langle u_x,u_y\rangle\ne0$. Such pairs separate somewhere in J. For arbitrary units $z_x$ orthogonal on R and unit g use $u_x\otimes z_x$ with handle $h\otimes g$. Distinct words with confusable exteriors are now orthogonal. Within each duplicate fiber replace its orthonormal family by the normalized projection of the handle onto its span, choosing any unit there for zero projection. This preserves the sum of scores and orthogonality between confusable fibers. Hence
$$
 \sum_x p_x|\langle g,z_x\rangle|^2\le(7^e/T)^b.
$$
By the [trace-one dual argument](VACANCY_SPAN.md), there is a PSD matrix $X_J$ of diagonal one supported on the diagonal and R with $X_J\succeq(T/7^e)^b\sqrt p\sqrt p^\top$. Indeed apply Cauchy to the Gram vectors of a trace-one matrix vanishing on R with coefficients $\sqrt{p_x}$, then dualize the bound above using strict feasibility of the normalized identity. For disjoint cuts $X_J\circ X_{J'}=I$ under entrywise product since the nonempty separating set of any surviving off-diagonal pair must lie in both cuts. The same p works throughout. The relative factor $7^{eb}$ tends to one only when $eb\to0$.

## What deleting suppliers costs

Take disjoint U,S in P with U independent in R. For each x in U let $D_x$ consist of its own J label and labels of its R-neighbors outside S. Use the [physical vectors](VACANCY_SPAN.md) $z_y=V_{y_J}$ with handle $g=h_b$ and baseline score $T^{-b}$. Replace S by private orthogonal units perpendicular to the old space, losing its whole score. For x in U project g away from the remaining neighbor span and normalize. Its own physical vector is perpendicular to that span, so the new score is $T^{-b}+\rho(D_x)$. No two replacements in U constrain each other. Therefore
$$
 T^b\sum_{x\in U}p_x\rho(D_x)\le p(S)+7^{eb}-1.
$$
For the independent [helper example](SHARED_HELPERS.md) the theta score on the given support forces uniform p and parallel vectors. Taking S to be all helpers and U a largest central label on one site violates this for small e and large n. This excludes that support from optimality. It makes no claim about which vertices a different maximizer retains.

## Charging unused positions at the same time

Take any independent set L of exterior vertices. Before merging fibers, add one vector per y in L, projecting the tensor handle away from **all** old tensor vectors whose exteriors are confusable with y. Write $d_y$ for the squared residual norm and normalize each nonzero residual. Zero residuals can use private perpendicular directions. These additions do not constrain one another. Duplicate merging still works and the full product over $Q\cup L$ costs at most $7^b(K+1)$ colors by giving L a fresh color before translation (use one fixed J label). Consequently for the same replacements
$$
 T^b\sum_{x\in U}p_x\rho(D_x)+\frac{T^b}{M}\sum_{y\in L}d_y
 \le p(S)+7^{eb}(1+1/K)^e-1.
$$
At baseline $d_y$ dominates the physical list defect by projection onto the handle direction h tensored with the physical orthogonal complement. This comparison connects both tests to one color count. It does not prove that the count grows exponentially.

## Controls

On one heptagon $F_1(e)=\max(3,T/3^e)$ since proper induced subgraphs are unions of paths, covered by as many edges and singletons as their independence number. For the pentagon square and keyed fourth-power code, independence already attains theta, so every positive penalty forces one color. The endpoint argument uses only independence, product theta and coloring and applies also to W32.3 and Haemers controls without assuming theta attainable. The physical list calculation here is specific to the heptagon.
