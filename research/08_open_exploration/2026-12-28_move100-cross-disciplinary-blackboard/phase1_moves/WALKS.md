# Shared checks by scheduling corrections along a path

[Systematic encoder](SYSTEMATIC.md) · [Center equations](DIRECTIONS.md) · [Earlier cycle argument](CYCLES.md)

B105 kept all original products. Here we restrict the derivative input by linear equations and walk from a short list of starting vertices in the **original** graph. The component normals may be arbitrary.

## Statement

Let $f(x)=Ax+B(x,x)$ over $V=Q^m$, $B$ symmetric bilinear, $N=m+k$. Fix any center $c$ and common first check $h$. As in [DIRECTIONS](DIRECTIONS.md), call a nonzero $d$ live if $(d,Df_c d)$ is confusable and its shift $s_d$ has $h(s_d)=0$. Assume each component of the original unresolved graph admits one second check detecting its edges.

Let $E$ be any subset of live directions spanning $H$ and put $R=\operatorname{span} B(H,H)$. If $r=\dim R$ is fixed, $O_r(\log(m+2))$ linear equations on inputs and shared checks on shifts suffice to handle $E$. Every surviving $d\in E$ has a shared check nonzero on $s_d$. If $E$ includes all live directions this gives a physical linear code of dimension at least $2m+N-O_r(\log(m+2))$ by the [dimension argument](DIRECTIONS.md#compressing-low-directional-ranks). The constants can be very large.

**Walk rule.** Write $q_d=B(d,d)$. From $c+t$ a step $d$ has exactly the derivative difference if
$$
 B(t,d)=-q_d/2 .
$$
Indeed the extra output is $2B(t,d)+q_d$. Such a step is a real unresolved edge with shift $s_d$. One check from the starting component detects the shift of every step, even along different walks from that start. All offsets below lie in $H$. Intermediate vertices need not obey the final input equations.

## Scalar case

For $q_d=0$ start at $c$. For scalar $B$ choose a maximal mutually orthogonal family $e_i$ of nonisotropic directions in $E$. It is independent. The cube $c+\sum_i\{\pm e_i/2\}$ is connected by sign flips by the walk rule. Its component check detects $s_d$ if $\sum_i\pm B(e_i,d)=-q_d$ is solvable. Six nonzero terms suffice since adding $\{\pm a\}$ to a nonempty proper subset increases its size by at least one for nonzero $a$ over the prime field. No nonisotropic direction has the zero pattern by maximality. Eliminate patterns of weight one to five by $O(\log(m+2))$ input equations on $(B(e_i,d))_i$.

For vector output, signed sums can fill a proper subspace missing $q_d$. We correct that defect one subspace at a time.

## Two finite tools

* A list of $(m+2)^{O_r(1)}$ nonzero vectors can be excluded from a common kernel by $O_r(\log(m+2))$ rows. Each survives $b$ uniform independent rows with probability $7^{-b}$. Dually a polynomial list of nonzero functionals can be separated from zero by evaluation on logarithmically many test points.
* Given columns in $\mathbb F_7^a$, if every nonzero row sees at least $aC$ nonzero entries, extract $C$ disjoint bases greedily. Their subset sums cover the space whenever $(7^a-1)\cos(\pi/7)^C<1$. Indeed each nontrivial Fourier coefficient of the random subset sum has modulus at most $\cos(\pi/7)^C$, since each basis contributes at least one nonzero evaluation. Fourier inversion gives positive mass everywhere.

Put $L_r=1$. For $j=r,\ldots,1$, set $a_j=rL_j$, choose $C_j$ satisfying the strict Fourier inequality at $a_j$, and put $D_j=a_j C_j$, $L_{j-1}=L_j+D_j$. Thus at most $L_j$ later steps including the target need simultaneous correction by at most $D_j$ pivots at level $j$. These bounds depend only on $r$. If $r=0$ start at $c$.

## Building the families

Treat each $q=q_d\ne0$ separately. Begin with $U_0=0$. At level $j$ with $q\notin U_{j-1}$ choose a family $I_j$ of pivots from current targets. Then branch by the subspace
$$
 R_j=\operatorname{span}\{B(d,e)\bmod U_{j-1}:e\in I_j\}\subseteq R/U_{j-1}
$$
of the remaining target $d$. Define $U_j$ as its inverse image in $R$. Write $T_j(d)$ for the matrix of those columns in fixed coordinates on $R_j$, extended linearly to the ambient quotient. Every later pivot comes from targets on this branch and thus has columns spanning $R_j$.

Choose $I_j$ maximal subject to the following conditions.

1. Distinct pivots within the level are mutually orthogonal modulo $U_{j-1}$. Since their diagonal is $q$ outside $U_{j-1}$, they are independent and number at most $2m$.
2. For every earlier $i<j$, take any collection of at most $L_i$ distinct pivots from levels $i+1,\ldots,j$. Stack their matrices $T_i(e)$ vertically. Every nonzero linear combination of rows must have Hamming weight at least $D_i$.

The empty extension is admissible by induction. After choosing $I_j$, impose these input equations on remaining targets **before** passing to children. The pivots already chosen stay available.

* For each earlier $i$ and each nonzero row $\lambda$ on $R_i$, exclude from $\lambda T_i(d)$ every nonzero vector within distance $<D_i$ of any combination of rows from at most $L_i-1$ pivots at levels $i+1$ through $j$. There are polynomially many such vectors since the index count is linear and the subset sizes, coefficients per block and radii are bounded in terms of $r$. Apply the first finite tool and pull back the equations to $d$. Zero is already impossible since the columns span $R_i$. Thus adjoining a surviving target preserves condition 2. In particular a previously selected later pivot cannot masquerade as a fresh target in a stack containing it.
* In the current quotient exclude every nonzero pattern of weight $<D_j$ for each scalar functional applied to the columns $(B(d,e)\bmod U_{j-1})_{e\in I_j}$. Again these are polynomial lists. If all columns were zero, the target could have been added to $I_j$ by maximality. A current pivot has its diagonal $q$, so cannot have zero columns. Thus $R_j\ne0$. This step supplies the single-block weight condition relative to $I_j$.
* Choose test points in $H$ separating from zero every nonzero functional that is a sum of at most $D_j$ terms $\lambda B(e,\cdot)$ for $e\in I_j$ and $\lambda\in R^*$. This costs logarithmically many points by the first tool. Require $B(d,t)=0$ for each such test point $t$, at most $r$ equations per point. All future pivots inherit these equations.

Each branch strictly increases $U_j$ until $q\in U_j$. At most $r$ levels and a bounded number of branches occur for fixed $r$. Impose all branch equations together on final inputs, extending linear forms from $H$ to $V$.

## Starting points shared by all targets

At each level take any pool $J_j\subseteq I_j$ of at most $D_j$ pivots. The simultaneous affine system for a starting offset $t\in H$ is
$$
 B(e,t)=-q/2\bmod U_{j-1}\qquad(e\in J_j,\ \text{all }j).
$$
It is consistent. Take any linear dependency among the scalar equations. At the earliest level used, evaluate the dependency on the test points of that level. All later terms vanish, so by separation the earliest level's functional sum vanishes identically. Evaluate that sum at each of its own pivots. Orthogonality implies that its coefficient functional on that pivot annihilates $q$, so the corresponding right sides sum to zero as well. Remove that level and repeat. This proves affine consistency.

There are polynomially many choices of pools across all branches, each with a bounded number of equations. A random point in $H$ satisfies a given system with probability bounded below in terms of $r$. Thus a common list of $O_r(\log(m+2))$ points hits every system by a union bound. Include the component checks at $c+t$ for all these offsets, and require $B(d,t)=0$ for all of them by further linear equations on the final inputs. Include the check at $c$ for isotropic targets and $h$ throughout.

## Scheduling the corrections

Fix a remaining target $d$ and its branch ending at level $l$. Select pools backward from $l$ to 1. At level $i$, stack $T_i$ for all later pool elements and $d$, at most $L_i$ blocks. The weight conditions apply, including to combinations involving $d$ by the exclusions after the last pivot selection. The row count is at most $a_i$. The second finite tool gives at most $D_i$ columns whose subset sums realize **every** tuple of corrections in $R_i$ for the later pools and $d$. Use those pivots as $J_i$. Select one common starting offset $t$ hitting this pool system.

Fix the order inside each pool. We will walk by a subset of each pool in increasing level order, then by $d$. For any proposed step $v$ its error is
$$
 q/2+B(t,v)+\sum_{e\text{ chosen before }v} B(e,v).
$$
Decide subsets in **decreasing** level order. Initially the target error belongs to $U_l$ because $B(t,d)=0$ and $q\in U_l$. At level $i$ all later selected steps and the target have errors in $U_i$, counting choices made so far. Choose a subset of $J_i$ to cancel these errors modulo $U_{i-1}$ by simultaneous coverage. Every interaction with a later step lies in $U_i$, as required by the branch. Newly selected steps themselves have errors in $U_{i-1}$ by the starting equations and within-level orthogonality, including every previously ordered step in that pool. This proves the induction. At $U_0=0$ execute the resulting sequence forward. Each edge is legal, including the final $d$. Hence the check at the start detects $s_d$.

The independent computer science reviewer checked the scalar case and the full fixed-dimensional proof. The backward ordering, inclusion of same-level terms and inheritance of test equations are essential. This proves a transfer of rates within this construction model. No universal upper bound below theta follows.

## Bounded directional rank suffices

Even the global dimension restriction on $B(H,H)$ can be removed if $\dim B(d,H)\le s$ for each $d\in E$ with $s$ fixed. Use the [compression argument](DIRECTIONS.md#compressing-low-directional-ranks) on $B$ instead of $P$. For any fixed integer $K>0$ and $p=\dim H>0$, use $\lambda=p/K$. It produces $W_0$ of dimension at most $K$ and at most
$$
 ps^2/K+\log_7\left(\sum_{i=0}^{\min(p,s)}\binom pi\right)+1
$$
input equations such that every surviving target has $B(d,H)\subseteq W_0$. Apply the walk proof on the span of those targets. For each fixed $K$ the extra cost is $O_K(\log(m+2))$. Since $p\le2m$, first taking the limsup of the minimum total cost divided by $m$, then letting $K$ grow, gives zero. No uniformity in $K$ was assumed. The choice of the span matters. There is no need to bound ranks on nonlive directions.

Consequently any advantage over physical linear rates requires avoiding this reduction at **every** center. A subexponential exceptional list of directions can always be removed by $o(m)$ further input rows. An unbounded rank by itself establishes no advantage.

## Finite replay

[Council checks](../checks/council.py) evaluates the walk rule on seven two-dimensional bilinear tables. The first 42 pivots form seven sets of six, each correcting one later step in the first coordinate. Six subsequent pivots are required to correct the target's second coordinate. Interactions inside that later pool contribute additional first-coordinate errors. The test solves backward and replays every step forward with the seed included. These tables test the scheduling identity only. They are not proposed heptagon codes.
