# Additive structure forces more room inside a cut

Use [Sliding a cut](SLIDING_BOUNDARY.md). Keep the pairs separated
only by twos that B53 could not delete. Replace B55's predetermined
rivals by shifts chosen from the whole neighborhood, with individual
words allowed to drop out. No assumption of a linear code is necessary.

Write $G=\mathbb F_7^n$, $Q=\{-1,0,1\}^n$, $V=A+Q$ and $v=|V|/|G|$
for any nonempty separated A. Let $\alpha(V)$ be the maximum size
of a separated subset. For a nonempty set X define
$$
 \eta(X)=\frac{\#\{(x,y,z,w)\in X^4:x-y=z-w\}}{|X|^3},
 \qquad
 \lambda(X)=\max_F\frac{|X\cap F|}{\sqrt{|X||F|}},
$$
over affine flats F in the ambient vector space. Put
$K=|V+A-A|/|V|$. There are absolute $C\ge1$ and
$c=(\log_7 3)/(4C)>0$ such that
$$
 \boxed{\frac{\alpha(V)}{|A|}
 \ge v^{-c}\max\{K^{-1/2},\,\lambda(A)^2\}
 \ge v^{-c}\max\{K^{-1/2},\,\eta(A)^{2C}\}.}                \tag{1}
$$
The exponent here is existential. We do not obtain $1/22$.

If A lies in a maximum code of size M, let $a=|A|/M$ and
$d=|D(A)|/M$, counting the codewords sharing a ternary output with A.
Every replacement in V fits beside the complement of D(A), hence
$d\ge\alpha(V)/M\ge v$ by translation. Writing
$h=\max\{K^{-1/2},\lambda(A)^2\}$ gives
$$
 d\ge (ah)^{1/(1+c)}.                                      \tag{2}
$$
In particular affine cuts satisfy a power law at every length with
uniform counting weights and no theta deficit. More generally if
$h\ge a^{c/2}$ the exponent is at most $(1+c/2)/(1+c)<1$.
The second inequality of (1) and (2) use the same constants for
all lengths and all cuts.

## Energy of every ternary neighborhood

First $\lambda(X)\ge\eta(X)^C$ in every finite vector space over
the field of seven elements. Here are details of the external inputs.
Put $L=1/\eta(X)$. The [Reiher–Schoen energy theorem](https://arxiv.org/abs/2308.10245)
with error $1/2$ gives $Y\subset X$ of size at least
$|X|/(2\sqrt L)$ and $|Y-Y|\le O(L^4)|Y|$.
[Plünnecke's inequality](https://arxiv.org/abs/1101.3507)
applied with summand $-Y$ yields
$|Y+Y|\le (|Y-Y|/|Y|)^2 |Y|$ (keep one translate of $-Y-Y$
in the iterated sum with a nonempty subset of Y).
By [Gowers, Green, Manners and Tao, Theorem 1.1](https://arxiv.org/pdf/2404.02244#page=1)
at torsion seven, Y is covered by at most $C_0 L^{C_1}$ cosets
of a subgroup of size at most $|Y|$. The fullest coset gives
$\lambda(X)\ge c_0\eta(X)^C$ for absolute constants.

Both scores multiply exactly on products. For lambda, project an
affine flat in a product onto the first factor P. All nonempty fibers
are affine flats of the same size m. Its intersection with $X\times Y$
has size at most
$|X\cap P|\lambda(Y)\sqrt{|Y|m}\le
\lambda(X)\lambda(Y)\sqrt{|X||Y||P|m}$.
Product flats attain equality. Apply the prefactored bound to all
powers of X and take roots to remove $c_0$. This uses no product
identity for independence numbers.

Let S be a sum of ternary segments on generating columns in a vector
space, plus any nonempty set. For every affine flat F of codimension k,
$$
 |S\cap F|\le3^{-k}|S|.
$$
Select k columns forming a basis modulo the direction of F. For each
point of the intersection, fix one representation and vary the k
digits. This produces $3^k$ distinct points in S. Different starting
points have disjoint such sets because the chosen span meets the
direction of F only at zero. This works for V and for quotient images
of Q, even with repeated columns.

Write $s,u$ for the densities of S,F and $b=\log_7 3$. Then
$$
 \frac{|S\cap F|^2}{|S||F|}\le u^b\min(1,s/u)\le s^b.
$$
Consequently $\eta(S)\le s^{2c}$. In particular this is a bound
on a fourth moment of **actual** neighborhoods.

## Pruned translations

Choose a uniform y in V and fix a representation $y=a_y+z_y$,
$a_y\in A$, $z_y\in Q$. Propose $A+z_y$. As in [Priority](PRIORITY.md),
retain each word outside every earlier $V+z_{y'}$, repeating with
independent proposals. All retained words lie in V and are separated.

Given x in A and y, the chance a single earlier proposal blocks
$x+z_y$ is $p(x,y)=\Pr_{y'}[x+z_y-z_{y'}\in V]$. This is positive
by $y'=y$. Summing the finite geometric series and taking the
limit in the expected count gives
$\alpha(V)\ge |A|E_{x,y}(1/p)\ge |A|/E_{x,y}p$ for uniform x.
For fixed x a block implies $y-y'\in V-x+A-A$. By Cauchy–Schwarz
on the difference multiplicities,
$$
 E_y p(x,y)\le\sqrt{K\eta(V)}\le\sqrt K\,v^c .
$$
This proves the first term. It also proves existence of a shift z
whose uncovered region in Sliding a cut admits at least
$|A|((K\eta(V))^{-1/2}-1)$ insertions. Indeed the first proposal
stays whole, all later survivors avoid its neighborhood and N(B),
and the finite maximum over z bounds the limiting expected count.

## Packing inside a flat

Choose a maximizing flat $F=t+H$ for A, put $A'=A\cap F$,
$f=|A'|/|A|$, $g=|A'|/|H|$, so $fg=\lambda(A)^2$.
In the quotient by H let S be the image of Q and s its density.
Each occupied coset in $F+Q$ contains at least $|A'|$ points of V
by using one ternary representative. Thus $s\le v/g$.

On S join two distinct shifts when their difference belongs to S.
The total size of the closed neighborhoods is at most
$|S|^2\sqrt{\eta(S)}$ by Cauchy–Schwarz. Select vertices preceding
all their neighbors in a random ordering. The expected size is the
sum of reciprocal closed degrees, at least
$\eta(S)^{-1/2}\ge s^{-c}$. Lift the selected shifts to Q.
Their copies of $A'$ are separated within V since a cross conflict
would project to a forbidden difference. We obtain
$$
 \alpha(V)/|A|\ge f s^{-c}\ge f g^c v^{-c}\ge\lambda(A)^2 v^{-c},
$$
as $c\le1$. This completes (1). The flat construction may keep only
part of A even in its first copy.

## Scope and counterexample

For $A=\{0,2\}^n$ we have $v=(5/7)^n$ but $A-A+Q=G$. No two
intact translates are mutually separated. Yet V is a product of
five consecutive symbols and contains a separated triple per site.
This obstruction persists arbitrarily close to capacity. Take the
product of a maximum m-letter code with k binary positions, with
$k\to\infty$ and $k=o(m)$. The first factor has full neighborhood
by maximality, so again the difference set plus Q is full. The log
rate tends to $\log\Theta$ and $v=(5/7)^k$. These products need not
be maximum at their combined length. They defeat a whole-copy
argument without refuting (2).

For a trial code C the pruned construction beats it when
$|A|/\sqrt{K\eta(V)}>|D(A)|$. The new size is at least
$|C|-|D(A)|+|A|/\sqrt{K\eta(V)}$. To change the asymptotic rate,
compare the root of this entire expression with the target. In
particular a bounded factor along growing lengths is insufficient
to give a fixed increase in root rate. For an upper bound, a violation
in every putative sequence of maximum codes at theta would force
strictness. We do not have that implication. In particular large
growth K and tiny affine intersections may coexist. The proof exploits
the seven-element field and ternary shifts and makes no graph-universal
claim. For the two pentagon controls D already reaches everything.
