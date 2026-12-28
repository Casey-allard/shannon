# Combining planar remainder sets on a tree

[Exact verifier](../checks/branchwidth.py) · [Ordered case](FRONTIER.md)

B106 used one linear order with at most two shared dimensions across each cut. Here a binary tree can combine different subspaces at different levels. We prove the same bound for this larger class, without assuming that a subtree is a Cartesian product.

## Theorem

Let a rank-$r$ parity matrix over $\mathbb F_7$ have $n$ columns and no nonzero ternary relation. Put the columns at the leaves of a rooted full binary tree. For each subtree $A$ let $V_A$ be its column span and
$$
 K_A=V_A\cap V_{A^c},\qquad
 S_A=K_A\cap\{\text{ternary sums of columns in }A\}.
$$
If $\dim K_A\le2$ throughout the tree then $2n\le5r$. Thus the linear rate in this class is exactly $7^{3/5}$ by repeating the [five columns](FRONTIER.md#exact-width-two-for-every-length). We use intersection dimension without the extra one in some definitions of matroid branchwidth.

## Why change the potential?

In the [ordered verifier](../checks/frontier.py) put $Z=\{0\}$ and $F=\mathbb F_7$. The forward values of $Z^2,F^2,Z\times F$ are $-10,0,-6$. Regrouping axes of the same product gives $-10$ or $-12$. A mixed fresh move on $Z^2\times F^2$ requiring the sum of the first coordinates in the two factors to lie in $D=\{0,\pm1\}$ leaves $Z^2\times D\times F$. Repricing it as $(Z\times D)\times(Z\times F)$ gives $-8-6=-14$, below $-10-3$. This invalidates the additive extension of those forward values. No positive cycle follows.

For a symmetric planar set containing zero define $P(S)$ as the largest weight among the 25 seed sets in the verifier whose image under some invertible linear map lies in $S$. Each mask indexes zero and 24 sign pairs. In dimension one use $-5,-3,-2,0$ at sizes $1,3,5,7$ respectively. In dimension zero use zero. This potential is monotone. The verifier checks additivity on scalar rectangles, so padding by unrestricted coordinates to dimension two preserves it. It also checks that pullback under a linear map of planes cannot decrease the value. It suffices to pull back seeds, testing all singular maps since invertible maps preserve the value.

## Merge lemma

Let $S\subseteq U,T\subseteq V$ be symmetric sets containing zero with $S\cap T=\{0\}$, $\dim U,\dim V\le2$, $i=\dim(U\cap V)$. For any subspace $K\subseteq U+V$ of dimension at most two,
$$
 P((S+T)\cap K)\ \ge\ P(S)+P(T)+5i.
$$
Pad each smaller input to a plane with independent unrestricted axes. This leaves the intersection and output on $K$ unchanged. A smaller output is handled by taking a plane containing it and pulling back along a map onto $K$, with the kernel serving as unrestricted padding. It suffices to check oriented seeds since shrinking inputs to maximizing seeds preserves disjointness off zero and can only shrink the output.

* **$i=0$.** On $K$ the output is the intersection of two pullbacks along projections. The verifier tests $P(X\cap Y)\ge P(X)+P(Y)$ by fixing one seed and ranging over all orientations of the other.
* **$i=2$.** The output plane is the entire common plane. Check every relative orientation with disjoint nonzero elements and add the sets.
* **$i=1$.** Write coordinates $(x,z)$ and $(y,w)$ so the sum is $(x,y,z+w)$. Only elements on the two vertical lines can collide. A plane involving $z+w$ reduces by vertical shears and sign to the relation $\exists z:(x,z)\in S,(y,z)\in T$. Otherwise, when both horizontal coefficients are nonzero, rescale to $x=y$ and sum the two fibers at each $x$. The remaining case is $x=0$ up to exchange, giving the sum of the vertical section of the first with each fiber of the second. In the relation case horizontal scalings are independent and the vertical scaling common. In the other cases both scales are common and independent vertical shears only shear the output. Normalize common scales with the first input then use the remaining independent symmetries of the second. Exchange is used only for the symmetric cases. Bounds at most $-10$ follow from the origin seed.

This leaves 10186 oriented masks, 22766 disjoint plane sums and 347976 reduced one-dimensional intersection cases. All inequalities use integer and set operations. The computer science reviewer constructed the seed certificate and also tested the one-dimensional intersections without shear and exchange reductions. Codex derived the tree induction and checked the reduction rules.

## Applying the lemma

For siblings $A,B$ the intersection $V_A\cap V_B$ equals $K_A\cap K_B$. A common nonzero sum in $S_A,S_B$ would give a nonzero ternary relation by subtraction. Also
$$
 K_{A\cup B}\subseteq K_A+K_B,\qquad
 S_{A\cup B}=(S_A+S_B)\cap K_{A\cup B}.
$$
Indeed when the total sum is in the outside span, each child's contribution belongs to the span of its sibling and the outside columns. Use arbitrary coefficients for the first statement and ternary coefficients for the second.

Induct to obtain $2|A|-5\dim V_A\le P(S_A)$. A leaf has a nonzero column and left side $-3$, with potential $-3$ or zero. At a merge the left sides add with correction $5\dim(V_A\cap V_B)$, paid by the lemma. At the root the potential is zero.

A linear improvement over $7^{3/5}$ needs a cut of dimension at least three **in every such tree**. Higher-dimensional interactions and unrestricted nonlinear codes remain open.
