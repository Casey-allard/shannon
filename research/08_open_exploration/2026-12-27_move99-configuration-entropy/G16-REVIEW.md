# An exact graph reduction for bounded length

**Update.** [B77](PALETTE.md) proves the unrestricted target supremum equals the original capacity at every fixed cutoff. A fixed finite target is a different question.

[Gemini G16](G16.md) proposed splitting three letters into fibers and a sufficient capacity implication. We allow the auxiliary graph to change with dimension, prove both directions, and classify exactly when ordinary theta detects a loss for a fixed graph. The classification also works for Schrijver's nonnegative variant.

## Split letters

For any nonempty finite simple graph $G$, define $H(G)$ by replacing each letter $a$ of $A=\{0,2,4\}$ by copies $(a,v)$ with $v\in V(G)$. Keep $1,3,5,6$ as singletons. Two vertices are separated (distinct and nonadjacent) when their underlying letters are separated in the heptagon, with one extra requirement if both are in $A$. Their labels must then be adjacent in $G$. This is the $K_3\times G$ version of G16. Collapsing copies preserves separations.

For integer $L\ge3$ define
$$
 \Lambda_L=\sup_{G,k,m}
 \left(\frac{\alpha(H(G)^{\boxtimes k}\boxtimes C_7^{\boxtimes m})}{T^m}\right)^{1/k},
$$
over graphs of odd girth greater than $L$ (including bipartite graphs), $k\ge1$ and $m\ge0$. Always $3\le\Lambda_L\le T$ by the unsplit independent set $\{1,3,5\}$ and collapse. The [bounded odd cycle prediction](G16.md) holds **if and only if** $\Lambda_L<T$ for some fixed $L$.

* Given a failure for that $L$, pass to a subsequence with a positive fraction of offending axes and choose one offending triple on each. Remove exceptions via random priorities, retaining at least $M/(1+2E/M)$ words at extra deficit $o(k)$ for $E\le Mk e^{o(k)}$. Use only the offending axes as new prefix, rotating each triple to $A$. Use the disjoint union of their assigned triple graphs as $G$ (add an isolated vertex if necessary). Label each occurrence of a letter in $A$ by the corresponding vertex of its axis graph. Any pair confusable throughout the new exterior must be assigned in the new prefix. It is separated in the split graph there. Hence the new code gives $\Lambda_L=T$.
* If $\Lambda_L=T$, choose witnesses with log deficit per prefix axis tending to zero. Their products with themselves allow arbitrarily large $k$ without changing that ratio or the odd girth requirement. Collapse to physical words. The code property ensures injectivity and implies $\Theta(C_7)=T$ since $k+m\ge k$. If necessary append a product with a maximum exterior code of length growing faster than $k$ but of deficit $o(k)$, as in [SUFFIX](SUFFIX.md). Assign to the exterior whenever possible, otherwise to a separating split position. On each prefix triple the label map sends assigned edges to edges of $G$, so any short odd cycle would give a forbidden odd closed walk. This fails the prediction on **every** prefix axis without exceptions.

Consequently if $\Lambda_L=T$ for every $L$, a diagonal choice gives minimum odd length tending to infinity. Neither a fixed auxiliary graph nor cancellation of the exterior is justified by the reduction. For every fixed $L$ we have the finite inequality
$$
 h\log(T/\Lambda_L)\le\Delta+\log(1+2E/M),
$$
where $h$ counts offending axes, by the same first construction.

## Exact theta threshold

Write $r=R_{02},s=R_{03}$, and set
$$
 B=\begin{pmatrix}0&r&s\\r&0&r\\s&r&0\end{pmatrix},\qquad
 \lambda=\frac{s+\sqrt{s^2+8r^2}}2 .
$$
Then for either $\psi=\vartheta$ or $\psi=\vartheta'$,
$$
 \boxed{\psi(H(G))=T\quad\Longleftrightarrow\quad
 \psi(\overline G)\ge1+\lambda .} \tag{1}
$$
Here $1+\lambda\approx2.3265$. Use the primal maximizing sum of entries of a trace-one PSD matrix zero on edges, with entrywise nonnegativity for $\vartheta'$.

**Necessity.** Sum the rows and columns of a primal optimizer by underlying letter. The result is feasible on $C_7$ with unchanged objective and trace since each fiber is a clique. At equality the result must be $R/7$. To check uniqueness, the PSD comparison $P-J/T$ has kernel spanned by frequencies $0,\pm3$. Pairing with a maximizing matrix gives zero, so its range lies there. Write it in the complex character basis with coefficient matrix symmetric in the two ordinary (nonconjugated) character factors. On evaluating at $(x,x+1)$, the frequencies $\pm6$ force the two same-sign quadratic coefficients to zero. Frequencies $\pm3$ force the cross terms with the constant to zero, since $1+e^{\pm6\pi i/7}\ne0$. The remaining constant and opposite-frequency terms are fixed by the edge zero and trace, giving $R/7$.

Restrict the original optimizer to the three split fibers and multiply its rows and columns by the respective components of a positive Perron vector of $B$. Sum by the label $v$ alone. The result is supported on the diagonal and edges of $G$ with trace equal to the squared norm of that vector divided by seven. Its ratio of total sum to trace is exactly $1+\lambda$ by the three-letter compression. Normalize to prove necessity.

**Sufficiency.** Take an optimal matrix $Y$ for $\psi(\overline G)=t\ge1+\lambda$. Drop zero diagonal vertices and write $p=\operatorname{diag}Y$, $D=\operatorname{diag}(p)$ and $Z=D^{-1/2}YD^{-1/2}$. The diagonal of $Z$ is one and its largest eigenvalue is $t$. Indeed any unit vector $z$ gives the feasible rescaling $\operatorname{diag}(z)Z\operatorname{diag}(z)$ in the ordinary case. In the nonnegative case a top eigenvector can be taken nonnegative. The Rayleigh quotient at $\sqrt p$ is $t$, so $\sqrt p$ is a top eigenvector. Thus
$$
 Q=(Z-I)/(t-1)
$$
is supported on edges of $G$, fixes $\sqrt p$ and has all eigenvalues in $[-1/\lambda,1]$.

Make a matrix on the split alphabet as follows. Use $I$ on each split diagonal block, $B_{ab}Q$ between split letters, $R_{aj}\sqrt p$ between split and ordinary letters, and $R$ restricted to ordinary letters elsewhere. On the span of the ordinary letters and the three copies of $\sqrt p$ this is $R$. Each orthogonal label eigenmode with eigenvalue $\gamma$ gives $I_3+\gamma B\succeq0$ since $\lambda_{\min}(B)\ge-1$ and $\lambda_{\max}(B)=\lambda$. Scale each split row and column by $\sqrt{p_v}$, divide the matrix by seven and restore dropped vertices with zeros. This is feasible, preserving nonnegativity when required. Summing by letter gives $R/7$, proving (1).

## Quantitative consequences

The necessity proof also shows uniform separation below $T$ when $\psi(\overline G)\le1+\lambda-\epsilon$. Otherwise the seven-letter compressions of a sequence tending to $T$ converge to $R/7$ by compactness and uniqueness. Rescaling on the three fibers and summing as before gives ratios tending to $1+\lambda$, impossible.

In particular, after the allowed exceptions, on all but $o(k)$ selected axes **every** assigned triple graph $G_i$ must satisfy $\vartheta(\overline{G_i})\ge1+\lambda-o(1)$ under the equality hypothesis. Otherwise take a positive fraction violating a fixed tolerance, discard exceptions and rotate as above. The disjoint union of the original offending graphs has complementary theta at most the same threshold since the optimizing matrices are block diagonal and trace splits. For its split graph $H$ we have a uniform ordinary theta gap, contradicting the product bound. This argument uses ordinary Lovász theta. We do not assume submultiplicativity of $\vartheta'$.

Every homomorphism to an odd cycle of length at least five is excluded on those typical triples. Odd cycles of length at least five map into the pentagon by following a five-step circuit with extra backtracks. Grouping by the images preserves feasibility for the complementary theta primal, giving at most $\sqrt5<1+\lambda$. Bipartite graphs also map into the pentagon. More generally the same argument works with any target of complementary theta bounded away below the threshold.

Conversely, if $Q$ is a symmetric nonnegative stochastic matrix supported on the edges of $G$ with least eigenvalue at least $-1/\lambda$, the matrix $(I+\lambda Q)/|V(G)|$ proves $\vartheta'(\overline G)\ge1+\lambda$. The [translation graphs](LIFTS.md) have this property at arbitrarily large odd girth. Hence neither of the two single-letter tests can give the required uniform loss in $\Lambda_L$. For a high-girth graph with least eigenvalue below that threshold the particular stochastic witness fails. This alone says nothing about the optimal test.

## Status of G16

The [brief](G16.md) was answered by Gemini via agy. Its fixed-target construction, the spectral sufficient condition, the cycle obstruction and the seven-letter uniqueness argument survive review. The general graph threshold and the supremum equivalence above strengthen that answer. We use elementary translations in place of an external high-girth construction. The suggested test of ordinary theta on the square cannot lower its root by multiplicativity. An ordinary matrix rank calculation does not settle fractional Haemers, and failure for any one auxiliary graph does not bound the supremum. The example of [real words after extra deletions](LABELS.md) pinpoints a missing condition. Every pair inside a single label fiber still needs a legal separation.
