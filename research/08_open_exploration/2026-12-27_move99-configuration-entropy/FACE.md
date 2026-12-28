# What a bounded odd cycle theorem would imply about spectral points

**Update.** [B77](PALETTE.md) proves the unrestricted target supremum equals the original capacity at every fixed cutoff. A fixed finite target is a different question.

Write $C=C_7$ and use the split graph $H(G)$ and $\Lambda_L$ from [G16 review](G16-REVIEW.md). The issue with large exteriors is that $\Theta$ need not multiply over different inputs. The following argument uses multiplication only by an individual spectral point. It does not cancel a catalyst or interpolate two upper bounds, both pitfalls in [the earlier catalyst work](../../../docs/BREAKTHROUGHS.md).

## Dual form under sharpness

Let $\mathcal X$ be the graph spectrum, the normalized cohomomorphism-monotone functions additive under disjoint union and multiplicative under strong product. We use [Zuiddam's Theorem 1.1(ii)](https://arxiv.org/pdf/1807.00169#page=3), $\Theta(A)=\min_{f\in\mathcal X} f(A)$ for each graph $A$. The spectrum is compact for pointwise convergence. Indeed $0\le f(A)\le |V(A)|$ by monotonicity, and the defining conditions are closed in this product of compact intervals. Write $\mathcal X_T=\{f:f(C)=T\}$ within this spectrum, containing Lovász theta.

If $\Theta(C)=T$, then for each $L$
$$
 \boxed{\displaystyle\Lambda_L
  =\min_{f\in\mathcal X_T}\ \sup_{\mathrm{og}(G)>L}f(H(G)).} \tag{1}
$$
For a fixed $G$, denote its contribution to the supremum defining $\Lambda_L$ by $a(G)$, taking the supremum over $k,m$ only. Each $f$ in the indicated set gives $a(G)\le f(H(G))$. For the opposite direction take any integer $d\ge0$. Repeating the mixed graph and using the capacity formula gives
$$
 a(G)\ \ge\ \Theta(H(G)\boxtimes C^{\boxtimes d})/T^d
   = \min_{f\in\mathcal X} f(H(G))(f(C)/T)^d .
$$
All ratios are at least one under sharpness. The minimum is bounded above by $T$ using theta. Along a subsequence of minimizers for $d\to\infty$, compactness gives a limit, necessarily in $\mathcal X_T$ since $f(H(G))\ge3$. Thus $a(G)=\min_{f\in\mathcal X_T} f(H(G))$. Countably many finite graphs up to isomorphism suffice here.

The family of targets is directed. For finitely many graphs $G_i$ use their disjoint union $G$, which has odd girth above $L$ if all $G_i$ do. Every $H(G_i)$ is an induced subgraph of $H(G)$. A minimizer for this union therefore satisfies $f(H(G_i))\le\Lambda_L$ simultaneously. The finite intersection property on the compact set $\mathcal X_T$ completes the proof of (1).

## An unconditional equivalence

Consequently the bounded odd cycle prediction is equivalent to existence of a spectral point $f$, integer $L$ and $\epsilon>0$ with
$$
 f(C)\le T,\qquad f(H(G))\le T-\epsilon\quad\text{for every }\mathrm{og}(G)>L . \tag{2}
$$
Sufficiency follows by applying the point to each mixed graph. Necessity under sharpness is (1). In the strict case a minimizing point for $C$ works by collapse. This argument gives no way to assume the strict case when looking for the point.

Thus if the prediction is proved and theta is sharp, there must be **another** minimizing point on $C$ distinct from theta. The [single-letter classification](G16-REVIEW.md) excludes theta in (2) for every finite $L$. Conversely if theta is the unique minimizer at value $T$, there are actual code assignments defeating every fixed length bound. Neither uniqueness nor sharpness has been proved. This explains why matrix bounds alone are unlikely to answer the length question.

## A test using the complement

Let $J(G)$ be the subgraph of $H(G)$ induced on the three split letters. On the diagonal pairing of each split-graph vertex with its underlying letter in $\overline C$, the induced subgraph of $H(G)\boxtimes\overline C$ is exactly $J(G)\sqcup\overline K_4$. Distinct letters that are adjacent on $C$ are separated by the complementary coordinate, and separated letters outside the triple are already distinguished. Inside the triple the original split graph is unchanged. Thus every point obeys
$$
 f(H(G)) f(\overline C)\ge4+f(J(G)).
$$
The supremum of $\Theta(J(G))$ over $\mathrm{og}(G)>L$ is precisely the supremal root size $R_L$ of ternary word families whose pairs can each be assigned to a differing position with no monochromatic odd cycle through $L$. Indeed a split word projects to such a ternary word, and conversely the disjoint union of the assigned graphs gives the labels as before. Consequently a point satisfying (2) must have $f(\overline C)\ge(4+R_L)/(T-\epsilon)$. In particular if $R_L=3$ then such a point pays a strict complementary cost even in the case $f(C)=T$. For points taking $\sqrt5$ on the pentagon this must also respect W32.3 when its hypotheses hold.

The complete-family obstruction in [RAMSEY](RAMSEY.md) only controls growing lengths. There is no inference here that $R_L=3$ at fixed $L$, or that an estimate of $R_L$ alone establishes (2).
