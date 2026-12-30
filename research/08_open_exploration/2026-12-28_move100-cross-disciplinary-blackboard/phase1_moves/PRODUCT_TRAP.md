# A strict local optimum in every power loses at five uses

[Flat count](FLAT_PROFILE.md) · [integer certificate](../checks/product_trap.py) · [G184](../G184.md)

The product inequalities of [Mossel, Oleszkiewicz and Sen](https://arxiv.org/abs/1108.1210) motivate using powers below one. A positive lower bound on the bilinear form for arbitrary nonnegative inputs of unit quasi-norm fails on two point masses at a forbidden pair. Here both arguments of the form are the **same** nonnegative vector. This removes that obstruction, but even global one-site optimization followed by arbitrary small correlated changes can miss a better state. This directly tests the interpretation of the previous numerical product solutions.

## A dual test with a restricted interval

Use natural logs. Let $K_n=(I+A(C_7))^{\otimes n}$. For a law on n letters let H be entropy and J the minimum mutual information over [closed self-couplings](../../2026-12-27_move99-configuration-entropy/JOINT.md). Define
$$
 b_n(t)=\frac1n\sup_\mu [(1-t)J(\mu)+tH(\mu)],\qquad b(t)=\sup_n b_n(t).
$$
For $0<t<1$, set $p=2(1-t)/(2-t)$. Then
$$
 e^{nb_n(t)}=\max_{x\ge0,\ x\ne0}
 \left[\frac{(\sum x_i^p)^{2/p}}{x^\top K_n x}\right]^{1-t}. \tag{1}
$$
Indeed, on the support of $\mu$ the entropy-maximizing coupling has entries $x_i x_j K_{n,ij}/q$ where $q=x^\top K_n x$. Small equal positive masses on all allowed off-diagonals with the remaining row masses on the diagonal give strict feasibility. The entropy derivative at zero forces full relative support, and the row and column multipliers can be symmetrized by uniqueness. Conversely every such scaled coupling maximizes entropy for its marginal by relative entropy. Substitution gives the log of the objective in (1) minus
$(2-t)D(\mu\|x^p/\sum x^p)$. At a maximum on the right the vector is positive (adding a missing entry gains order $\epsilon^p$ at cost $O(\epsilon)$). Stationarity gives $K_n x\propto x^{p-1}$ so the divergence vanishes. Scale uniquely to $K_n x=x^{p-1}$. Then $q=\sum x_i^p$ equals the value in (1).

Set $a=\log3$, $f=0.337748$. The following is an equivalence for the **sufficient test** of the previous note, not an equivalence for strictness itself.
$$
 F(3)< f \quad\Longleftrightarrow\quad
 \exists\,0.245<t<0.293:\quad b(t)<a+tf. \tag{2}
$$
To see this, close the union of the points $(J/n,H/n)$ over all lengths. It is compact and convex by independent products (J adds by subadditivity of paired entropy and the product coupling). The largest second coordinate at first coordinate at least a is $U(a)$. Indeed $J\ge-\log\Pr(\text{iid conflict})$ by relative entropy on that event. Conversely a fixed rational type repeated on many blocks has iid conflict probability at most polynomial times $\exp(-mJ)$ by pair types on m blocks. For irrational laws use converging rational types, since compactness of couplings gives lower semicontinuity of J. At the boundary mix first with a code above rate three. This proves the assertion including closure.

Since $f<\log2$, the flat count formula reduces the left side to disjointness from $[a,\infty)\times[a+f,\infty)$. Strict separation gives nonnegative coefficients summing to one. Both must be positive by the code and uniform laws. The [Ocean lower bound](OCEAN_SLOTS.md) excludes $t\le0.245$ even on independent sets. The scaled one-letter vector $(57,57,10,100,3,100,10)$ excludes $t\ge0.293$ by evaluation at 0.293 and 1 and linearity. All comparisons are enclosed in the checker. Every independent set gives $b(t)\ge\log c$. In particular the missing bound must be uniform in length.

## A certified failure inside the interval

Take $t=6/23$, $p=17/20$. Then
$$
 3.25< e^{b_1(t)}\le3.251<367^{1/5}\le e^{b_5(t)}.
$$
The [five-use witness](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json) is independently pair-checked. Its indicator in (1) suffices. Accordingly **even mixing all one-site laws with independent codes of rates at most 3.2588588840205** by time sharing cannot reach the test boundary. Their normalized weighted score is at most $\log(3.2588588840205)<a+0.318t$, so at normalized J at least a their normalized entropy excess above a is below 0.318. This does not cover correlated noisy versions of the codes.

Here are the details of the one-site certificate. A rational trial vector $x_i=y_i^{20}$ from the checker proves the lower inequality by raising to power 23. Every scaled stationary vector satisfies
$$
 x_i^3(x_i+x_{i-1}+x_{i+1})^{20}=1,\qquad 0<x_i\le1.
$$
Given intervals for the two neighbors, the unique positive root decreases with their sum. The checker encloses it by integer bisection with outward rounding. No symmetry reduction is used. Contract these intervals and bisect a widest coordinate when stalled. Every discarded box is inconsistent or its upper corner has energy at most 3.25. For every remaining terminal box the upper energy is at most 3.251 and exact rational elimination proves
$$
 K_1+0.149\,\mathrm{diag}((K_1x)_i/x_i)\succ0.
$$
For this last test replace each diagonal ratio by one plus lower neighbor sum divided by upper central value. The check covers the continuum, with 1471 boxes visited in total.

## Why small simultaneous variations also fail

Take any product X of scaled one-site maximizers in n positions, and $D=\mathrm{diag}(X^{p-2})$. Then $K_nX=X^{p-1}$. The symmetric matrix $D^{-1/2}K_n D^{-1/2}$ is a tensor product. Each factor has eigenvalues in $(-0.149,1]$ by the preceding certificate and similarity to a stochastic matrix (its positive eigenvector at 1 has entries $x_i^{p/2}$). Thus the same lower bound holds in every power.

Normalize a competitor Y by $\sum Y_i^p=\sum X_i^p$. If $0\le Y_i\le1.003X_i$ for every i, Taylor's inequality for the concave power on these intervals gives for $h=Y-X$
$$
 2h^\top K_n X\ge(1-p)(1.003)^{p-2}h^\top D h.
$$
The inequality extends to zero by continuity. Since $0.15/(1.003)^2>0.149$, expanding the energy proves $Y^\top K_n Y>X^\top K_n X$ whenever $Y\ne X$. Thus this neighborhood excludes **every** improvement including correlated changes and deletions. At lengths divisible by five, the repeated five-use witness beats the product exponentially anyway. This is a relative coordinate condition after normalization, with no claim about a fixed total variation radius.

**Implication for the search.** The power inequality to challenge at $t=6/23$ is $e^{b_n(t)}<3\exp(6f/23)$ with uniform slack. Beating 3.251 alone does not challenge that inequality. A single failing block rules out this price only. To refute (2) by witnesses, their affine scores must cover the remaining interval. The duality uses arbitrary laws including keyed constructions. The numerical contraction and local obstruction are C7-specific. The pentagon at equality already precludes any general strict pressure bound below theta by taking its five-word square code, regardless of local stability.
