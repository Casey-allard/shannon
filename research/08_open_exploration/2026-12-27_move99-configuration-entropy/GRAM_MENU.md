# Why a fixed collection of Gram matrices runs out

The [product theorem](PRODUCT_TESTS.md) chooses the Gram after the test is known. Can that dependence be avoided by a short list of Gram matrices at each length? The following obstruction allows arbitrary matrices across all coordinates. Unlike B79 this test concerns a geometric certificate, not the entropy of clique labels.

Fix $1<c<2$. On each coordinate choose the constant test or the indicator of a report. The two normalized amplitude vectors are
$$
 f_0=\mathbf1/\sqrt T,\qquad f_1=(1,u^{c/2},0,0,0,0,u^{c/2}).
$$
For pattern $b\in\{0,1\}^D$ put $F_b=\bigotimes_i f_{b_i}$. Say a word Gram $G$ certifies $b$ at cost $A$ if $G$ has unit diagonal, vanishes between words separated somewhere and $A G\succeq F_b F_b^\top$. Here $G$ is PSD on **all** words. Restricting to any code then gives the desired test with factor $A$.

**Theorem.** If $N$ such matrices together cover every pattern at cost $A$, then
$$
 NA\ \ge\ \left[1+\frac{2u}{7(1+2u)}(1-u^{c/2-1})^2\right]^D.
$$
The same holds if a convex combination from the list can be used separately for each pattern.

**Proof.** With $\phi_i=6\pi i/7$, let $b_0=\mathbf1/\sqrt{7(1+2u)}$, $b_1=\sqrt{2u/[7(1+2u)]}\cos\phi$, and $b_2$ the sine version of $b_1$. The unit-trace matrix $R=\sum_{j=0}^2 b_j b_j^\top$ has zero entries on neighboring letters. Thus $\operatorname{tr}(R^{\otimes D}G)=1$ for every such Gram. Write $B_b=\bigotimes_i b_{b_i}$. Positivity gives
$$
 \sum_{b\in\{0,1\}^D} B_b^\top G B_b\le1 .
$$
For each pattern some list entry has $A B_b^\top G B_b\ge(B_b^\top F_b)^2$, even for a convex combination. Sum over patterns and matrices. The required budget is $(\langle b_0,f_0\rangle^2+\langle b_1,f_1\rangle^2)^D$, giving the formula.

Each of these particular product tests individually passes on every code already at $7/4$ by [the product-support calculation](G20-REVIEW.md). The exponential lower bound applies even for $c$ arbitrarily close to two. At two, the cosine term vanishes exactly. This rules out subexponentially many shared PSD dominations with subexponential cost. It does not rule out a test-dependent Gram, a representation designed for the physical code only, or other methods of bounding the operator. The signed witness requires the stated amplitude domination and need not apply to a certificate using different, entrywise larger amplitudes.
