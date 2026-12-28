# Recovering separation from role assignments alone

[CONDITIONAL](CONDITIONAL.md) uses a random reveal of actual letters as well as the permutation. Here the detector gets **no letters**. We hide a little permutation information internally and recover a pair statistic from it.

## Result

Keep the original ROLES templates. For coarse sequence $b$ with positive code output probability, let $a_0(b)$ be the overlap between the code law of the permutation given $b$ and uniform permutations. On sets $D_n$ with at least $0.35n$ occurrences of template six and uniformly $a_0(b)\ge e^{-o(n)}$,
$$
 \frac{Z_{\rm far}(C)}{L_*(M^{1/n})^n}
 \ \ge\ e^{-o(n)}\sum_{b\in D_n}P(b)L(b)^4 .
$$
The template count has exponentially small lower tail under $P$ by the [rational weight check](../checks/five.py). A strict far-root failure therefore implies $\mathbb E_P a_0(B)=e^{-\Omega(n)}$, by the cutoff argument in CONDITIONAL.

## Inside a fixed coarse sequence

Call the original role permutation sequence $H$. As in CONDITIONAL retain a common subset $C_b$ of at least $e^{-o(n)}$ conditional input mass, using **only $H$** in the good-output argument. For each role the likelihood $g_r(H)$ of $H$ after retention relative to uniform has exponentially small upper tails above $e^{\alpha n}$ for every fixed $\alpha>0$ under its own law.

Pass $H$ through independent transitions to a public permutation sequence $J$, keeping each entry with probability $1-\delta$ and otherwise drawing a fresh uniform permutation. The reference $J$ is uniform. At a site with $J=j$ the reference posterior offset vector for role $r$ is
$$
 w_{j,r}=(1-\delta)v_{j(r)}+\delta\bar v,\qquad
 \bar v=\tfrac15\sum_{\ell=1}^5 v_\ell ,
$$
where the $v_\ell$ are that site's template vectors. The retained likelihood $g'_r(J)=\mathbb E_0[g_r(H)\mid J]$ inherits the upper tails by projection. Its log changes by at most $\log998$ on replacing one permutation. Thus under uniform $J$ the absolute normalized log tends to zero with exponential tails at fixed tolerance by the [bounded differences transfer](ROLES.md#one-frame-for-all-roles).

Use an auxiliary reference with uniform $J$ and, given $J$, five **independent** draws of $(H_r,X^r)$ from the corresponding single-role reference conditioned on $J$. The five hidden permutations need not agree. In the sampling law keep $J$ uniform and condition each draw separately on $X^r\in C_b$. On $(J,H_1,\ldots,H_5)$ the sampling density relative to the auxiliary reference is exactly
$$
 \prod_r g_r(H_r)/g'_r(J).
$$
Indeed $J$ given $H_r$ adds no information about $X^r$. Each factor has exponentially small upper tails on the log-per-site scale under sampling. For the numerator, use the retained joint law of $(H_r,J)$ and split at $1/g'_r(J)\le e^{\rho n}$ with $\rho$ smaller than the numerator tail exponent. The complementary event is exponentially small under the sampling law's uniform $J$. Thus any exponentially unlikely event of these permutations under the auxiliary reference remains exponentially unlikely under sampling.

## A bounded inverse on one template

On a template-six site fix $J=j$ and role $r$'s offset $x$. Under either law the probability of the hidden row $\ell=H_r(r)$ is $q_\ell v_\ell(x)/w_{j,r}(x)$, where $q_\ell=(1-\delta)\mathbf1_{\ell=j(r)}+\delta/5$. The matrix $V_{\ell d}=v_\ell(d)$ has rank three by [exact check](../checks/five.py). For a left inverse $AV=I$, the score
$$
 f_d(\ell,j,r)=w_{j,r}(d)A_{d\ell}/q_\ell
$$
has conditional mean $\mathbf1_{x=d}$. Its values are bounded for each fixed $\delta>0$.

For each pair multiply the two roles' scores for opposite endpoints and sum over the two orders. Sum over template-six sites. Given $J$ and all five words, the hidden coordinates are independent across sites and roles, even after restriction to $C_b$. Thus this sum differs from the actual count of twos there by $o(n)$ in probability, with exponential tails at fixed tolerance. Under the auxiliary reference the score is a sum of independent bounded terms. Its expectation per template-six site tends as $\delta\downarrow0$ to
$$
 \tfrac1{10}\sum_{\ell<m}
 (v_\ell(-1)v_m(1)+v_\ell(1)v_m(-1))=0.0535.
$$
Indeed its mean is the opposite-endpoint probability for the softened vectors $w$ averaged over $j$. For small fixed $\delta$ the total mean exceeds $0.018n$. Concentration of the score transfers to sampling by the permutation density bound. Concentration given the words now gives every pair at least $0.01n$ twos with probability tending to one.

## Returning to the actual kernel

Under the auxiliary reference the probability of all five memberships in $C_b$ and the far event is at least $e^{-o(n)}\lambda_b(C_b)^5$ by the typical bounds for $g'_r(J)$, with $\lambda_b$ as in CONDITIONAL. After forgetting the hidden variables this reference uses the vectors $w$ at the common permutation $J$. Pointwise $w_{j,r}\le (1+997\delta)v_{j(r)}$ on their common support. The original reference therefore gives at least the same lower bound divided by $(1+997\delta)^{5n}$. Integrate over $b$ and convert as before. Send $n$ to infinity **before** sending $\delta$ to zero. No uniform bound on the inverse as $\delta$ vanishes is needed.

## The information requirement

Let $D_{\rm full}$ and $D_{\rm coarse}$ be the divergences of the role outputs from their respective uniform-input references with and without the permutation. Their difference is the mean conditional divergence to uniform permutations. Conditional overlap is the expectation under the true law of the exponential of minus the positive part of the log density. Its negative part has expectation at most one. Jensen therefore yields
$$
 \mathbb E_P a_0(B)\ \ge\ \exp[-1-D_{\rm full}+D_{\rm coarse}].
$$
A failure requires a **linear difference** of divergences. This holds on every subcode losing $o(n)$ log size. Concentration already visible in the common centers cannot alone supply this difference.

One may also change the detector. Perturb the nine templates arbitrarily little to give each matrix rank three, possible by density of that condition in the positive simplex. Recompute the nine weights by the same inverse as in ROLES. Invertibility, positive weights and the strict pair probabilities above $0.04$ persist by continuity. Now the inverse test works at all sites and no frequency restriction on $b$ is needed. This statement uses overlap for the changed channel.
