# Which modes must carry the role detector?

[DETECT](DETECT.md) gives local reasons for exponential discrimination. Here is a necessary condition on **any** detector using the original [role channel](ROLES.md), with reveal probability $0.02$, on actual codes approaching theta. Unlike a single bandlimited majorant in [BAND](BAND.md), the test need not have restricted Fourier support.

Let $f$ be a function of the augmented output, $g(x)=\mathbb E[f\mid X=x]$ under the memoryless channel. Let $g_H$ be its Fourier component with frequency $\pm3$ on exactly the sites in $H$. For a separated code $C$ put $\Delta=n\log T-\log|C|$. For any collection $\mathcal A$ of subsets of sites,
$$
 \left\|\sum_{H\in\mathcal A}g_H\right\|^2_{L^2(C)}
 \le e^\Delta\|f\|^2_{L^2(P^0)}
          \sum_{H\in\mathcal A}0.153^{|H|},
$$
using the uniform code law and the uniform-input output reference.

**Proof.** With normalized counting measure the single-site conditional expectation operator from outputs to inputs has squared singular values on the character modes given by $\mu_0=1$ and
$$
 \mu_j=0.02+0.98\,\mathbb E_v\left|\sum_{d=-1}^1 v_d e^{2\pi ijd/7}\right|^2,\quad j\ne0.
$$
Indeed the adjoint sends a character to its posterior mean. The revealed value has modulus one and otherwise the posterior is a random shifted and reflected template vector $v$. The uniform center makes distinct modes orthogonal. Put $\lambda_j=(1+2u\cos(2\pi j/7))/(1+2u)$. The [replay](../checks/five.py) gives $\mu_j<\lambda_j$ for $j=1,2$ and $\mu_3<0.153\cos(\pi/7)$. By tensoring the adjoint and using Bessel,
$$
 \sum_\xi |\widehat g(\xi)|^2/\prod_i\mu_{\xi_i}\le\|f\|^2_{L^2(P^0)}.
$$

On sites outside $H$ use the Gram $P=I+uA$. On $H$ multiply its entries by $\cos(6\pi(x-y)/7)$. This averages two character conjugations, so the new matrix is PSD, has unit diagonal and still vanishes at separating distances. The normalized eigenvalues on these sites become $(\lambda_{j+3}+\lambda_{j-3})/2$, equal to $\cos(\pi/7)$ at either high frequency. The tensor Gram restricts to the identity on $C$. For its normalized eigenvalues $\Lambda_\xi$ (ordinary eigenvalues divided by $(1+2u)^n$), restriction of a function $v$ in its range therefore satisfies
$$
 \|v\|^2_{L^2(C)}\le e^\Delta\sum_{\Lambda_\xi>0}|\widehat v(\xi)|^2/\Lambda_\xi .
$$
Indeed restriction composed with the ordinary Gram square root has orthonormal rows. Apply this to $v=g_H$ and bound $\prod_i\mu_{\xi_i}/\Lambda_\xi\le0.153^{|H|}$ on its support. Sum norms and use Cauchy–Schwarz, followed by the preceding Bessel bound.

**Consequence.** If the far root falls strictly below the discrete benchmark along a sequence approaching theta, ROLES supplies a test indicator with reference mass at most $e^{-\delta n}$ and acceptance on the code tending to one exponentially. Choose small $a>0$ with $h(a)+a\log(0.153)<\delta$, where $h$ is binary entropy. The contribution of all $|H|\le an$ is exponentially small in code norm. So is that of all $|H|\ge0.35n$, since $h(0.35)+0.35\log(0.153)<0$ and the function decreases thereafter. One may additionally remove any $e^{\delta n/2}$ masks. The remaining sum still converges to one in code norm. This is a restriction on the expansion of the detector, not a claim that its algorithm consults exponentially many masks. A repeated local test can also have a distributed expansion.
