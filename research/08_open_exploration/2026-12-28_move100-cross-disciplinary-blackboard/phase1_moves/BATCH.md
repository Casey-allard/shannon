# A held-out block forced by failed separation counts

The [permutation test](HIDDEN.md) leads to a necessary prediction property of any code sequence whose far root stays strictly below the discrete benchmark. [FOCUS](FOCUS.md) exposed exact exterior letters and then a history on a marked block. Here the entire marked block is missing and all predictions use a **single noisy exterior**. There is no history on the missing block. The conclusion is an average prediction advantage rather than a multiplicity of partners.

Write $B_i$ for the coarse observation, $H_i$ for the assigned permutation and $Z_i=(B_i,H_i)$. Use the original single-role channel with no letter reveals. Input is a uniform codeword. The reference is iid uniform input, in which $H_i$ is uniform independent of $B_i$. Put
$$
 d(S)=|S|\log(120)-H(H_S\mid B_S),
$$
where $H(\cdot)$ denotes entropy in nats. By HIDDEN there is $\gamma>0$ with $d([n])\ge\gamma n$ eventually. Write $L=\log(120)+\log(126)$ as there are nine templates, two orientations and seven centers.

## Removing sites

One deletion reduces $d$ by a value in $[0,L]$. Indeed the increment for adding $i$ is
$$
 \log(120)-H(H_i\mid B_i,Z_S)
       +I(H_S;B_i\mid B_S).
$$
Choose $0<\eta<\gamma/(2L)$. One may delete **any** set of up to $\eta n$ positions before the following argument, leaving $A$ with $d(A)\ge\gamma n/2$. For an arbitrary order of $A$, expose all its coarse observations and then its permutations in order. For $i$ with predecessor set $S_i$ the summand in the chain rule for $d(A)$ is
$$
 \log(120)-H(H_i\mid B_i, B_{A\setminus i}, H_{S_i}).
$$
Here and below set subtraction of an index removes that singleton. Put $q_i$ equal to the posterior of $X_i$ on the exterior observations $B_{A\setminus i},H_{S_i}$, **excluding** $B_i$. The summand is the expected divergence to the full one-site reference less the expected divergence to its coarse projection. It is thus at most $\mathbb E D(q_i\Vert u)$ by data processing, with $u$ uniform. Since
$$
 D(q\Vert u)\le 7\|q-u\|_2^2
 =7\sum_x q(x)^2-1\le 7(\max_x q(x)-1/7),
$$
in every order the sum of Bayes advantages on the retained positions is at least $\gamma n/14$. The comparison uses the permutation increments. One cannot replace them by a sum of unconditional one-letter biases.

## Simultaneous predictions

Choose a uniform subset $A$ of size $m=n-\lfloor\eta n\rfloor$. Use all of $Z_{A\setminus i}$ for the predictors inside $A$, which can only improve the preceding total. A uniform $i\in A$ with this exterior has exactly the law of a uniform $(m-1)$-subset $E$ followed by a uniform $i\notin E$. Thus
$$
 \mathbb E_E\ \frac1{|J|}\sum_{i\in J}
 \mathbb E\left[\max_x\Pr(X_i=x\mid Z_E)-1/7\right]\ge\gamma/14,
 \qquad J=[n]\setminus E .
$$
In particular a positive fraction of these linear-size blocks admit simultaneous predictions of positive mean advantage. The expectation is over codeword and noise. It does not give a high-probability claim on each word.

At hypothetical theta attainment the average advantage from site priors alone is $o(1)$. For completeness, if a shift is needed to make the most likely letter at each site zero, perform it first. The [single-letter diagonal perturbation](../../2026-12-27_move99-configuration-entropy/JOINTTYPE.md#step-1-uniform-marginals-with-exponential-errors) gives a supported matrix $P+zB+C z^2I\succeq Q\succeq J_7/T$ with diagonal $1+z(\mathbf1_{x=0}-1/7)+Cz^2$. Tensor it and restrict to the code, where the left is diagonal. Testing at the uniform vector on a subset of words with a fixed positive excess of zeros bounds its size by $T^n e^{-\Omega(n)}$ for small negative $z$. Thus the mean excess vanishes. The same argument works on any prescribed positive-density held-out block.

## When a low Fourier mode is predicted

For $j=1,2,3$ write $m_{ij}=\mathbb E[e^{2\pi ij X_i/7}\mid Z_E]$. Fourier inversion bounds each advantage by $\tfrac27\sum_j |m_{ij}|$. Either the third mode carries a positive mean signal or one of the two lower modes does, allowing passage to a subsequence. In the latter case the following extra restriction holds for a chosen block $J$ with $k=|J|$ linear in $n$.

Fix such a lower mode and choose $a_i(Z_E)$ of modulus one aligning its phase, so $d_i(x,Z_E)=\Re(a_i(Z_E)e^{2\pi ijx/7})$ has mean at least $\rho>0$ averaged over $i\in J$. Set
$$
 F(x_J,Z_E)=\prod_{i\in J}(1+s d_i(x_i,Z_E)),\qquad
 g(x)=\mathbb E[F\mid X=x],\qquad 0<s<1/2.
$$
Jensen gives $\mathbb E_C g\ge\exp(k(s\rho-s^2))$. In the [mask proof](MASKS.md) decompose $g$ by the exact set $H\subset E$ of exterior high frequencies. No high mode occurs on $J$. The weighted squared Fourier norm used there now costs at most
$$
 (1+s^2/(2\lambda_j))^k.
$$
Indeed expand first in the target coordinates. At each fixed exterior observation the constant coefficient has modulus one and each of the two active coefficients has modulus $s/2$ per axis. Divide their squares by the Lovász eigenvalues on the targets, then use the exterior channel Bessel bound on each coefficient function. Hence for any family $\mathcal A$ of exterior masks,
$$
 \left\|\sum_{H\in\mathcal A}g_H\right\|_{L^2(C)}^2
 \le e^\Delta (1+s^2/(2\lambda_j))^k\sum_{H\in\mathcal A}0.153^{|H|}.
$$
The exterior channel here has no reveal. Its squared singular values can only decrease from those checked in MASKS. At $\Delta=o(n)$ choose $s$ small enough that $2(s\rho-s^2)>\log(1+s^2/(2\lambda_j))$. Any family with subexponential weighted sum is exponentially negligible relative to the required mean. The strict margin also permits a small positive exponential rate for that weighted sum. By the binomial bound in MASKS this covers the union of all masks of size at most $c n$ for sufficiently small fixed $c>0$, all of size above $0.35|E|$, and any additional sufficiently small exponential list. Thus even prediction of a low mode requires contributions from many masks with linearly many exterior high frequencies. The argument divides by $\lambda_j$ and does not apply to the third mode on the targets.
