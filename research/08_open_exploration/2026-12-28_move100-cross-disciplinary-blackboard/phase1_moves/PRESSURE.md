# How much does a confusable exterior cost?

The [repeated complement](FOCUS.md#why-the-marked-cuts-alone-cannot-prove-a-loss) passes the first-separation tests with zero terminal loss. [Move 99](../../2026-12-27_move99-configuration-entropy/SPECTRUM.md) counted large singular values at a fixed threshold and needed a substantial signed sum. Here we sum powers of **all** singular values using the actual exterior Gram. Even exponentially small surviving mass has a price. This avoids the [G38](../phase3_audit/G38.md) assumption that a masked support contracts strictly. The Fourier frame argument came from the physics review.

## Three estimates

Use natural logs. Split a separated code of size $M$ into $m$ exterior and $k$ terminal coordinates. Use the uniform word law and allow repeated projections. Write
$$
 q=\cos(\pi/7),\quad c=\cos(2\pi/7),\quad u=1/(2q),\quad
 T=7/(1+2u),\quad P=I+uA(C_7),\quad
 b_j=\frac{q+\cos(2\pi j/7)}{1+q}.
$$
Thus $b_0=1$, $b_{\pm1}=\gamma=2q-1$, $b_{\pm2}=\delta$, $b_{\pm3}=0$.
Take any nonempty row and column subsets $A,B$ of the code. Let $W$ be a real matrix on them, zero unless the two exteriors are coordinatewise equal or adjacent. Set
$$
 D=(m+k)\log T-\log |A|,\qquad
 \sigma=\frac{|\mathbf1^\top W\mathbf1|}{\sqrt{|A||B|}} .
$$
For $p\ge2$ we have
$$
 \boxed{\operatorname{tr}|W|^p\ \ge\ e^{-D}\sigma^p G_p^m.} \tag{1}
$$
Use any applicable row below. No norm hypothesis is needed.

| Condition | $G_p$ |
|---|---|
| Nonnegative entries | $1+2\gamma c^p$ |
| PSD on the same indices, signs unrestricted, also valid for $p\ge1$ | $1+2\gamma^{p+1}+2\delta^{p+1}$ |
| Arbitrary signs | $v_0+\rho^p/Z_p^{p-1}$ as defined below |

For example, let $R$ be circulant with first row $(1,0,\gamma,2q(1-\gamma),2q(1-\gamma),\gamma,0)$. The stochastic matrix $K_0=R/T$ has spectrum $1,u,u,0,0,0,0$ by Fourier inversion. Label each side injectively by words of length $k$ over seven symbols, in any order. If $|W|$ **entrywise** is dominated by the indicated submatrix of $K_0^{\otimes k}$, then for even $p$
$$
 \operatorname{tr}(WW^\top)^{p/2}\le(1+2u^p)^k
$$
by expanding the alternating closed walks, taking absolute values and adding the missing walks. Thus for $k\le 2m$,
$$
 \begin{aligned}
 10\log\sigma&\le D-0.003m &&\text{for a nonnegative mask},\\
 12\log\sigma&\le D-0.0004m &&\text{even with signs},\\
 6\log\sigma&\le D-0.24m &&\text{for a PSD mask}.
 \end{aligned} \tag{2}
$$
See the [rational checks](../checks/pressure.py). In the first case one can retain **every** exterior-confusable edge and use arbitrary relabeling. A factor $e^{o(m)}$ in the entrywise bound adds $o(m)$ to the right. For any bounded ratio $k/m$ the nonnegative conclusion still holds with some fixed even $p$ because $c>u$. The same reasoning works for any fixed nonnegative product channel with top singular value one, simple, and remaining singular values below $c$.

In particular take a uniform starting word, use its label and the product transition, and count a missing or exterior-separated destination as failure. For $A=B$ the success probability is $\sigma$ for the full mask. Every probability on successful pairs then costs at least $-\log\sigma$ in relative entropy against the unconditioned law, by conditioning. A subexponential mixture of relabelings cannot evade the bound even by selecting the best label system per starting word, by summation.

## Fourier proof

Write $f_\omega(x)=|A|^{-1/2}\exp(2\pi i\omega\cdot x_E/7)$ on rows, $g_\omega$ similarly on columns. With $P_E$ the product Gram evaluated on row exteriors,
$$
 \sum_\omega b^{\otimes m}_\omega f_\omega f_\omega^*
   = T^m P_E/|A| \preceq e^D I .
$$
The identity is Fourier inversion. For the inequality, tensor the exterior vectors with the terminal cycle vectors. The result is orthonormal by separation. Project onto the terminal product handle, which has overlaps $T^{-k/2}$. This gives $P_E\preceq T^k I$.

By Cauchy–Schwarz and scalar Jensen in the spectral measure,
$|f_\omega^*Wg_\omega|^p\le f_\omega^*(WW^*)^{p/2}f_\omega$. For PSD $W$ one can instead use $W^p$ directly for $p\ge1$. Sum with the frame weights. It remains to lower bound this weighted sum of absolute powers.

* For nonnegative $W$, keep only frequencies $0,\pm1$. Average over independent signs on the nonzero sites. On the allowed support the resulting product of cosines is at least $c^{|\mathrm{supp}\,\omega|}$. Apply Jensen before summing over supports.
* For PSD $W$, average over signs on frequencies of modulus 1 and 2. On allowed displacements $a$ each factor is $b_j+(1-b_j)\cos(6\pi a/7)$. The expansion beyond the constant consists of positive multiples of PSD kernels, since products of cosines of coordinate differences are Gram matrices. Their pairings with $W$ are nonnegative. Thus the average is at least $\sigma b^{\otimes m}_\omega$. Jensen and summation give the PSD row.
* For signed matrices, translate the frame frequencies independently by $0,1,-1$ with probabilities $1-\epsilon,\epsilon/2,\epsilon/2$, $0<\epsilon<1$. Each translation conjugates the frame by a diagonal unitary. The resulting product weights satisfy
$$
 v_0=1-\epsilon(1-\gamma),\quad v_{\pm1}=(1-\epsilon)\gamma+\epsilon(1+\delta)/2,\quad v_{\pm3}=\epsilon\delta/2.
$$
Put $\rho=(q+c)/(2+q-c)$, $s=(1+\rho)/2$, $h=(1-\rho)/2$. On any support $S$ use coefficients $s/2$ on each of $\pm1$ and $-h/2$ on each of $\pm3$, multiplied across $S$. The local Fourier sum on allowed displacements is exactly $s-h=sc+hq=\rho$. The absolute combined pairing is $\sigma\rho^{|S|}$. Weighted Hölder gives a contribution at least $v_0^{m-|S|}\sigma^p(\rho^p/Z_p^{p-1})^{|S|}$, where
$$
 Z_p=2((s/2)^p/v_1)^{1/(p-1)}+2((h/2)^p/v_3)^{1/(p-1)} .
$$
Sum over $S$. Equation (2) uses $\epsilon=.59^{12}$.

## Separating the two losses

Take both sides to be the whole code. For an optimal exterior representation as in [TRANSPORT](TRANSPORT.md), let $x_e$ be its squared handle overlaps, $F=\mathbb E\log x_e$. Then the prefix and terminal losses are
$$
 D_E=m\log T+F,\qquad L=k\log T-\log M-F.
$$
Both are nonnegative by the product handle and Bessel, and their sum is the total deficit. There are two refinements of (1).

1. For any contraction fixing $\mathbf1$ replace $e^{-D}\sigma^p$ by $e^{-D_E}$. In particular if the **entire** product transition is supported on confusable exteriors using the same bijection on both sides, $k\le2m$ forces $D_E\ge0.24m$ irrespective of terminal loss.
2. For $W_*$ the Gram of the optimal exterior vectors on full words divided by $T^k$, replace that factor by $e^{-D_E-pL}$. In particular if $\operatorname{tr} W_*^6\le(1+2u^6)^k$ and $k\le2m$, then $D_E+6L\ge0.24m$.

To prove both, tensor $N$ copies of the code and restrict to words with $\log x^{\otimes N}$ within $N\eta$ of $NF$, for any $\eta>0$. Their fraction $a_N$ tends to one. The [complementary representation](TRANSPORT.md#the-score) has squared overlaps $\pi_e/x_e$ for exterior probability $\pi_e$. Tensor it over copies and split repeated labels by orthogonal tags for the full words within each exterior, with uniform tag handle. The tags can all use the same space and handle by rotating each exterior's tag basis independently. Pairing with the physical exterior vectors gives orthonormal vectors. Projection onto the complementary handle gives
$$
 \operatorname{diag}(t) P_{E^N}\operatorname{diag}(t)\preceq I,\qquad
 t_w^2=1/(M^N x^{\otimes N}_{w_E}).
$$
On the restriction the frame bound is therefore at most $\exp(N(D_E+\eta))/a_N$. The restricted Schatten power sum cannot exceed the original one raised to $N$ by the ideal property. For a contraction fixing constants the normalized pairing tends to one, since the unit indicator of the restriction approaches the full unit indicator in norm. For $W_*$ choose positive handle overlaps. Projecting the sum onto the product optimal handle gives restricted pairing at least $a_N\exp(-N(L+\eta))$. Apply the same frame proof, take $N$th roots and send $\eta$ to zero.

## What this leaves open

The exterior can force high moments by itself. For instance $W=P_E/T^k$ on all words has
$\operatorname{tr}W^p\ge e^{-pD}(1+2\gamma^p+2\delta^p)^m$
for $p\ge1$. Indeed $W$ is $e^{-D}$ times the frame sum, and the Gram of the weighted frame has diagonal $b^{\otimes m}$, so scalar Jensen suffices. There is no automatic low moment upper bound. The [single-switch equations](../phase3_audit/G39.md) leave coordinated changes of the other letters free. A proof of strictness still needs a reason that a transport of low enough moment or small enough relative entropy exists, or a direct cost for avoiding one. A strict improvement alone would leave the exact capacity open.
