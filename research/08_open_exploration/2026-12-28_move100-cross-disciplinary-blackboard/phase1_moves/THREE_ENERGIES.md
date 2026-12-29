# Recovering the capacity from three pair measurements

[AMBIENT](AMBIENT.md) detects equality with theta. Its one-sided bound does not tell us whether the raw degree exponent recovers a smaller capacity. [ALIGNMENT](ALIGNMENT.md) shows why charging all marked clique pairs can swamp the actual signal. Instead keep just the prescribed pairs in the numerator and measure the excess on a second, smoother test **in the denominator**. The single-kernel obstruction B17 does not compare two Fourier energies of the same law. The uniform row construction avoids assuming that all good codes already have small excess.

## Formula

Use [G129](../G129.md#one-distance-type-and-a-minimum-degree) notation $P,Q,u,w,T,\gamma$, and put
$$
 S=(15P+Q)/16,\qquad C=I+A_1,
 \qquad \lambda=16\gamma/(15+\gamma)<.706.
$$
For any probability law $f$ on $\mathbb Z_7^n$ write $E_K=f^\top K^{\otimes n}f$. Thus $E_C$ is the probability two independent samples are confusable, including equality. For the [rounded ambient counts](AMBIENT.md#exact-reduction), write $J$ for $\omega$ times the probability of exactly that type (including no threes). Define
$$
 B_n(p)=\max_f\frac{J^{p+1}}{E_S^p E_C},\qquad
 F_n(p)=\max_f\frac{E_Q^{p+1}}{E_S^p E_C},\qquad p\ge0.
$$
There is no separation or support-size constraint on this maximization. The following statements apply whether or not the Lovász bound is tight.

* For every $n,p$,
$$
 B_n(p)\le F_n(p)\le (A_n/T^n)(1+2u\lambda^p)^n .
 \tag{1}
$$
* For **every** sequence $p_n\to\infty$ with $p_n\log(n+1)=o(n)$, for example $p_n=\lceil\log(n+1)\rceil$,
$$
 \boxed{\Theta(C_7)=T\lim_n B_n(p_n)^{1/n}
 =T\lim_n F_n(p_n)^{1/n}.}
 \tag{2}
$$
For the lower bound uniform laws on separated sets suffice.
* For fixed $p$ put $F(p)=\sup_n F_n(p)^{1/n}$. Then
$$
 \Theta(C_7)\le T F(p)\le\Theta(C_7)(1+2u\lambda^p),\qquad
 \Theta(C_7)=T\inf_{p\ge0}F(p).
 \tag{3}
$$
At $p=32$ the relative slack in (3) is below $.0000162$ and at 64 below $2.34\cdot10^{-10}$. These are estimates on the reduction, not numerical evaluations of $F(p)$. The supremum over lengths remains essential.

## Upper comparison

Entrywise nonnegativity gives $J\le E_Q$. Use the unitary Fourier basis. On the support of $Q$ the ratio of eigenvalues of $Q$ to $S$ is one on the constant and $\lambda$ on the two first harmonics. Form $H$ with eigenvalues $w,wu\lambda^p,wu\lambda^p$ there and zero elsewhere. Frequency by frequency the $Q$ eigenvalue is the geometric interpolation of the $S,H$ eigenvalues with weights $p/(p+1),1/(p+1)$. The same holds on tensors, taking $p=0$ separately. Hölder on the squared Fourier coefficients gives
$$
 E_Q^{p+1}\le E_S^p E_H.
$$
Every entry of $H$ has modulus at most $(1+2u\lambda^p)/T$. Finally $E_C\ge1/A_n$. Indeed move all mass of any two distinct confusable support points to one of them without increasing $E_C$. Their closed two-point submatrix is all ones, so this is minimization of an affine function on a segment. Iterate and apply Cauchy–Schwarz on the separated support. This proves (1). In particular a single arbitrary law yields a finite lower certificate for $A_n$ by (1), even though the mass moves need not preserve the other energies.

## Lower comparison with explicit losses

Fix a separated alphabet of length $d$ and size $b$ with $r=(\log b)/d\ge\log T-.019$. Products of the [checked 367 words](../checks/degree.py) ensure such alphabets exist. Take $m=\lfloor(n-1)/d\rfloor$, $h=n-1-md$. Use two copies of a translated tree with $m$ blocks, padding each with the same $h$ zeros. Within a tree independently translate the entire next alphabet at each node. Write $M=b^m$.

One can choose the tree so that for every query $x$ in the $md$ positions,
$$
 \sum_y S^{\otimes md}(x,y)\le K M T^{-md},
 \qquad K=7md(m+1)b ,
 \tag{4}
$$
where $y$ runs over the leaves and $m\ge1$. For clarity, normalize each one-site row by multiplying by $T e^{-r}$. All entries are at most one since $(15+a)/16<e^{-.019}$, and a fresh uniform block has mean product $1/b$. Expand the $l$th moment of the normalized sum over ordered leaf indices with repetitions. When inserting path number $v$, condition on all earlier paths' translations. For longest common prefix length $k$ with a previous path there are at most $vb^{m-k}$ choices, each with remaining expected weight at most $b^{-(m-k-1)_+}$ after ignoring through the split block. The first path has fresh mean $b^{-m}$. Summing out paths in reverse order gives moment at most $[l(m+1)b]^l$. Take $l=md$ and sum over the $7^{md}$ queries to get (4). Every global translate preserves this bound.

Prefix the two padded copies by 0 and 2 and translate the entire second suffix uniformly in $\mathbb Z_7^{n-1}$. Let $f$ be uniform on the union. Separation is automatic, so $E_C=1/(2M)$. The padding and prefix contribute at most one to each entry, hence $E_S\le K T^{-md}$. For some translation,
$$
 J\ge (t/2)T^{-(n-1)}\pi_n,
 \qquad \pi_n=\Pr_{(Q_{0,\cdot}/w)^{\otimes(n-1)}}(N_1=i,N_2=j-1).
$$
This is the expectation just from cross pairs. For the floors $\pi_n$ is of order $1/n$ by Stirling. Thus
$$
 B_n(p)\ge 2M\,(t\pi_n/2) T^{-(n-1)}
 \left(\frac{t\pi_n}{2KT^h}\right)^p .
$$
With $d$ fixed the loss in the logarithm beyond $n(r-\log T)$ is at most $O_d((1+p)\log(n+1))$. First pass to large $n$, then take the supremum over $d$ and the available alphabets. This proves (2) and the lower inequality of (3). Products of independent laws make $F_n(p)$ supermultiplicative. Thus the supremum defining $F(p)$ is also a limit. We require no product identity for rounded types.

## The remaining inequality

For a proposed upper value $L$, (3) is equivalent to the following criterion for $\Theta(C_7)\le L$. For every $\epsilon>0$ there exists a fixed finite $p$ such that, simultaneously over all laws and lengths,
$$
 E_Q^{p+1}\le ((L+\epsilon)/T)^n E_S^p E_C .
$$
Since $Q\preceq S\preceq P$ and $P\le C$ entrywise, the constant one is immediate. A strictly smaller base requires a uniform gain. For any chosen $p$, one finite law violating the proposed inequality rules out that particular exponent and base. This does not disprove a bound at a different exponent.

The upper argument uses the specified common Fourier support and the elementary collision bound. The lower argument also needs a positive guard entry, the product row cap and the specified type probabilities. There is no general strict inequality asserted on W32.3, Haemers' graph or the pentagon. For the pentagon with $Q=J_5/\sqrt5$, the ratio on nonconstant modes vanishes and the same full-energy comparison gives $F(p)=1$ by its theta-achieving alphabet, including when one starts with a keyed optimal alphabet.

## An equivalent test on three couplings with identical marginals

This gives a second way to attack (3). For a probability law $\pi$ on length-$n$ words set
$$
 g_K(\pi)=\max_{X,Y\sim\pi}\{H(Y\mid X)+\mathbb E\log K^{\otimes n}(X,Y)\}
$$
over couplings supported on positive entries. The two marginals are both $\pi$. The diagonal always works. Then
$$
 \log F(p)=\sup_{n,\pi}\frac{g_Q-g_C-p(g_S-g_Q)}n.
 \tag{4}
$$
In particular the remaining inequality tests **one common marginal**. Different maximizing couplings are allowed. There is no need to split the marginal between the denominator terms.

For one direction, normalize $f(x)f(y)Q^{\otimes n}(x,y)$ to a pair law and take its marginal $\pi$. By symmetry the two marginals coincide. For every $K$,
$$
 \log E_K\ge 2\mathbb E_\pi\log f + H(\pi)+g_K(\pi)
$$
by relative entropy to the corresponding normalized pair law. Equality holds at $Q$. Taking the linear combination proves the upper bound in (4).

Conversely first take rational $\pi$ and repeat the length-$n$ alphabet $l$ times with the empirical distribution prescribed by $\pi$. The uniform law on this type has $E_K$ equal to the common row sum $R_K$ on the type divided by the type size $M_l$. Conditional type counting gives $\log R_K=l g_K+o(l)$ simultaneously for the finitely many kernels along suitable multiples. Indeed each admissible joint table contributes a product of multinomials times its kernel weight. The number of tables is polynomial in $l$ for fixed $n$. For the lower bound approximate optimizers by rational tables with the exact prescribed margins and take common multiples. For real $\pi$, approximate the three optimizing tables together inside the rational polytope of triples with identical margins and the respective allowed supports. The attained values converge. Any limit of optimizers on the new margins is feasible for the original margins by compactness, so their optima converge too. This proves (4).

In particular $g_Q\le g_S\le g_C$ by applying the same argument to $E_Q\le E_S\le E_C$. Also $H(\pi)-g_C(\pi)\le n\log\Theta$ by greedy packing of the type, since the closed neighborhood size is $R_C$.

## Separation can be restored while keeping the same fixed exponent

Even for fixed $p$, $F(p)$ is unchanged if only uniform laws on separated sets are used in its definition. Simply merging confusable atoms in the original ratio would not justify this. The extra issue is the $S$ cost of the diagonal after selecting a smaller support.

It suffices by (3), (4) and the 367-word control to approximate margins with $g_Q-g_C-p(g_S-g_Q)>-.019n$. Thus $g_S\ge g_Q>g_C-.019n$. In the preceding type of size $M_l$ let $D=R_C$, $a=Q_{00}$ and $s_0=S_{00}$. The total $Q$ row weight from confusable entries is at most $Da^{nl}=o(R_Q)$, and $Ds_0^{nl}=o(R_S)$, since both diagonal entries are below $e^{-.019}$. Here and below the kernels on the repeated type act in length $nl$.

Sample each word independently with probability $1/(4D)$ and retain only sampled words having no other sampled confusable neighbor. Write $N$ for the retained order and $Z_K$ for the sum of ordered weights within it. Each nonconfusable pair survives with probability at least $1/(32D^2)$ by a union bound conditional on its two selections. Thus for large $l$
$$
 \mathbb E Z_Q\ge M_l R_Q/(64D^2),\qquad
 \mathbb E Z_S\le M_l R_S/(16D^2)+M_l s_0^{nl}/(4D),\qquad
 \mathbb E N\le M_l/(4D).
$$
Let $b_*$ be the best value of the full ratio on nonempty outcomes. Since the retained sets are separated, $Z_Q\le b_*^{1/(p+1)} Z_S^{p/(p+1)} N^{1/(p+1)}$ also on empty outcomes (use $Z_Q\le b_*N$ at zero exponent). Hölder after averaging shows
$$
 b_*\ge\frac{(\mathbb E Z_Q)^{p+1}}{(\mathbb E Z_S)^p\mathbb E N}
 \ge c_p\frac{R_Q^{p+1}}{R_S^p D}
$$
with $c_p>0$ independent of $l$. Taking $nl$-th roots proves the claim. It is an asymptotic restoration, not a finite-size rounding rule preserving all three energies.

The open task in (4) is to lower bound the sum of the two nonnegative differences $g_C-g_Q$ and $p(g_S-g_Q)$ per coordinate uniformly in the common word law. Strong dependencies are indispensable. For product marginals each $g_K$ adds by conditional entropy subadditivity and independent maximizing couplings.

### A failed tensorization

At $p\ge32$ applying the best one-letter bound successively would be false. In fact (1) gives $T F_1(p)\le3(1+.0000162)$, strictly below $367^{1/5}\le T F(p)$. Even partitions into blocks of size at most two fail. For $A_2\le10$, group words by their first letter. Each two consecutive groups together have at most three words since their second letters must be separated. Summing gives $2A_2\le21$. Hence the block ceiling per letter is at most $\sqrt{10}(1+.0000162)$, still too small. For clarity this last bound concerns product input laws in $F_n$. The type construction for (4) correlates repetitions, so the finite $A_2$ bound alone cannot be applied to those copies.
