# Selecting codes at the asymptotic rate

The nonlinear upper-bound program can select some features of a hypothetical near-Lovász sequence before attempting a converse. Two such features are exact uniform composition and a nonnegative centered third moment. Neither supplies the missing bound on the signed quartic terms. The operations below may change the maximizing status at the new block length. [Strict-record alternative and normalization](CYCLE2_MIXED_CUBIC.md)

## Exact uniform composition

Let $I\subseteq\mathbb F_7^n$ be independent in $C_7^{\boxtimes n}$. Partition the coordinates into $m=n/b$ blocks of size $b$, with alphabet $V=\mathbb F_7^b$ and $q=7^b$. Each word has a type, the vector of counts of the $q$ symbols across the $m$ blocks. The largest type class $J$ inside $I$ has at least $|I|/(m+1)^q$ words. For each $v\in V$, translate every block of $J$ by $v$ and form the Cartesian product $D$ of the resulting $q$ codes. The translations preserve seven-cycle confusability in every physical coordinate. Hence $D$ is independent, has length $qn$ and contains $|J|^q$ words. Each of its words contains each block symbol exactly $m$ times. Its log rate is $(\log|J|)/n$, within $q\log(m+1)/n$ of the original.

Write $E(I)$ for the number of ordered quadruples in $I$ with equal pair sums. Since $E(J)\le E(I)$, passing to $J$ multiplies the normalized energy $E(I)/|I|^3$ by at most $(m+1)^{3q}$. Normalized energy is invariant under translation and multiplies across products. Thus a strict asymptotic low-energy margin survives if $q\log(m+1)=o(n)$, in particular for fixed $b$. Padding a bounded number of fixed coordinates allows fixed $b$ at arbitrary initial lengths.

If $f=\mathbf1_D$, uniform block composition gives, for every frequency $k$ and every $0\ne a\in V$,

$$\sum_{j=1}^{qm}\widehat f(k+e_j a)=0,$$

where $e_j a$ places $a$ in block $j$. Indeed, at each point of $D$, the sum of the $qm$ block characters equals $m\sum_{v\in V}\exp(-2\pi i\langle a,v\rangle/7)=0$. Multiplication by $f$ and Fourier transformation give the equation at every $k$. Conversely these equations are the transforms of the pointwise type conditions. A fixed coordinate in the input remains fixed in each of the translated factors, even though the shifted Fourier coefficients cancel exactly. Moving terms between active and inactive frequencies needs a separate estimate. Earlier campaigns examined fixed types in other relaxations and random-coset constructions. [Gen 18 fixed-type test](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen18/wild/gen18_wild_report.md) · [Stage 18 construction barrier](../../../02_discovery_stages/stage18/round1/asymptotic_r1.md)

## Tensor powers and the sign test

The cubic desk gave a concrete test of the linear phase identities. To a uniform-composition code, append the seven fixed coordinates $(0,1,2,3,4,5,6)$. Every letter count increases by one. At the frequency $e_j$ of each appended coordinate the normalized indicator coefficient is its unit translation phase. The normalized coefficient of $W=(U-1)^3$ has the same phase times a real number at least $3\widehat\mu_2(1)/4$, by the one-coordinate padding inequality. The translation phases cancel in the product of the two Fourier coefficients that enters the signed pairing. These seven designated terms therefore add to at least $21\widehat\mu_2(1)/4$, even though the raw indicator phases sum to zero. The other frequencies can contribute either sign. [Padding estimate](CYCLE2_MIXED_CUBIC.md)

Use $U=(\mu_2^{\otimes n}*\mathbf1_I)/p$ with $p=|I|/7^n$ and write $m_j=\mathbb E[U^j]$ under the uniform ambient measure. Here $U\ge0$ and $m_1=1$. In the $t$-fold Cartesian power the field is the product of $t$ independent copies. Its centered third moment is

$$\kappa_3(U_t)=m_3^t-3m_2^t+2\ \ge\ (m_2^t-1)(m_2^t-2).$$

Cauchy–Schwarz gives $m_2^2\le m_1m_3=m_3$. If $m_2=1$, the field is constant and the skew is zero. Otherwise a sufficiently large finite $t$ gives positive skew. Cartesian powers preserve root rate, the normalized additive-energy exponent, and previously imposed uniform composition. Taking a separate $t$ at each length therefore gives a near-rate sequence with these properties whenever the original low-energy sequence exists. This argument selects codes of positive or zero skew. Proving the same sign for every strict-record maximizer is a different question.

Let $P_{\mathcal A}$ denote projection onto the full active Fourier cone, including zero, and let $d_j=\mathbb E[(P_{\mathcal A}f/p)U^j]$ here with $f=\mathbf1_I$. On $I$, the field equals $u_*=(p z_2^n)^{-1}$ by independence. The projected expectation and the unprojected pinned expectation both factor in a Cartesian power. Consequently, for $A_t=d_3^t-3d_2^t+3d_1^t-1$,

$$T_{\mathcal A^*}^{(3)}(I^t)=A_t-\kappa_3(U_t),\qquad T_{\mathcal Z}^{(3)}(I^t)=(u_*^t-1)^3-A_t.$$

For a base of root rate greater than $7/z_2$ and a nonconstant field, their sum tends to minus infinity as $t$ tends to infinity. A sign conclusion on an available near-rate sequence can coexist with arbitrarily large negative total coupling on a further power of that sequence. A strict-gap proof still needs a signed estimate on a suitably selected family, or an estimate at the exponential scale with all product factors accounted for. [Predecessor’s quartic inequality](CYCLE2_REPORT.md)
