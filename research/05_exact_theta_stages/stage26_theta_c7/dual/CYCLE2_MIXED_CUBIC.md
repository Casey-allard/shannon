# The mixed cubic on heptagon codes

Stage 26, Cycle 2, Option 2A. This work began at `148ebd4aa26525532e29b6c2f797df23f8fcdcbe` and was reconciled with Rev 6, `09bb3ac06cec76449d3bd240378c6509c1dc38ef`. Rev 6 independently closed the DC and saturated-spectrum tests proposed in the [Cycle 2 blackboard](../integration/CYCLE2_BLACKBOARD.md). The new example gives two nine-word codes with the same complete two-point function and different centered third moments. It also separates the total centered quartic coupling from [Rev 6, Theorem S26-C2-3](CYCLE2_REPORT.md). These results give no improved capacity bound.

## Exact stopping criterion

Write $N=7^n$, $M=|I|$, $f=\mathbf 1_I$, and $p=M/N$, where $I$ is a nonempty independent set of $C_7^{\boxtimes n}$. Put $a_1=1/(2\cos(\pi/7))$, $a_2=1/(2\cos(3\pi/7))$, and $z_i=1+2a_i$. Let $\mu_i$ assign $1/z_i$ to $0$ and $a_i/z_i$ to each of $\pm1$. Use ordinary summation for convolution and the unnormalized forward Fourier transform. Define

$$X=\mu_1^{\otimes n}*f,\qquad Y=\mu_2^{\otimes n}*f,\qquad C(I)=\sum_x X(x)Y(x)^2,\qquad D(I)=p\sum_x Y(x)^2.$$

Here $D$ is exactly the Fourier slice where the frequency of $X$ is zero. Its all-zero summand is $Np^3=M^3/N^2$. The other terms of $D$ are nonnegative by Parseval. The blackboard's physical floor is $F=M/(z_2^2z_1)^n$, obtained by summing on $I$. Since $z_1>2$ and $\cos(3\pi/7)=\sin(\pi/14)<\pi/14<1/4$, we have $z_2>5$. Consequently

$$\frac{Np^3}{F}=M^2\left(\frac{z_2^2z_1}{49}\right)^n>M^2\left(\frac{50}{49}\right)^n.$$

The comparison is strict in every positive dimension, including for a singleton. Thus $C\ge F$ alone cannot force a nonzero contribution from $C-D$. The positive product of two Fourier kernel values on odd carriers likewise gives no sign for the product of three indicator Fourier coefficients.

## The saturated pair witness

Take any Hermitian Fourier amplitude $\widehat h$ with $\widehat h(0)=M$ which vanishes on the nonzero support of $\widehat\mu_1^{\otimes n}$. Its inverse Fourier transform is real and satisfies $\mu_1^{\otimes n}*h=p$ identically. Hence $C(h)=D(h)$ for every such amplitude. In particular this applies to phase choices with $|\widehat h|^2=M\widehat u$ for a Lovász-saturating pair witness $u$ supported spectrally on zero and the zero set of $\widehat\mu_1^{\otimes n}$. This is a formal spectral lift. Positivity and binary realizability of $h$ add separate conditions.

For the canonical tensor example, $\widehat u_1(0)=\vartheta$, $\widehat u_1(\pm3)=(7-\vartheta)/2$, and the other entries vanish, where $\vartheta=7/z_1$. The normalization gives $u_1(0)=1$. Fourier inversion gives $u_1(\pm1)=0$ since $\vartheta=(7-\vartheta)\cos(\pi/7)$. For $u=u_1^{\otimes n}$ and $M=\vartheta^n$ the phase-independent value is

$$\frac{C(h)}{Np^3}=\left[1+(7/\vartheta-1)\widehat\mu_2(3)^2\right]^n,\qquad \widehat\mu_2(3)=\frac{1+2a_2\cos(6\pi/7)}{z_2}.$$

The bracket is approximately $1.34183038$. The same identity $C=D$ holds for the more general exact active-cone support in the [W21.3 pair construction](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen13/wild/gen13_phase_d.md). The bracket above is specific to the canonical tensor example.

For actual indicators a quantitative variant follows from Cauchy–Schwarz. The eigenvalues of convolution by $\mu_1^{\otimes n}$ lie in $[0,1]$. Independence gives $\sum fX=M/z_1^n$. Thus $\sum(X-p)^2\le M/z_1^n-Np^2$. With $K_Y=N\sum Y^4/(\sum Y^2)^2$ one obtains

$$\left|\frac C D-1\right|\le\sqrt{K_Y\left(\frac{\vartheta^n}{M}-1\right)}.$$

The [Rev 6 active-cone normalization](probe_c2_opt2_u2_centered.py) sets $D_{\rm act}=M^{-2}\sum_{\xi\in\mathcal A_n\setminus\{0\}}\widehat\mu_1^{\otimes n}(\xi)|\widehat f(\xi)|^2$. Restoring the zero frequency and applying Parseval gives $1+D_{\rm act}=N\sum fX/M^2=\vartheta^n/M$. The four archived defect outputs agree with this expression after rounding. Therefore $M^{1/n}\to\vartheta$ is equivalent to $\log(1+D_{\rm act})=o(n)$. It need not make $D_{\rm act}$ small. Given any hypothetical theta-rate family of sizes $M_n$, keeping $\lfloor e^{-\sqrt n}M_n\rfloor$ words would preserve its rate while forcing $D_{\rm act}\ge e^{\sqrt n}-1$. This conditional construction says nothing about the existence of a theta-rate family. A proof using $D_{\rm act}\to0$ needs an extraction theorem yielding that stronger limit, or a distinct argument covering the full subexponential-defect regime.

## An exact homometric pair

For $x\in\mathbb F_7^n$, let $N_j(x)$ count codewords in $x+\{0,\pm1\}^n$ at Hamming distance $j$ and put $G_x(t)=\sum_{j=0}^n N_j(x)t^j$. Then

$$ (z_2^2z_1)^n C(I)=\sum_x G_x(a_1)G_x(a_2)^2. $$

This is a third moment of the local profiles used in the [W6.1–W6.2 Kraft and pair-correlation laws](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen2/wild/gen2_proposal.md). Expanding in ordered codeword triples, every term with a repeated codeword index depends, after summing over translations, only on the code size and the ordered pair-difference multiset. The following example separates the all-distinct part.

In $\mathbb F_7^3$ take

$$P=\{(0,0,0),(3,0,6),(0,5,1)\},\qquad Q=\{(0,0,0),(5,0,5),(3,1,3)\},\qquad I_\pm=P\pm Q.$$

Each construction gives nine distinct words. Every pair within either construction has a coordinate difference outside $\{0,1,6\}$. The checker tests these 72 unordered pairs. The ordered difference multisets are equal because each is the convolution of the ordered difference multisets of $P$ and $Q$, and the latter is symmetric under negation. Thus all Fourier squared magnitudes agree.

For indeterminates $s,t$, set $H_I(s,t)=\sum_x G_x(s)G_x(t)^2$. Counting the $343$ centers gives the integer identity

$$H_{I_+}(s,t)-H_{I_-}(s,t)=2st^5+2s^2t^4+2s^3t^3.$$

At $(s,t)=(a_1,a_2)$ the difference is strictly positive. This verifies that even complete pair data on genuine independent indicators do not determine the mixed cubic in general. It also identifies which part of the cubic survives removing all repeated-index terms.

For any nonempty independent code $B$ in another power, $C(I\times B)=C(I)C(B)$ by kernel factorization. Cartesian product also multiplies ordered pair-difference counts coordinatewise. Therefore $I_+\times B^k$ and $I_-\times B^k$ remain homometric with different cubics, and both rates converge to the rate of $B$. Taking codes $B$ approaching capacity gives pairs arbitrarily close in rate to capacity. This preserves a strict difference without furnishing a rate-uniform lower bound on its size.

## Separating the centered quartic in Rev 6

Use $U=Y/p$ and $\kappa_3=\mathbb E[(U-1)^3]$ in the notation of this note. Homometry fixes $\mathbb E[U^2]$ and the additive energy $\sum_d R(d)^2$, with $R(d)=|I\cap(I-d)|$. The difference of the centered third moments therefore equals the difference of the raw third moments. Taking $s=t=a_2$ in the integer identity yields

$$\Delta\kappa_3=\kappa_3(I_+)-\kappa_3(I_-)=\frac{6a_2^6}{7^3p^3z_2^9}>0,\qquad p=9/343.$$

Writing $T=T_{\mathcal A^*}^{(3)}+T_{\mathcal Z}^{(3)}$ as in S26-C2-3, pinning on $I$ gives $T=(1/(p z_2^n)-1)^3-\kappa_3$. Consequently $\Delta T=-\Delta\kappa_3$. On replacing each $I_\pm$ by $I_\pm\times B^k$, the normalized field factors, so $\Delta\kappa_3$ is multiplied by $\mathbb E[U_B^3]^k$. In particular this difference grows exponentially in $k$ when the common factor has nonconstant $U_B$, by strict Jensen.

The two nine-word codes also separate the individual zero-cone term. Let $P_\mathcal A$ project onto all frequencies in $\{0,\pm1,\pm2\}^3$, including zero. Summation at all centers gives the certified enclosure

$$-1.16 < T_{\mathcal Z}^{(3)}(I_+)-T_{\mathcal Z}^{(3)}(I_-) < -1.14,\qquad T_{\mathcal Z}^{(3)}(I)=\mathbb E\left[\frac{f-P_\mathcal A f}{p}(U-1)^3\right].$$

The checker uses the tensor product of the one-coordinate projector with kernel $[1+2\cos(2\pi t/7)+2\cos(4\pi t/7)]/7$. All arithmetic before the final enclosure takes place in $\mathbb Q(h)$, $h=2\cos(2\pi/7)$, with $h^3=1+2h-h^2$ and $a_2=1+h$. The checker isolates the unique positive root at $1.24697960<h<1.24697961$ by integer sign tests. This exhibits variation in the target observable at fixed complete pair data. The rates of the nine-word codes do not fall in a near-Lovász regime.

## A sign test for Cycle 3 Option B

The stronger reading that $\kappa_3\ge0$ for every nonlinear heptagon code is false. The independent $I=\{0,3\}$ in dimension one has two disjoint closed neighborhoods. The normalized field $U$ takes values $7/(2z_2)$ twice, $7a_2/(2z_2)$ four times, and zero once. Hence

$$\kappa_3=\frac{2(7-2z_2)^3+4(7a_2-2z_2)^3-(2z_2)^3}{7(2z_2)^3},\qquad -0.111<\kappa_3<-0.110.$$

There is a short algebraic sign proof. Writing $a=a_2>2$, the identity $a^3-2a^2-a+1=0$ gives $\mathbb E U^3=49(1+2a^3)/(4z_2^3)=7/4$. Also $\mathbb E U^2=7(1+2a^2)/(2z_2^2)>5/4$ since $8a^2-20a+9=1+(a-2)(8a-4)>0$. Therefore $\kappa_3=\mathbb E U^3-3\mathbb E U^2+2<0$. The finer enclosure follows from exact root isolation. This code is nonlinear even up to translation because its cardinality is two. The Fourier-kernel triple products have the sign required by Rev 6. The indicator phases supply the negative centered moment. The counterexample tests a universal sign claim. A near-capacity claim restricted by explicit density and energy hypotheses requires its own test. Moreover, proving $\kappa_3\ge 0$ in such a regime would strengthen the *floor* for the magnitude of the negative total coupling. A capacity contradiction still needs control of both projected terms in the opposite direction.

For a genuine strict-record maximizer the sign test gives a different outcome through dimension two. An exact dynamic program enumerates all 29 independent row masks of the labeled heptagon, imposes compatibility between consecutive rows including the last and first, and enumerates all 980 ten-word independent codes in the square. No compatible cycle of masks has greater weight. Independent dihedral symmetries in the two coordinates and coordinate interchange partition the codes into three orbits. Their centered moments have the following strict rational enclosures.

| Orbit size | Lower endpoint | Upper endpoint |
|---:|---:|---:|
| 392 | 0.05752 | 0.05753 |
| 196 | 0.07995 | 0.07996 |
| 392 | 0.20464 | 0.20465 |

The one-dimensional three-word maximizers form one orbit with $0.13270<\kappa_3<0.13271$, since their cyclic gaps must be $2,2,3$. The bundled 33-word three-dimensional certificate gives $0.11418<\kappa_3<0.11419$. Only this individual three-dimensional code was tested. The smaller negative example above is not maximal. Every maximal independent code dominates its graph and therefore has $U(x)>0$ at every vertex. Strict positivity of $U$ alone has no general implication for the sign of its centered skew. Run the [square enumeration and interval checker](verify_record_square_skew.py) with standard Python from the repository root.

## Calibrations

The inputs are the dimension 2, 3, 4 and 5 word lists in the [external certificate bundle](../../../../external/c7_proof_bundle/certificates/). The table divides $C$ and $D$ by $Np^3$. The quartic is $\sum_x X^2Y^2/(Np^4)$. The Bernoulli column is an expectation at density $p_*=(\vartheta/7)^n$, normalized by $Np_*^3$.

| Dimension | Words | Cubic | Diagonal | Quartic | Bernoulli cubic | Tensor theta cubic |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 10 | 1.425034 | 1.384724 | 1.510091 | 2.184827 | 1.800509 |
| 3 | 33 | 1.417527 | 1.369111 | 1.510995 | 1.946013 | 2.415977 |
| 4 | 108 | 1.399324 | 1.367044 | 1.468345 | 1.693330 | 3.241832 |
| 5 | 367 | 1.269343 | 1.259783 | 1.291668 | 1.496822 | 4.349988 |

For independent Bernoulli variables of parameter $r$ at the $N$ vertices, set $u=\mu_2^{\otimes n}$ and $v=\mu_1^{\otimes n}$. Summing triples with zero, one or two coincidences gives

$$\frac{\mathbb E[C]}{Nr^3}=1+\frac{1-r}{r}\left(\sum u^2+2\sum uv\right)+\frac{(1-r)(1-2r)}{r^2}\sum u^2v.$$

The code evaluates the three sums as powers of their one-coordinate values. For the pentagon controls $B=\{(i,2i):i\in\mathbb F_5\}$ and $B^2$, the normalized cubic, diagonal and quartic are all exactly one. Both convolutions are constant on these codes by Fourier support. The pentagon's second conjugate has $a_2=-1/(2\cos(2\pi/5))$ and a negative central kernel weight after normalization. The heptagon argument using spatial nonnegativity has its stated scope $q=7$.

## Handoff

### A padding obstruction and a strict-record selection

Finite initial independence numbers and supermultiplicativity alone cannot give bounded defect even along maximizing record dimensions. To see the logical limitation, fix any finite valid initial segment $a_k=\alpha(C_7^{\boxtimes k})$, $1\le k\le m$, and write $\theta=\vartheta(C_7)$. All these entries are strictly below $\theta^k$ by finite-power unattainability. For $k>m$ take generator weights $a_k=\lfloor\theta^k e^{-\sqrt k}\rfloor$. At length $n$, let $b_n$ be the maximum product of generator weights over the compositions of $n$. Supermultiplicativity of the original segment gives $b_n=a_n$ through $m$, and concatenation makes the entire sequence supermultiplicative. There is a constant $c>0$ with $a_k\le\theta^k e^{-c\sqrt k}$ for every $k$. Since the square roots of the parts sum to at least $\sqrt n$, we have $b_n\le\theta^n e^{-c\sqrt n}$. Yet $b_n\ge a_n$ yields $b_n^{1/n}\to\theta$. Even its record dimensions have diverging mass deficit. This abstract sequence locates the additional graph-specific input needed by a finite-to-asymptotic extraction argument.

Set $W=(U-1)^3$, $\phi=\widehat\mu_1^{\otimes n}$ and $L(W)=\sum_{\xi\in\mathcal A^*}|\widehat W(\xi)/N|^2/\phi(\xi)$. Weighted Cauchy–Schwarz gives $|T_{\mathcal A^*}^{(3)}|^2\le D_{\rm act}L(W)$. The proposed exponential bound on $L(W)$ fails as a uniform test on all near-rate families if such a low-energy family exists.

For any code $I$ append $k\ge1$ coordinates fixed at zero. The normalized field becomes $U'(x,b)=U(x)\prod_i t(b_i)$, with $t=7\mu_2$. Write $m_j=\mathbb E U^j$, $c=\cos(2\pi/7)>0$, and $b_j=(t(0)^j+2c\,t(1)^j)/7$. At the active frequency $(0^n,1^k)$,

$$\widehat W'(0^n,1^k)/7^{n+k}=m_3 b_3^k-3m_2 b_2^k+3b_1^k\ \ge\ \tfrac34 b_1^k.$$

Indeed $m_3\ge m_2^2$ by Cauchy and $\mathbb E U=1$. Also $b_1b_3\ge b_2^2$ by Cauchy on the positive weights $1/7,2c/7$. Completing the square gives the displayed inequality. Consequently $L(W')\ge(9/16)[b_1^2/\widehat\mu_1(1)]^k$. Fixed $k$ gives a positive dimension-independent floor. Choosing $k=o(n)$ above any prescribed sublinear support threshold gives a floor $\exp(-o(n))$ while preserving the limiting rate.

Padding preserves $M$ and the ordered difference multiplicities, so $E(I')/M^3=E(I)/M^3$. For the [archived low-energy branch](../../../04_specialized_attacks/stage25_theta_c7/dual/CYCLE5_REPORT.md), the exponent $-\log_7(E/M^3)/n$ is multiplied by $n/(n+k)$. An asymptotically strict margin survives sublinear padding. A sharp boundary with no margin requires separate treatment.

A permitted selection removes this obstruction for the capacity problem. Put $r_n=\alpha(C_7^{\boxtimes n})^{1/n}$. Under the hypothesis $\Theta(C_7)=\vartheta$, infinitely many $n$ are strict records, with $r_n\to\vartheta$. Indeed $\vartheta^n$ cannot be integral because it has a distinct positive conjugate $(7/z_2)^n$. A finite set of attained rates then has maximum strictly below the supremum. Let $I$ be a maximizer in a strict-record dimension. For any $b$ coordinates and any clique $K$ in their strong product, complementary projection of the words over $K$ is injective and independent. Thus

$$\Pr_I[X_B\in K]\le\frac{\alpha(C_7^{\boxtimes(n-b)})}{|I|}\le r_n^{-b}.$$

This uses the earlier [adjacent-prefix projection principle](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen6/wild/gen6_proposal.md) and the [archived clique-fiber constraints](../../../04_specialized_attacks/stage25_theta_c7/integration/CYCLE8_BLACKBOARD.md). The strict-record normalization additionally excludes every Cartesian factorization across a nontrivial coordinate split, since both factor rates would be strictly less than $r_n$. For a single-coordinate marginal $p_j$, $p_j+p_{j+1}\le1/r_n$. Covering the other six symbols by three adjacent pairs gives $p_j\ge1-3/r_n$. Fourier transforming the nonnegative deficits $1/r_n-p_j-p_{j+1}$, whose sum is $7/r_n-2$, gives

$$|\widehat p(s)|\le (7/r_n-2)/|1+e^{2\pi i s/7}|\qquad(s\ne0).$$

These bounds apply to maximizing codes in the selected dimensions. They exclude padding and constrain the Fourier coefficient of the *indicator* in the projected low modes. They neither control $W$ nor imply exponentially decaying $L(W)$ for maximizers. A revised test should bound the signed low-support pairing directly using these marginals, control the complementary frequencies uniformly, and account for record maximizers in both energy regimes.

Averaging the marginal $p_B$ over translations of the binary clique $\{0,1\}^B$ gives the probability vector $q_B=p_B*\mathrm{Unif}(\{0,1\}^B)$ with maximum at most $\alpha_{n-b}/(2^b M)$, where $\alpha_j=\alpha(C_7^{\boxtimes j})$ and $\alpha_0=1$. Parseval and $\sum q_B^2\le \max q_B$ give

$$\sum_{k\ne0}|\widehat p_B(k)|^2\prod_{j\in B}\cos^2(\pi k_j/7)
\le 7^b\alpha_{n-b}/(2^b M)-1\le (7/(2r_n))^b-1.$$

The first inequality applies to any independent code. The second uses the strict record. For $b=n$ the first bound is exact, since every translated binary cube contains zero or one word. In the bundled 33-word code, the left side for $b=1,2$ is at most $0.005969,0.040519$ across all choices of $B$, respectively. The sharper finite right sides are $70/66-1$ and $147/132-1$.

There is a corresponding signed-pairing estimate independent of the global defect. For $j=|\operatorname{supp}\xi|\le b$, let $v_{n,b}(j)=\binom{n-j}{b-j}/\binom nb$, the probability that a uniform $b$-coordinate subset contains the support, and put $c(\xi)=\prod_i\cos^2(\pi\xi_i/7)$. Averaging the marginal inequality gives an upper bound $H_b=7^b\alpha_{n-b}/(2^bM)-1$ on $\sum_{1\le j\le b} v_{n,b}(j)c(\xi)|\widehat f(\xi)/M|^2$, where the sum runs over those frequencies. Hence

$$\left|\sum_{\substack{\xi\in\mathcal A^*\\|\operatorname{supp}\xi|\le b}}
\frac{\overline{\widehat f(\xi)}}M\frac{\widehat W(\xi)}N\right|^2
\le H_b\sum_{\substack{\xi\in\mathcal A^*\\|\operatorname{supp}\xi|\le b}}
\frac{|\widehat W(\xi)/N|^2}{v_{n,b}(|\operatorname{supp}\xi|)\,c(\xi)}.$$

For fixed $b$, $H_b$ is bounded along the record subsequence. The reciprocal inclusion probabilities may grow with $n$. Controlling this dual sum, or obtaining a sharper estimate retaining signs, remains an open step.

Rev 6 leaves open a uniform bound on $T_{\mathcal Z}^{(3)}$ in the low-additive-energy regime, together with control of $T_{\mathcal A^*}^{(3)}$. The exact fixed-energy pair above tests any proposed bound derived from the power spectrum. For a finite follow-up, construct globally consistent nonnegative symmetric three- and four-point counts extending the W21.3 interior pair and couple them to local cubic moments. Three points determine $\kappa_3$ and the sum $T$ through pinning. The split between $T_{\mathcal A^*}^{(3)}$ and $T_{\mathcal Z}^{(3)}$ generally requires four. Prior [Gen 10 rooted three-point blocks](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/gen10_proposal.md) allow zero distinct triples in certain PSD sectors. Impose the full marginal $\sum_v T_3(u,v)=M R(u)$ for $T_3(u,v)=\sum_x f(x)f(x+u)f(x+v)$ and the analogous marginal linking four-point counts to $T_3$. The homometric pair provides two exact unit tests with opposite orderings of the total coupling. A strict finite obstruction would still require a separate argument uniform in block length.

Run the [checker](verify_cycle2_mixed_cubic.py) from the repository root with `python3 research/05_exact_theta_stages/stage26_theta_c7/dual/verify_cycle2_mixed_cubic.py`. The homometric polynomial and independence checks use integer arithmetic. The calibration table uses floating point.
