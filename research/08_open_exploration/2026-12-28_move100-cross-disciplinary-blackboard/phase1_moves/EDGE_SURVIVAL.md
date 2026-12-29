# Testing capacity by incident edges

[Horizon](HORIZON.md) · [One-step cover](DRIFT.md) · [CLUES](CLUES.md)

The horizon test asks for a stationary reversible flow and an entropy budget. Here we discard the flow entirely. A state has only a label and a set of allowed successors. The price is the probability that a random product of edges reaches one of them. This changes the assumption of a common underlying code in CLUES.

## Rule

At each pitch of the current word independently draw the ordinary noisy note using $W=K/s$, then choose either incident edge with equal probability. The chance of including a particular displaced pitch is
$$
 G(0)=1-t/2,\qquad G(\pm1)=1/2,\qquad G(\pm2)=t/4,\qquad
 G(\pm3)=0.
$$
These are exactly the jump weights in the sharp one-step cover in DRIFT. For a separated successor set the events of hitting distinct labels are disjoint, so sum $G^{\otimes n}$ over its labels.

Allow any finite nonempty directed graph labeled by length-$n$ words, including repeated labels and loops. From every state at each exact distance $1,\ldots,k$ along directed walks require the reachable label set to be separated. No constraint compares different distances. Write $p$ for the least one-step hit probability over states. Put $\eta=2/s$ and $a_n=A_n/T^n$. Then
$$
 \tfrac12 a_n \ \le\ \sup p/\eta^n\ \le\ T^{n/(2k)} a_n^{1/30}.
$$
Thus $\Theta=T$ iff at every fixed horizon there are systems along unbounded lengths with $p\ge\eta^n\exp(-o(n))$. A single fixed horizon with strictly smaller asymptotic root suffices for strictness. This substitutes ordinary edge counts with explicit weights for all entropy and transition constraints. The constant factor on the lower side disappears under length products at the root scale.

## Proof

Let $L=(2I+A(C_7))/4$. Then $G=\eta K L$ as convolution matrices. Write $B=K^2/s$. On each nonzero frequency of $K$ (including the constant when speaking of nonzero eigenvalues), $L$ has multiplier $(1+c)/2$ with $c=\cos(2\pi j/7)$ and
$$
 ((1+c)/2)^2\le(q+c)/(1+q),\qquad q=\cos(\pi/7).
$$
Indeed the cleared difference is $(1-c)((1+q)c+3q-1)$ and here $c\ge\cos(4\pi/7)>-1/2$. At the two remaining frequencies $K$ already vanishes. Fourier Cauchy–Schwarz on the full tensor power therefore gives for a unit vector on a code $C$
$$
 v^\top(G/\eta)^{\otimes n} v
 \le\sqrt{(v^\top K^{\otimes n}v)(v^\top B^{\otimes n}v)}
 \le (|C|/T^n)^{1/30}.
$$
The first form under the root is one by separation, the second is bounded by CLUES. Positive semidefiniteness gives the same $a_n^{1/30}$ operator bound between any two codes, even when they overlap, by Cauchy–Schwarz on the square root.

Fix a start state. At each successful step choose one successor deterministically for the hit label, independently of which box produced that hit. The probability of surviving $k$ fresh probes is at least $p^k$. Relax to all paths through the successive reachable label sets. Each label sequence has at most one chosen state sequence. The relaxed sum is a product of restricted $G^{\otimes n}$ matrices between codes, applied from a point mass to a final all-ones vector. Its bound is $(\eta^n a_n^{1/30})^k\sqrt{A_n}$, as required.

Conversely take a code of size $A_n$. The constant Fourier component of $(G/\eta)^{\otimes n}$ alone gives average row sum on the code at least $a_n$. Repeatedly delete a vertex of current row sum below $a_n/2$ in these normalized weights. Each deletion loses less than $a_n$ in total matrix mass, so some vertices remain. Allow all transitions within the remainder. This proves the lower estimate at every horizon.

## A sequence of packing tests

Let $S_k(n)$ be the maximal survival probability from a single word through $k$ predetermined codes in succession, each time applying the incident-edge rule and following the unique hit word. Exactly the same two estimates hold with $S_k(n)^{1/k}$ replacing $\sup p$. The upper proof already allows arbitrary codes and the lower proof uses the same code repeatedly. Thus strictness is equivalent to some fixed $k$ with $\limsup_n S_k(n)^{1/(nk)}<\eta$.

One and two probes can always succeed. From zero, use $\{-1,1\}$ followed by $\{0,\pm2\}$ in each position. Every possible incident edge at the corresponding step contains exactly one permitted pitch. This tests a privileged start, a weaker demand than uniformly high success from every state.

## Casey's sliding squares break scalar multiplication

For one pitch every maximal code is a translate of $024$. Two pitches cover at most six vertices by closed neighborhoods, and the gaps around any independent triple are $2,2,3$. Its restricted matrix has largest eigenvalue $L=g+\sqrt2 f$, with $g=1-t/2$ and $f=t/4$. As before positivity controls transitions between different codes by the same norm. Hence $S_k(1)\le\sqrt3 L^k$.

Take the lower left corners of the ten torus squares in Casey's diagram, including the wrapping squares:
$$
 00,\ 02,\ 14,\ 26,\ 21,\ 33,\ 45,\ 40,\ 52,\ 64.
$$
Among ordered pairs the sorted distance types with nonzero weight are $00,02,12,22$ with counts $10,10,32,2$. All others have a three, and no distinct pair conflicts. Thus the average row sum of the restricted matrix $R$ is
$$
 m=g^2+gf+1.6f+.2f^2>.8539>L^2,\qquad L^2<.8519 .
$$
Use $.5260475<t<.5260476$ and $\sqrt2<1.414214$ for these comparisons. The same packing repeated gives $S_k(2)\ge\mathbf1^\top R^k\mathbf1/10\ge m^k$ by spectral Jensen and a best starting corner. Since $(8539/8519)^{500}>3$, for all $k\ge500$ this strictly exceeds $S_k(1)^2$. This is a sufficient range for the comparison, with no claim of minimality. It concerns survival, not an improved code size. It isolates a concrete advantage of correlations even against changing scalar codes. The open question is whether such gains let the rate reach $\eta$ at every horizon.

## Improving the transfer exponent

Independent review suggested a fourth moment calculation for the intermediate wave in CLUES. It replaces $1/30$ above by $11/144$ and also improves the contraction factor in HORIZON from $14/15$ to $11/12$.

Use a real centered unit vector in uniform norm and apply the spectral square root of $W$. The two remaining rotating components at frequencies one and two have variances $A\le .802 x,\ B'\le .357 y$ where $x,y$ are the corresponding input variances and $x+y\le1$. Expanding the fourth moment of their sum $Y$ gives at most
$$
 1.5(A^2+(B')^2)+6AB'+2\sqrt{A(B')^3}\le .965.
$$
Indeed beyond pair cancellations the only zero-sum pattern modulo seven is $\pm(1,2,2,2)$ with common sign. Each conjugate pair of Fourier coefficients has magnitude $\sqrt{A/2}$ or $\sqrt{B'/2}$. For the final inequality use $2\sqrt{xy^3}\le xy+y^2$ and compare coefficients with $.965(x+y)^2$. Interpolate between second and fourth moments to get $(p-1)\|Y\|_p^2\le1$ at $p=11/5$ since $(6/5)^{11}(.802)^9(.965)<1$. The constant-plus-centered argument and tensorization of CLUES now give $d_Z\le11g$ in its tilted experiment and $d_Z\le (11/12)(d_X+2e)$ for arbitrary observations there. In particular the compressed $B$ bound has exponent $1/12$.

Finally the multipliers satisfy $L_j^{12}\le W_j^{11}$ where $K_j\ne0$. At zero both equal one. For the two nonconstant pairs one may check $.811746^{12}<.801936^{11}$ and $.388741^{12}<.356894^{11}$ using $c_1=2q^2-1,c_2=2c_1^2-1$ and the bounds on $q$ in drift.py. Replace Fourier Cauchy–Schwarz by Hölder with weights $1/12,11/12$ on $K,B$ respectively. This improves the exponent without deciding strictness. Applying the CLUES posterior directly to the spectral square root of $WL$ would need caution since its convolution coefficients need not be nonnegative.
