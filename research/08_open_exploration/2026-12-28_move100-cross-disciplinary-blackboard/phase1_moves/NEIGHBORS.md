# A necessary density of adjacent pitches

[Observation law](CLUES.md) · [G102](../G102.md) · [Earlier mixed pairs](REDRAW.md)

The balance in CLUES permits zero adjacent pitches. An expectation bound alone could hide a large exceptional tail. Here the exterior observations change as we suppress adjacent pairs, and the argument uses genuine nonnegative conditional distributions at every stage. B63's rare conditioning issue is addressed by controlling the whole change in normalization.

Write $A$ for ordinary cycle adjacency, $q=\cos(\pi/7)$, $u=1/(2q)$, $s=1+2u$, $K=I+uA$, $B=K^2/s$, $l=B(1)=2u/s$. Take any nonnegative Euclidean unit vector $v$ supported on a separated code of length $n$. Put
$$
 D_t=B-tA,\qquad K_t=K-tA,\qquad
 g(t)=-\log(v^t D_t^{\otimes n} v),\qquad 0\le t\le l .
$$

**Theorem.** Uniformly in length and amplitudes, with $a=2(1-u)/s$,
$$
 g(t)/n\ge at-O(t^{3/2}) .
$$
At every fixed $t>0$ in the interval there is a uniform exponential contraction, by monotonicity. If $g(0)=o(n)$, the probability under CLUES of $N_1/n\le al-\epsilon$ is exponentially small for each fixed $\epsilon>0$. Here $al=0.22191703\ldots$. Combined with (3) there, the upper tail of $N_2/n$ above $\tau-\lambda al=0.19150034\ldots$ by any fixed amount is also exponentially small. The earlier lower tail below $(\tau-\lambda)/(1-\lambda)=0.05209\ldots$ remains valid. All are statements about the specified pair law.

## Controlling the observation while it changes

The matrix $D_t$ is a sum of outer products of nonnegative columns. This holds at zero by $B=K^2/s$ and at the other end by
$$
 D_l=s^{-1}\left(I+u^2\sum_j(e_j+e_{j+2})(e_j+e_{j+2})^t\right).
$$
Interpolate. Thus an observation may be a ternary window, a singleton or two notes at distance two. The same word amplitudes must work for all these mixtures. Also $K_t-D_t=K-B=:J$ is positive semidefinite with strictly positive multipliers precisely at $\pm1,\pm2$. Indeed the eigenvalues are $sw(1-w)$ for $w$ a multiplier of $K/s$. Since $v^t K_t^{\otimes n}v=1$ by separation, $g(t)\ge0$.

Write $R=e^{-g(t)}$. For a matrix $H$, let $L_i(H)$ denote the quadratic form with $H$ at site $i$ and $D_t$ elsewhere, divided by $R$. We have
$$
 \sum_i L_i(J)\le C g(t)
$$
for an absolute constant. In the unitary Fourier basis weight each frequency by the squared amplitude of $v$ times the product of the $D_t$ multipliers divided by $R$. Under that probability law $L_i(J)$ is the expectation of $r_i$, the corresponding multiplier ratio $J/D_t$ at $i$. At a zero denominator the numerator also vanishes, so set the ratio to zero. Ratios are uniformly bounded by a finite $c$ because both endpoints have strictly positive multipliers on modes one and two. The expectation of $\prod_i(1+r_i)$ is $1/R$. Apply Jensen to the logarithm and use $r\le(1+c)\log(1+r)$.

Factor the exterior product into nonnegative columns. Contracting each column against $v$ leaves a nonnegative vector on site $i$. Normalize each nonzero one to a probability $\mu$. Then $L_i(H)$ is an average of $\mu^t H\mu/\mu^t D_t\mu$, weighted by the squared normalization times $\mu^tD_t\mu/R$. This representation works for $J$ and $A$ simultaneously.

Let $h^2=|\widehat\mu(1)|^2+|\widehat\mu(2)|^2$ with unnormalized probability transforms. The preceding estimate implies the sum over sites of the averages of $h^2$ is $O(g(t))$, since $\mu^tD_t\mu\le1$. Among the seven phases of the third harmonic there is one within $\pi/7$ of opposition. Nonnegativity at that pitch yields
$$
 2q|\widehat\mu(3)|\le1+2\sqrt2 h.
$$
Thus
$$
 \mu^t A\mu\ge(2/7)(1-2q u^2-O(h)),\qquad
 \mu^t D_t\mu\le\mu^t B\mu=(s/7)(1+O(h^2)).
$$
Use $2qu^2=u$. Differentiation, the common conditional laws and Cauchy–Schwarz give
$$
 g'(t)=\sum_i L_i(A)\ge an-C'\sqrt{ng(t)} .
$$
The function is nondecreasing by entrywise positivity. Integrate using $g(x)\le g(t)$ for $0\le x\le t$. Either $g(t)/n\ge at$ already or substitution gives the theorem. Finally
$$
 \mathbb E(1-t/l)^{N_1}=\exp(g(0)-g(t)).
$$
Apply Markov with fixed sufficiently small $t>0$. The linear coefficient in the log upper bound divided by $n$ is $-\epsilon/l$.

The derivative proof and the exponent were independently reviewed. The constants use the seven-cycle Fourier zeros. In particular the step controlling both lower modes does not apply to a pentagon or its keyed powers. W32.3 and the Haemers graph lack this specific channel calculation. At $t=0$ the estimate is zero. For $t>0$ the constant-mode lower bound on the uniform-amplitude quadratic form is $(M/T^n)(1-2t/s)^n$, whose first-order loss $2/s$ exceeds $a$. Thus this contraction alone does not improve the capacity bound.

## When the boundary also minimizes the cost of binary clues

For the original observation experiment with $g(0)=o(n)$, write $\mu$ for the missing-note prior in CLUES. In the limit for a uniform site and its random exterior, $\mu$ is supported, as a random probability vector, on
$$
 \mathcal P=\{\mu:\widehat\mu(1)=\widehat\mu(2)=0\}.
$$
More precisely every subsequential weak limit has this property by (2) there. In Fourier coordinate $\widehat\mu(3)$ the seven nonnegativity inequalities cut out a regular heptagon. Its vertices are the rotations of
$$
 \mu_*(j)=(1+2u\cos(6\pi j/7))/7 .
$$
At $t=0$ the site average formula gives $\mathbb E N_1/n=l\,g'(0)/n$. Thus approaching $al$ **in mean** is equivalent to concentration of the missing-note priors near the vertex set. Indeed on $\mathcal P$ the local ratio is $2(1-2q|\widehat\mu(3)|^2)/s$ and equals its minimum only there.

Here is a second characterization. Given the full center $Z=z$, record a binary sign at each coordinate. Force the sign to point to $X_i$ when it is an endpoint of the window. For a center letter draw it independently with the marginal proportions of the two endpoints at that site given $z$ (fair when both vanish). The signs and $z$ determine $X$, because each resulting product of edges is a clique. Write $S$ for these signs and
$$
 h(x,y)=(x+y)\log(x+y)-x\log x-y\log y
$$
with zero terms set to zero. If $p_i^-,p_i^+$ are the posterior endpoint masses, the conditional total correlation satisfies
$$
 \sum_i H(S_i\mid Z)-H(S\mid Z)
 =\sum_i\mathbb E h(p_i^-,p_i^+)-H(X\mid Z).
$$
Subtract the entropy spent on the independent bits at center letters to obtain this identity.

For any limiting prior $\mu\in\mathcal P$ the missing output is uniform because $W\mu$ is constant. Averaging the first term per site gives the functional
$$
 J_*(\mu)=\frac{u}{s}\sum_j h(\mu(j-1),\mu(j+1)).
$$
This limit follows by continuity of the finite conditional average, taking zero contribution at a zero-mass output. Its **minimum is exactly** $c=(2u/s)\log(1/u)$, the limit of $H(X\mid Z)/n$ proved in CLUES. To see this write $\mu_*=(P,0,Q,R,R,Q,0)$. Direct substitution using $u^3-2u^2-u+1=0$ gives
$$
 P/(P+Q)=u,\qquad R/(Q+R)=u^2,\qquad (1-u)(1-u^2)=u^2 .
$$
Hence $h(P,Q)+h(Q,R)=-(P+2Q+2R)\log u=-\log u$. All vertices give the same sum. Concavity proves minimality. For two distinct vertices, take a pitch of zero mass at one and positive mass at the other. At least one of its distance-two neighbors has positive mass at the first. The corresponding endpoint pairs are nonproportional, giving strict concavity on this segment. Thus only vertices minimize. Compactness now shows
$$
 \mathbb E N_1/n\to al
 \quad\Longleftrightarrow\quad
 \sum_i H(S_i\mid Z)-H(S\mid Z)=o(n).
$$
This statement concerns total correlation per note. It does not give joint convergence to a product.

## A fourteen-note obstruction at one center

The [earlier parity experiment](../../2026-12-27_move99-configuration-entropy/PARITY_FLAGS.md) supplies two exact probabilities. Here they give a finite separated code with the **entire** extremal table of single-note posteriors at one fixed observation and independent reconstructed signs. This tests a local argument for excluding the boundary.

Choose two copies of each center pitch $j$. For positive $j$ the desired posterior is as follows. Reflect for negative $j$. These are exactly $7\mu_*(x)W(j-x)$.

| Center | Possible words at this position and probabilities |
|---|---|
| 0 | 0 with certainty |
| 1 | 0 with probability $u$, 2 otherwise |
| 2 | 3 with probability $(1-u)^2$, 2 otherwise |
| 3 | 3 with probability $1-(1-(1-u)^2)^2$, otherwise an endpoint with conditional probabilities $1-u^2,u^2$ on 2 and 4 |

Start with four independent choices for the positions of absolute pitch 1. Mark a choice if it took the less likely outcome. Group these bits into two disjoint pairs. A pair fires when both are marked. At absolute pitch 2 use the endpoint if the first pair fires. At absolute pitch 3 use the center if either pair fires. Use independent endpoint choices there when required.

This produces 151 possible words (counted below by the check). Distinct bit patterns are separated at absolute pitch 1. With identical bits, different words differ by two at absolute pitch 3. The sign completion rule recovers independent bits at the four initial sites, deterministic signs at absolute pitch 2 and fresh independent signs at absolute pitch 3 whether or not those sites used the center. Choose independent fair signs at zero. Thus the conditional total correlation at this center is exactly zero. The entropy of the word is $14c$ and the expected number of adjacent differences in two independent draws is $14al$. To realize the law as an actual CLUES posterior take amplitudes proportional to its word probabilities divided by $W_{14}(z-x)$.

This construction neither supplies the same table at other centers nor controls their probability. For example its zero sites never vary. It demonstrates precisely why a global compatibility argument must go beyond a single observed packing.
