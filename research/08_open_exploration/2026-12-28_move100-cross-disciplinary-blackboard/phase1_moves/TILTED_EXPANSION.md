# A separated support with simultaneous expansion and moment bounds

[Contracting priors](CONTRACTING_PRIOR.md) controlled relative entropy
for the original noise. Now allow a channel change with a quantified
divergence cost. Unlike the squared tilt of [Clues](CLUES.md), a power
strictly above two gives expansion for exponentially small subsets.
Keeping the power below the available norm bound controls concentration
of the input as well.

Write $T=\vartheta(C_7)$, $s=7/T$, $W=W_n$ as in Clues. Fix a nonempty
separated code C, $M=|C|$. Put measure $\mu(x)=T^{-n}$ on C and
uniform probability U on the torus. Use
$$
 Bf=s^n W(f1_C),\qquad B^*h=(Wh)|_C .
$$
Indeed $s^n/7^n=T^{-n}$. By [Edge survival](EDGE_SURVIVAL.md#improving-the-transfer-exponent)
$\|B\|_{2\to11/5}\le1$ (substitute $v=T^{-n/2}f$ in Clues).
Set $q=21/10$, $L=\|B\|_{2\to q}$, $g=-2\log L$. Then
$$
 0\le g\le n\log T-\log M
$$
by testing a constant unit input and keeping the output mean.

Take a nonnegative maximizing unit f, $F=Bf$. Differentiating on the
real unit sphere gives
$$
 B^* F^{q-1}=L^q f.                                       \tag{1}
$$
Positivity allows a nonnegative maximizer of the unrestricted norm,
so the equation holds even at zeros. Separation gives $F|_C=f$.
Give Z density $(F/L)^q$ under U and use the ordinary posterior
$P(x\mid z)=s^n W(z\mid x)f(x)/F(z)$. By (1), X has law $P=f^2\mu$.

## Exact cost

For any joint law on C and the output space let
$\Delta_X=n\log T-H(X)$, $d_Z=D(P_Z\Vert U)$ and
$e=E_X D(P_{Z|X}\Vert W_X)$. Then
$$
 g=\min \{\Delta_X+2e-(22/21)d_Z\}.                        \tag{2}
$$
To check this, take $f=\sqrt{P_X/\mu}$ for the competing law of
finite cost. Let R denote the posterior above formed from this f.
Expanding the objective on the right gives
$$
 -2\log\|F\|_q+2 E_Z D(P_{X|Z}\Vert R_Z)
 + (2/q)D(P_Z\Vert (F/\|F\|_q)^q U).
$$
Indeed $R_z(x)/(P_X(x)W(z\mid x))=7^n/(f(x)F(z))$ on positive
mass. Both gaps vanish for the maximizing experiment by (1).
Since $d_Z\le(11/12)(\Delta_X+2e)$ by Edge survival, this experiment
satisfies
$$
 \Delta_X+2e\le (126/5)g.
$$
In particular the channel change has sublinear cost under theta
equality along optimal codes. This gives no total variation approximation
at block scale.

## Simultaneous constraints on the same law

* **Higher moment.** Duality gives $B^*:L^{11/6}(U)\to L^2(\mu)$
  with norm at most one. It also contracts supremum norms, so
  interpolation gives $L^2(U)\to L^{24/11}(\mu)$ with norm at most
  one. Apply (1) using $2(q-1)=11/5$ to obtain
  $\|f\|_{24/11}\le L^{-q}$. Thus for every subset A of C,
  $P(A)\le L^{-2q}(|A|/T^n)^{1/12}$ by Hölder. Equivalently the
  Rényi entropy of order $12/11$ is at least $n\log T-12qg$,
  as follows directly from the norm bound.
* **Posterior.** For every input function h,
  $\|E[h(X)\mid Z]\|_q=\|B(fh)\|_{q,U}/L\le\|h\|_{2,P}$.
  Expanding at $1+\epsilon h$ for centered h gives
  $\operatorname{Var}(E[h\mid Z])\le(10/11)\operatorname{Var}(h)$.
* **Expansion.** Let N(A) be the union of ternary output footprints
  for words of A in the positive support. Apply Hölder to the preceding
  conditional expectation for $h=1_A$ on N(A). This gives
  $P_Z(N(A))\ge P(A)^{21/22}$. Let D(A) be the positive support words
  sharing an output with some such word of A. Equivalently they differ
  from one of them by at most two cyclic steps in each coordinate.
  Since $Z\in N(A)$ implies $X\in D(A)$ almost surely,
  $P(D^k(A))\ge P(A)^{(21/22)^k}$. In particular
  $$
   |D^k(A)|\ge T^n\exp(-12qg) P(A)^{12(21/22)^k}.
  $$
  These statements include very small sets. For a largest atom
  $P(A)\ge T^{-n}$, so for any fixed positive loss in log rate, a
  fixed number of steps suffices to reach that rate under equality.

The moment and expansion bounds use the same weights. Neither supplies
a uniform counting measure expansion estimate for arbitrary sets.
They give a test for strictness if separation forces some set of
nonnegligible mass to have too few reachable words. Products of
one-letter independent triples already have bounded diameter in this
graph, so reach within a bounded number of steps alone cannot
distinguish the target rate. The norm bounds use the specific C7
channel. The variational and posterior arguments use finite measures
and do not assert a new graph parameter on the calibration graphs.
