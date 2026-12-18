# Inventor C — Round 1 collisions and incubation

*Round 1 dossier. IDs refer to `BLACKBOARD.md`; all Round-0 notes are allowed inputs.
No prior-art search, no ranking of other inventors' objects. New proposals are marked
**[candidate]** or **[speculation]**.*

## Notation fixed for this note

Let \(B_1=\{0,\pm1\}\subset\mathbb Z_7\), \(B_n=B_1^n\), and (as in the BLACKBOARD)
write \(D_n=B_n\) for the forbidden difference box. Let
\[
\omega=e^{2\pi i/7},\qquad
\lambda_j=1+2\cos(2\pi j/7),\qquad
\Lambda_k=\prod_{i=1}^n\lambda_{k_i}.
\]
For \(S\subseteq G_n\), \(M=|S|\), and \(f=\mathbf 1_S\), write
\(\widehat f(k)=\sum_{x\in S}\omega^{k\cdot x}\) and let
\[
p_S(k)=\frac{|\widehat f(k)|^2}{7^nM}
\]
be the C2/A7 Fourier spectral measure. Then \(m(k)\) in C2 is \(\Lambda_k\). For two
words let \(r(x,y)=\#\{i:x_i-y_i\in B_1\}\) be the A2 number of close coordinates and
\(E(x,y)=\{i:x_i-y_i\notin B_1\}\) the A1 escape set. Thus \(r(x,y)=n-|E(x,y)|\).

The three collisions below are deliberately different in what they output: the first is
an exact transform between two Round-0 objects; the second is a finite structural census
for the exact slicing graph; the third is a frequency-doubled moment identity for the
maximal-triple collision.

---

## Collision 1 — Proximity polynomial as a diagonal Fourier transform

### Objects combined

- **A2** proximity polynomial \(P_C(t)=\frac1{|C|^2}\sum_{x,y\in C}t^{r(x,y)}\).
- **C2** spectral measure \(p_S(k)\) and defect
  \(D(S)=\sum_kp_S(k)\Lambda_k-1=\frac{2e(S)}{|S|}\).
- **A7** box spectral measure \(\mu_C=p_C\) and its \(\Lambda\)-moments \(M_r(C)\).
- Auxiliary from **A3**: witness load \(W(C)=n-P_C'(1)\).

### Collision statement

There is an exact diagonal transform between A2's proximity coefficients and C2/A7's
spectral measure. For \(t\in\mathbb R\) define the local seven-state kernel
\[
\kappa_t(a)=1+(t-1)\mathbf 1_{a\in B_1},
\]
and its character eigenvalues
\[
\widehat\kappa_t(j)=\sum_{a\in\mathbb Z_7}\kappa_t(a)\omega^{ja}
=7\mathbf 1_{j=0}+(t-1)\lambda_j .
\]
For \(k\in G_n\), put
\[
q_t(k)=\prod_{i=1}^n\widehat\kappa_t(k_i)
=\prod_{i=1}^n\Bigl(7\mathbf 1_{k_i=0}+(t-1)\lambda_{k_i}\Bigr).
\]
Then for every \(n\ge1\) and every nonempty \(S\subseteq G_n\),
\[
\boxed{\quad
P_S(t)
=\frac{1}{7^n|S|^2}\sum_{k\in G_n}|\widehat{\mathbf 1_S}(k)|^2\,q_t(k)
=\frac1{|S|}\sum_{k\in G_n}p_S(k)\,q_t(k).
\quad} \tag{C1.1}
\]
The second equality uses the normalization of \(p_S\). At the level of coefficients, each
\(p_S(k)\) is the weight of a product of \(n\) scalar polynomials
\(7\mathbf 1_{j=0}+(t-1)\lambda_j\); the coefficient of \(t^r\) is a sum over spectral
weights of elementary symmetric functions in the local eigenvalues.

### What follows immediately

1. **Normalization.** At \(t=1\), \(q_1(k)=7^n\mathbf 1_{k=0}\) and
   \(p_S(0)=|S|/7^n\), so (C1.1) gives \(P_S(1)=1\).
2. **The C2 defect is the top coefficient.** The coefficient of \(t^n\) in \(q_t(k)\) is
   \(\prod_i\lambda_{k_i}=\Lambda_k\). Hence
   \[
   [t^n]P_S(t)=\frac{1}{7^n|S|^2}\sum_k|\widehat{\mathbf 1_S}(k)|^2\Lambda_k
   =\frac{1}{|S|}\sum_kp_S(k)\Lambda_k
   =\frac{1+D(S)}{|S|}
   =\frac{|S|+2e(S)}{|S|^2}. \tag{C1.2}
   \]
   In particular \([t^n]P_S=1/|S|\iff D(S)=0\iff S\) is a code, recovering A2 and C2 at
   once.
3. **The first derivative is A3.** Differentiating (C1.1) at \(t=1\) gives
   \(P_S'(1)=n-W(S)\). Only frequencies of support size at most \(1\) survive at \(t=1\),
   so
   \[
   P_S'(1)=\frac{7^{n-1}}{7^n|S|^2}
   \Bigl(3n|S|^2+\sum_{i=1}^n\sum_{j\ne0}
   |\widehat{\mathbf 1_S}(j e_i)|^2\lambda_j\Bigr), \tag{C1.3}
   \]
   the spectral form of the witness load.
4. **Small check at \(n=2\).** Both ten-point codes on the board (the one in Inventor B's
   note and the one in my Round-0 note) give
   \[
   P_S(t)=0.26+0.64t+0.10t^2
   =\frac{13+32t+5t^2}{50}. \tag{C1.4}
   \]
   Its roots are \(-0.435945\ldots\) and \(-5.964055\ldots\), so both pass the A-I3
   real-rootedness test. The \(t^2\)-coefficient is \(1/10=1/|S|\), as required for a code.

### What it would be good for

It makes A-I3 testable through spectral moment inequalities: real-rootedness of
\(P_S\) can be expressed through Newton/Hankel-determinant inequalities in its
coefficients, and each
coefficient is by (C1.1) a weighted sum of functions of the spectral measure.
Conversely, the Fourier cube-silent polytope B7 imposes linear constraints on the
\(p_S(k)\); (C1.1) transfers those constraints to the coefficient cone of proximity
polynomials. This gives a shared dictionary for positivity questions on both sides,
rather than treating geometry (A2) and spectra (C2/A7) as separate languages.

### Proposed next calculation

For a maximum \(33\)-point code in \(n=3\), compute its \(P_C(t)\), its roots and the
Hankel/log-concavity inequalities of A-I3, and compare these with the coefficients
predicted from the C2/A7 spectral measure via (C1.1). In the other direction, optimize
the linear functional \(q_t\) over the Fourier cube-silent polytope B7 and see how much
of the positivity/root constraints survive without the \(0\)-\(1\) autocorrelation
restriction. A small first step is to compute the frequency support of the two \(n=2\)
ten-point codes and verify that their identical \(P_S\) arises from the same spectral
moment sums rather than from identical spectra.

### Candidate new quantity or question

**[candidate]** The **spectral proximity kernel family** \(q_t(k)\) and its coefficient
functionals \(m_r(S)=\sum_kp_S(k)[t^r]q_t(k)\). These are the same numbers as the
coefficients of \(P_S\), but indexed by the exact Fourier linear functionals that
produce them. The accompanying candidate question is:

> Does the spectral moment cone
> \(\{(M_1(S),\ldots,M_n(S)):S\text{ a code}\}\)
> have a facet described by the A-I3 Hankel inequalities, and if so does any such facet
> bound \(|S|\) below the theta exponent?

---

## Collision 2 — Critical-edge census in the exact slicing graph

### Objects combined

- **A1** escape hypergraph, escape sets \(E(x,y)\), and the critical-coordinate identity
  A-I1.
- **A2** proximity polynomial coefficients.
- **B4** block-compatibility graph \(\mathsf X_n\) and exact slicing identity.
- **C9** one-coordinate fibre-profile polytope \(P_n\).

### Collision statement

Define the **critical-edge census** of a set \(S\subseteq G_n\) by
\[
q_i(S)=\#\bigl\{\{x,y\}\subset S:\ E(x,y)=\{i\}\bigr\}\quad (i\in[n]),
\qquad Q(S)=\sum_{i=1}^n q_i(S). \tag{C2.1}
\]
These are exactly the pairs of words which agree (up to cyclic neighbour errors) in all
coordinates except \(i\), and are separated there. The collision is that A-I1 forces
every direction of a maximum code to carry at least one such edge, and B4 gives an exact
description of those edges inside its slicing homomorphism, refining the size-only
profile polytope C9.

### What follows immediately

1. **A1 forces a critical-edge vector.** By A-I1, for every maximum code
   \(S\subseteq G_n\), \(q_i(S)\ge1\) for every \(i\in[n]\), so
   \[
   Q(S)\ge n. \tag{C2.2}
   \]
   This is a coordinate-by-coordinate refinement of the statement that \(\tau(S)=n\).
2. **It is visible in A2.**
   \[
   [t^{n-1}]P_S(t)=\frac{2Q(S)}{|S|^2}. \tag{C2.3}
   \]
   Thus every maximum code satisfies
   \[
   [t^{n-1}]P_S(t)\ge \frac{2n}{|S|^2}. \tag{C2.4}
   \]
   For \(n=1\), \(S=\{0,2,4\}\), every pair escapes the single coordinate, so
   \(q_1=3,Q=3\), and \([t^0]P_S=2\cdot3/9=2/3\). For \(n=2\), both ten-point codes on
   the board have \(q_1=q_2=16\), \(Q=32\), and coefficient
   \(2\cdot32/100=0.64\); A-I1's guaranteed lower bound is only \(4/100=0.04\), so the
   identity is sharp structurally but very weak numerically.
3. **Exact B4 translation.** Slice \(G_n\) as \(G_{n-1}\times\mathbb Z_7\) and let
   \(\varphi:G_{n-1}\to\mathsf X_1\) be the slicing homomorphism of B4, so
   \(A_u=\varphi(u)\subseteq\mathbb Z_7\) is an independent set of \(C_7\). Then
   \[
   q_n(S)=\sum_{u\in G_{n-1}}\binom{|A_u|}{2}
   +\sum_{\{u,v\}\in E(G_{n-1})}|A_u|\,|A_v|. \tag{C2.5}
   \]
   Indeed an \(E=\{n\}\)-pair has source parts which are equal or adjacent. If the
   source parts are equal, the two distinct target values lie in the same independent
   state and hence differ by \(2\) or \(3\). If the source parts are adjacent, the
   homomorphism gives \(A_u\perp_1 A_v\), so every cross pair has target distance at
   least \(2\). For a source coordinate \(i<n\), put
   \[
   C_{\le1}(A,B)=\#\bigl\{(j,k)\in A\times B:\ |j-k|_7\le1\bigr\}.
   \]
   Then
   \[
   q_i(S)=\sum_{u\in G_{n-1}}
   \Bigl(C_{\le1}(A_u,A_{u+2e_i})+C_{\le1}(A_u,A_{u+3e_i})\Bigr). \tag{C2.6}
   \]
   The choices \(2,3\) count each unordered source pair at escape distance exactly once;
   the target pair is allowed to have distance \(0\) or \(1\), because all non-\(i\)
   coordinates only have to be close, not equal.
4. **Consequence for B4 states.** For every maximum code, (C2.2) gives \(q_n\ge1\):
   either some state \(A_u\) is non-singleton, or some adjacent source pair \(u,v\)
   carries target states whose cross pairs are all separated. For every source
   direction \(i<n\), some pair of states at displacement \(2e_i\) or \(3e_i\) must have
   at least one close target pair (distance \(0\) or \(1\)). In particular they cannot
   all be cross-separated. This is a concrete structural pruning rule for exact
   searches in \(\mathsf X_{n-1}\).
5. **It refines C9 beyond the profile.** For the last-coordinate cut, let
   \(S^{(j)}=\{u:(u,j)\in S\}\). Then \(q_n(S)\) is the number of unordered pairs
   \(x=(u,j),y=(v,k)\) with \(|j-k|_7\ge2\) and \(u=v\) or \(u-v\in B_{n-1}\setminus\{0\}\).
   Equivalently, it is the sum over target pairs \(j<k\) at distance at least \(2\) of
   \[
   |S^{(j)}\cap S^{(k)}|
   +\#\bigl\{(u,v)\in S^{(j)}\times S^{(k)}:
   u-v\in B_{n-1}\setminus\{0\}\bigr\}. \tag{C2.8}
   \]
   The C9 profile remembers only the sizes \(|S^{(j)}|=I_{jj}\); \(q_n\) and the
   critical split \(q_1,\dots,q_n\) require these off-diagonal and adjacent-source
   incidences. Thus C9's polytope loses exactly the information used by A-I1 at a cut.

### What it would be good for

The equations (C2.5)–(C2.8) add lower-bound cuts to:
- the weighted homomorphism problem on \(\mathsf X_{n-1}\) in B4;
- the fibre-profile polytope C9, where one can add the near-overlap incidences of
  (C2.8);
- any exact integer-program attempt to compute \(\alpha_4\) or \(\alpha_5\), where the
  critical pairs are cheap to count and must occur in all \(n\) directions.

They also turn A-I1 from a pure existence statement into an integer vector whose
variation across maximum codes can be measured.

### Proposed next calculation

1. Compute the critical-edge vector \(q(S)=(q_1,\dots,q_n)\) for a maximum \(33\)-point
   code in \(n=3\), and compare it with \(n\) and with the A-I1 lower bound.
2. Enumerate (or solve for) maximum \(n=2\) codes and test whether \(q=(16,16)\) is
   universal; if so determine whether \(Q\) is fixed by the C9 profile and the pair
   distance distribution.
3. Add \(q_i\ge1\) and the overlap variables \(I_{jk}\) as cuts to the B4/C9 finite
   slicing formulation for \(n=3,4\), and check how many states of \(\mathsf X_{n-1}\)
   survive.

### Candidate new quantity or question

**[candidate]** The **critical-edge census vector** \(q(S)\) and its off-diagonal
**fibre-overlap matrix** \(I_{jk}(S)\). Candidate question:

> Among maximum codes, is the critical-edge vector constant up to coordinate permutation
> or dihedral symmetry, and does the minimum of \(Q(S)\) have an exponential-rate
> interpretation?

---

## Collision 3 — Maximal-triple collision as a frequency-doubled spectral moment

### Objects combined

- **B9** maximal-triple boxes \(B_t=A_{t_1}\times\cdots\times A_{t_n}\), occupancy
  \(M_C(t)=|C\cap B_t|\), collision
  \(\kappa(C)=7^n\sum_t\bigl(M_C(t)/(3^n|C|)\bigr)^2\).
- **C2** Fourier spectral measure \(p_S(k)\) and signed mean identity.
- **A7** \(\Lambda_k\)-moments.
- **A6** difference fingerprint (the coefficient form below is its box-weight
  projection).

### Collision statement

For the maximal independent triple \(A_0=\{0,2,4\}\subset\mathbb Z_7\), let
\(a_n=\mathbf 1_{A_0^n}\). The B9 collision has two exact equivalent forms: a
difference-kernel sum and a Fourier sum in which the C2 spectral measure is weighted by
the **frequency-doubled** squared eigenvalue \(\Lambda_{2k}^2\). Here \(2k\) means
coordinatewise multiplication by \(2\in\mathbb Z_7^\times\).

### What follows immediately

1. **Difference-kernel form.** Let \(M_S(t)=|S\cap B_t|\). For a coordinate
   difference \(d\in\mathbb Z_7\), put
   \[
   w(d)=\#\{a\in\mathbb Z_7:\ a,a+d\in A_0\}
   =\begin{cases}
   3,&d=0,\\
   0,&d=\pm1,\\
   2,&d=\pm2,\\
   1,&d=\pm3.
   \end{cases} \tag{C3.1}
   \]
   Then for every nonempty \(S\subseteq G_n\),
   \[
   \sum_{t\in G_n}M_S(t)^2
   =|S|\,3^n+2\sum_{\{x,y\}\subset S}\prod_{i=1}^n w(x_i-y_i). \tag{C3.2}
   \]
   Consequently
   \[
   \kappa(S)=\frac{7^n}{9^n|S|^2}
   \left(|S|3^n+2\sum_{\{x,y\}\subset S}\prod_{i=1}^n w(x_i-y_i)\right). \tag{C3.3}
   \]
   For a code, every distinct pair has at least one escape coordinate; pairs with a
   coordinate difference \(\pm1\) contribute \(0\) to the box weight.
2. **Fourier form.** By Parseval for \(M_S=\mathbf 1_S*\mathbf 1_{A_0^n}\) (up to
   reflection),
   \[
   \sum_tM_S(t)^2=\frac1{7^n}\sum_k|\widehat{\mathbf 1_S}(k)|^2|\widehat a_n(k)|^2.
   \]
   The local Fourier factor of \(A_0\) satisfies
   \[
   \widehat a_1(j)=1+\omega^{2j}+\omega^{4j}
   =\omega^{2j}\lambda_{2j},
   \qquad\text{so}\qquad
   |\widehat a_n(k)|=|\Lambda_{2k}|.
   \]
   Therefore
   \[
   \boxed{\quad
   \kappa(S)=\frac{1}{9^n|S|^2}\sum_{k\in G_n}
   |\widehat{\mathbf 1_S}(k)|^2\,\Lambda_{2k}^2
   =\left(\frac79\right)^n\frac1{|S|}
   \sum_{k\in G_n}p_S(k)\,\Lambda_{2k}^2 .
   \quad} \tag{C3.4}
   \]
   Thus B9 is exactly the \(\Lambda_{2K}^2\)-moment of the C2 spectral measure, rescaled
   by \((7/9)^n/|S|\).
3. **Small examples.** For the product triple code \(A_0^n\),
   \(\kappa(A_0^n)=(133/81)^n\). For both ten-point codes in \(n=2\),
   \[
   \sum_{t\in(\mathbb Z_7)^2}M_S(t)^2=212,\qquad
   \kappa(S)=\frac{49\cdot212}{81\cdot100}
   =\frac{2597}{2025}\approx1.282469. \tag{C3.5}
   \]
   The nine-point product code has \(\kappa= (133/81)^2\approx2.696\), so the ten-point
   codes are more delocalized over the maximal-triple boxes. Cauchy's B9 inequality
   gives \(\kappa(S)\ge1\); the value (C3.5) is close to but above \(1\).
4. **A frequency-doubled moment.** Define
   \[
   T_2(S):=\sum_kp_S(k)\Lambda_{2k}^2
   =\mathbb E_{p_S}[\Lambda_{2K}^2]. \tag{C3.6}
   \]
   Then (C3.4) reads
   \[
   \kappa(S)=\left(\frac79\right)^n\frac{T_2(S)}{|S|},
   \qquad
   T_2(S)=\left(\frac97\right)^n|S|\,\kappa(S). \tag{C3.7}
   \]
   B9's trivial lower bound \(\kappa(S)\ge1\) becomes
   \(T_2(S)\ge(9/7)^n|S|\), while the code identity C2 gives
   \(\mathbb E_{p_S}[\Lambda_K]=1\). These are two moment constraints on the same
   \(p_S\), one at frequency \(K\) and one at frequency \(2K\).

### What it would be good for

It puts B9's packing/delocalization quantity into the same harmonic analysis as C2/A7
and provides a concrete second moment that a spectral measure from a code must satisfy.
It also gives a finite test of the B9 question about whether maximum codes are forced to
concentrate or delocalize over maximal-triple boxes: both \(n=2\) ten-point codes share
the same \(\kappa=2597/2025\), while the product code is far larger. A linear-programme
relaxation on the Fourier cube-silent polytope B7 can optimize \(T_2\) subject to the C2
mean constraint and compare with actual codes.

### Proposed next calculation

1. Compute \(T_2\) and \(\kappa\) for a maximum \(33\)-point code in \(n=3\); compare
   with \((133/81)^3\) for the product and with \((9/7)^n|S|\) from Cauchy.
2. Check whether \(\kappa\) is constant across all maximum codes at \(n=2,3\), as it is
   for the two ten-point codes here; if so, ask which difference profiles force it.
3. Solve the moment relaxation on the B7 Fourier cube-silent polytope: minimize and
   maximize \(T_2=\sum p(k)\Lambda_{2k}^2\) subject to \(\sum p=1\),
   \(\sum p(k)\Lambda_k=1\), and \(p\ge0\). Compare its extrema with the code values.

### Candidate new quantity or question

**[candidate]** The **frequency-doubled spectral moment**
\[
T_2(S)=\mathbb E_{p_S}[\Lambda_{2K}^2]
\]
and the **triple-box interaction kernel**
\(h(d)=\prod_i w(d_i)\). Candidate question:

> Is \(\kappa(S)\) (equivalently \(T_2(S)/|S|\)) asymptotically a function only of
> \(|S|\), and does the B7 moment polytope give a nontrivial upper or lower bound on the
> exponential rate of \(|S|\)?

---

## Top choice for Round 2

I nominate **Collision 1 (A2 × C2/A7, the proximity–Fourier transform)** for Round-2
development. It is fertile because it is an exact, invertible-looking bridge rather than
only a bound: every coefficient of the A2 proximity polynomial is a known linear
functional of the C2/A7 spectral measure through the scalar polynomials
\(7\mathbf 1_{j=0}+(t-1)\lambda_j\). It immediately recovers the C2 defect as the top
coefficient, the A3 witness load as the first derivative, and gives an actual test of
A-I3: both known maximum \(n=2\) codes have
\(P_S(t)=(13+32t+5t^2)/50\) with two negative real roots. The next steps are concrete
(compute \(P_S\) for \(n=3\), translate real-rootedness/Hankel inequalities into
spectral moment inequalities, and compare with the B7 relaxation), and success or failure
would clarify whether the signed Fourier spectrum and the geometric proximity profile
carry the same information at the extremal edge.
