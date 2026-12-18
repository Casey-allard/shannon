# Lead P — Proximity–Fourier transform and separation density (Round 2)

*Owner's development note. Inputs: BLACKBOARD, the Round-1 collision notes, and
`LEADS.md`. No archive/web/prior-art checks. Small computations below are exact integer
or rational counts unless a decimal is explicitly labelled approximate.*

## 0. Summary of what this round establishes

1. The transform of A2/C2/A7 is written in two equivalent forms: a scalar-kernel
   expectation and a support-strata expansion. Its triangular coefficient identities are
   derived and checked on all known one- and two-dimensional examples, including the
   non-code \(S=\{0,1,3\}\subset\mathbb Z_7\).
2. **A-I3 is false as stated.** The two-point code
   \(S=\{(0,0),(2,2)\}\subset G_2\) has
   \(P_S(t)=(1+t^2)/2\), with roots \(\pm i\). Exhaustive enumeration of all
   \(1,796,859\) codes in \(G_2\) finds negative discriminant already for sizes \(2\)
   through \(8\). More importantly, an explicit maximum \(33\)-point code in \(G_3\)
   has
   \[
   P_C(t)=\frac{216+392t+448t^2+33t^3}{1089},
   \]
   whose cubic discriminant is \(-33,636,700,352<0\): it has one negative real root and
   a complex-conjugate pair. Thus real-rootedness fails even in the maximum-code class
   (already at \(n=3\)).
3. A useful restricted theorem survives. For every code \(C\subseteq G_2\),
   \[
   P_C\text{ is real-rooted with roots in }(-\infty,0]
   \quad\Longleftrightarrow\quad
   P_C'(1)^2\ge\frac4{|C|}.
   \]
   The single-coordinate separation bound gives \(P_C'(1)=2-W(C)\ge2/3\), so every
   \(n=2\) code with \(|C|\ge9\) is automatically real-rooted. This explains the
   exhaustive \(n=2\) counts and is sharp: examples with complex roots exist for every
   size \(2,\dots,8\).
4. The separation bound has a useful rigidity form. Equality \(p_i(C)=2/3\) forces the
   \(i\)-th marginal to be uniform on one of the seven maximal independent triples
   \(A_t=t+\{0,2,4\}\). If every coordinate is tight, then
   \(C\subseteq A_{t_1}\times\cdots\times A_{t_n}\) and \(|C|\le3^n\). Since
   \(\alpha_n\ge10\cdot3^{n-2}>3^n\) for every \(n\ge2\), every maximum code has strict
   separation slack \(W(C)<2n/3\) and \(P_C'(1)>n/3\).
5. **Honest obstruction.** Real-rootedness/Newton/Hankel inequalities cannot be used as
   universal constraints on proximity polynomials. Even as scalar moment constraints,
   they would not bound \(|C|\): for every \(n\ge2\) and \(M\ge2\), the polynomial
   \(t^{n-1}\bigl((1-1/M)+(1/M)t\bigr)\) has nonpositive real roots, nonnegative
   coefficients, top coefficient \(1/M\), mean at least \(n/3\), and separation mean at
   most \(1-1/M\); the remaining information must come from actual \(0\)-\(1\)
   realizability, not these moment inequalities alone.

---

## 1. The exact proximity–Fourier transform

### 1.1 Notation

Let \(B_1=\{0,\pm1\}\), \(B_n=B_1^n\), \(S\subseteq G_n\), \(M=|S|\). Let
\[
r(x,y)=\#\{i:x_i-y_i\in B_1\},\qquad
E(x,y)=\{i:x_i-y_i\notin B_1\},\qquad r+|E|=n.
\]
Put
\[
\lambda_j=1+2\cos(2\pi j/7),\qquad
\Lambda_k=\prod_{i=1}^n\lambda_{k_i},
\qquad p_S(k)=\frac{|\widehat{\mathbf 1_S}(k)|^2}{7^n M}.
\]
Here \(p_S\) is the C2/A7 spectral measure, and \(m(k)=\Lambda_k\) is the eigenvalue of
the closed-neighborhood convolution in C2. The A2 polynomial is
\[
P_S(t)=\frac1{M^2}\sum_{x,y\in S}t^{r(x,y)},\qquad P_S(1)=1.
\]

### 1.2 Scalar-kernel form

For \(a\in\mathbb Z_7\) put
\[
\kappa_t(a)=1+(t-1)\mathbf 1_{a\in B_1}.
\]
Its Fourier eigenvalues are
\[
\widehat\kappa_t(j)
=\sum_{a\in\mathbb Z_7}\kappa_t(a)\omega^{ja}
=7\mathbf 1_{j=0}+(t-1)\lambda_j.
\]
For \(k\in G_n\), set
\[
q_t(k)=\prod_{i=1}^n\widehat\kappa_t(k_i)
=\prod_{i=1}^n\Bigl(7\mathbf 1_{k_i=0}+(t-1)\lambda_{k_i}\Bigr).
\]
Then for every \(n\ge1\) and every nonempty \(S\subseteq G_n\),
\[
\boxed{\quad
P_S(t)=\frac{1}{7^nM^2}\sum_{k\in G_n}|\widehat{\mathbf 1_S}(k)|^2 q_t(k)
=\frac1M\sum_{k\in G_n}p_S(k)q_t(k).
\quad} \tag{P1}
\]
This is the diagonal transform: the proximity kernel \(t^{r(x,y)}\) is a product over
coordinates, and \(q_t\) is its tensor Fourier eigenvalue.

**Derivation.** Put \(K_t(d)=t^{r(0,d)}=\prod_i\kappa_t(d_i)\). Then
\[
P_S(t)=\frac1{M^2}\sum_{x,y\in S}K_t(x-y).
\]
The Fourier transform of \(K_t\) is \(q_t(k)\), so Parseval (or Fourier inversion for
the convolution \(1_S*\widetilde{1_S}\)) gives
\[
\sum_{x,y\in S}K_t(x-y)=\frac1{7^n}\sum_k|\widehat{\mathbf 1_S}(k)|^2q_t(k).
\]
Dividing by \(M^2\) and inserting \(7^nM p_S(k)=|\widehat{\mathbf 1_S}(k)|^2\)
gives (P1).

### 1.3 Support-strata form and coefficient identities

Let \(s(k)=|\{i:k_i\ne0\}|\) and define the A7/A-collision support-strata sums
\[
W_j(S)=\sum_{\substack{k\in G_n\\s(k)=j}}p_S(k)\prod_{i:k_i\ne0}\lambda_{k_i},
\qquad j=0,\dots,n. \tag{P2}
\]
Since \(k_i=0\) gives \(7+(t-1)\lambda_0=7+3(t-1)=4+3t\) in the product, while
\(k_i\ne0\) gives \((t-1)\lambda_{k_i}\), writing \(t=1+u\) yields
\[
P_S(1+u)=\frac1M\sum_{j=0}^n W_j(S)\,(7+3u)^{\,n-j}u^j. \tag{P3}
\]
Equivalently, if \(b_m(S)=[u^m]P_S(1+u)=P_S^{(m)}(1)/m!\),
\[
b_m(S)=\frac{7^{n-m}}M\sum_{j=0}^m
\binom{n-j}{m-j}3^{m-j}W_j(S),\qquad m=0,\dots,n. \tag{P4}
\]
The matrix in (P4) is triangular with nonzero diagonal \(7^{n-m}/M\), so
\[
P_S(t)\longleftrightarrow (W_0,\dots,W_n)
\]
is a linear bijection on the space of degree-\(\le n\) polynomials. In particular
\(W_0(S)=p_S(0)=M/7^n\). The first coefficients are
\[
b_0=P_S(1)=1,\qquad
b_1=P_S'(1)=\frac{3n}{7}+\frac{7^{n-1}}M W_1(S), \tag{P5}
\]
and
\[
P_S'(1)=n-W(S),
\]
which is the A3 witness-load identity.

In the \(t\)-basis write
\[
P_S(t)=\sum_{j=0}^n a_j(S)t^j,\qquad a_j\ge0,\quad\sum_j a_j=1.
\]
Then
\[
a_n(S)=\frac{1+D(S)}{M}
=\frac{M+2e(S)}{M^2},\qquad
D(S)=2e(S)/M,
\]
so \(S\) is a code iff \([t^n]P_S=1/M\). Also
\[
b_m(S)=\mathbb E\bigl[\tbinom{r(X,Y)}m\bigr]\ge0. \tag{P6}
\]
Thus every \(S\) satisfies the linear spectral inequalities
\[
\sum_{j=0}^m\binom{n-j}{m-j}3^{m-j}W_j(S)\ge0
\qquad(m=0,\dots,n), \tag{P7}
\]
since the omitted factor \(7^{n-m}/M\) is positive. These are valid constraints on
signed spectral strata; they do not use real-rootedness.

### 1.4 What the transform is good for

The polynomial coefficients \(a_j\) are the distribution of the number of close
coordinates for two uniform points. The spectral strata \(W_j\) are signed sums over
Fourier frequencies of support size \(j\). Equation (P3) makes the passage between them
linear and triangular. It also separates two kinds of statements:

- **Universal linear constraints:** (P6), (P7), \(a_j\ge0\), \(\sum a_j=1\), and the
  code top-coefficient condition \(a_n=1/M\). These hold for actual sets.
- **Nonlinear/cone constraints** such as A-I3: if they held, Newton/Hankel inequalities
  would impose quadratic inequalities on the \(a_j\), hence on the linear spectral
  functionals. Section 3 tests this and finds the cone hypothesis fails in general and
  even at maximum \(n=3\).

---

## 2. Coefficient checks and finite computations

### 2.1 Known one- and two-dimensional examples

The following table lists exact proximity polynomials from ordered-pair counts. For
degree \(d\), \([t^d]P_S=(1+D(S))/M\); roots are stated exactly where convenient.

| set | \(M\) | \(P_S(t)\) | roots / comment |
| :--- | ---: | :--- | :--- |
| \(S=\{0\}\), \(n=1\) | 1 | \(t\) | root \(0\) |
| any 2-code in \(G_1\) | 2 | \((1+t)/2\) | root \(-1\) |
| \(A_0=\{0,2,4\}\), \(n=1\) | 3 | \((2+t)/3\) | root \(-2\) |
| non-code \(\{0,1,3\}\), \(n=1\) | 3 | \((4+5t)/9\) | root \(-4/5\); \(D=2/3\) |
| product \(A_0^2\), \(n=2\) | 9 | \((2+t)^2/9=(4+4t+t^2)/9\) | root \(-2\) double |
| explicit 10-code in \(G_2\) | 10 | \((13+32t+5t^2)/50\) | roots \(-0.435945\ldots,-5.964055\ldots\) |
| explicit 33-code in \(G_3\) (§2.3) | 33 | \((216+392t+448t^2+33t^3)/1089\) | one real root; complex pair |

For \(S=\{0,1,3\}\), the ordered pairs with \(r=1\) are the three diagonal pairs and
the two orientations of the conflict pair \(\{0,1\}\), giving
\([t]P=5/9=(1+2/3)/3\); four other ordered pairs have \(r=0\). This verifies the
non-code case in (P1) and (P4). For the ten-point \(G_2\) code, the counts are
\[
\#\{r=2\}=10,\qquad \#\{r=1\}=64,\qquad \#\{r=0\}=26,
\]
matching all coefficients in the table. For the independent product \(A_0^2\),
\(P_{A_0^2}=P_{A_0}^2=((2+t)/3)^2\), as the kernel factorization predicts.

### 2.2 Exhaustive \(n=2\) enumeration

A code in \(G_2=\mathbb Z_7^2\) is a family of seven row-states
\(A_r\subseteq\mathbb Z_7\) with:
- each \(A_r\) an independent subset of \(C_7\) (29 possible states, by size
  \(1,7,14,7\) for sizes \(0,1,2,3\));
- \(A_r\perp_1 A_{r+1}\) for all \(r\), meaning every \(a\in A_r,b\in A_{r+1}\)
  has \(|a-b|_7\ge2\) (rows indexed cyclically).

Equivalently by B4, these are closed walks of length \(7\) in the 29-vertex
compatibility graph \(\mathsf X_1\). Enumeration gives:

| \(|S|\) | number of codes in \(G_2\) | negative quadratic discriminant |
|---:|---:|---:|
| 0 | 1 | — |
| 1 | 49 | 0 |
| 2 | 980 | 392 |
| 3 | 10,388 | 8,722 |
| 4 | 63,553 | 25,725 |
| 5 | 229,908 | 144,452 |
| 6 | 486,668 | 114,758 |
| 7 | 576,856 | 63,700 |
| 8 | 346,381 | 14,161 |
| 9 | 81,095 | 0 |
| 10 | 980 | 0 |
| **total** | **1,796,859** | **371,910** |

The discriminant in the table is that of \(P_S(t)=a_0+a_1t+a_2t^2\). A code has
\(a_2=1/M\), and the discriminant is
\[
\Delta=a_1^2-4a_0a_2
=P_S'(1)^2-\frac4M. \tag{P8}
\]
The table is a complete finite check for \(n=2\). Among the 980 maximum codes, all
have
\[
P_S(t)=\frac{13+32t+5t^2}{50}\quad\text{and}\quad
(q_1,q_2)=(16,16),
\]
where \(q_i(S)=\#\{\{x,y\}\subset S:E(x,y)=\{i\}\}\) are the singleton-escape counts
used in the Lead-X discussion. None has negative discriminant. Thus the two ten-point
examples on the board are
not exceptional in these statistics.

### 2.3 A maximum \(33\)-code in \(G_3\) and the failure of A-I3

A maximum independent-set integer program in \(G_3\) found a feasible \(33\)-point set;
an independent pairwise check gives zero forbidden pairs. Since the pack supplies
\(\alpha_3=33\), it is maximum. One such set is listed in Appendix A. Direct ordered-pair
counts give
\[
\#\{r=0\}=216,\quad \#\{r=1\}=392,\quad
\#\{r=2\}=448,\quad \#\{r=3\}=33.
\]
Hence
\[
P_C(t)=\frac{216+392t+448t^2+33t^3}{1089}.
\]
The cubic discriminant (of \(33t^3+448t^2+392t+216\)) is
\[
\Delta_3=-33,636,700,352<0.
\]
Numerically its roots are
\[
-12.67962969\ldots,\qquad
-0.44806394\ldots\pm0.56165543\ldots\,i.
\]
So \(P_C\) is not real-rooted. This is a maximum code, not a small pathological subset.
The simpler counterexample
\[
S=\{(0,0),(2,2)\}\subset G_2,\qquad
P_S(t)=\frac{1+t^2}{2},\quad\text{roots }\pm i,
\]
already refutes A-I3 for arbitrary codes, and the \(33\)-code shows that restricting to
maximum codes does not save it.

For completeness, the coordinate escape densities of this \(33\)-code are
\[
p_i(C)=\frac{622}{1089},\ \frac{622}{1089},\ \frac{636}{1089},
\qquad W(C)=\frac{1880}{1089}\approx1.72635\le2,
\]
so it is strictly away from the separation ceiling \(2n/3=2\). Its singleton-escape
counts are \(q=(73,70,81)\) (see also `sceptic-X.md` for the Lead-X discussion).

---

## 3. Real-rootedness / Hankel conditions as spectral-moment inequalities

### 3.1 Newton inequalities and their spectral translation

Suppose \(P_S(t)=\sum_{j=0}^n a_jt^j\) has all roots real and nonpositive and
\(a_n>0\). Newton's inequalities imply, for \(1\le j\le n-1\),
\[
\left(\frac{a_j}{\binom nj}\right)^2
\ge
\frac{a_{j-1}}{\binom n{j-1}}
\frac{a_{j+1}}{\binom n{j+1}}. \tag{P9}
\]
Define the **proximity spectral coefficients**
\[
\mathcal A_j(S):=M a_j(S)=\sum_{k\in G_n}p_S(k)\,[t^j]q_t(k)
\quad (0\le j\le n). \tag{P10}
\]
Then (P9) is exactly the quadratic spectral-moment inequality
\[
\left(\frac{\mathcal A_j(S)}{\binom nj}\right)^2
\ge
\frac{\mathcal A_{j-1}(S)}{\binom n{j-1}}
\frac{\mathcal A_{j+1}(S)}{\binom n{j+1}}. \tag{P11}
\]
The stronger Toeplitz/Hankel total-positivity tests of a real-rooted nonpositive
polynomial translate in the same way, replacing each \(a_j\) by
\(\mathcal A_j/M\). Since (P9) is already a necessary condition, its failure proves
non-real-rootedness.

For \(n=2\), (P11) at \(j=1\) is
\[
(\mathcal A_1/2)^2\ge\mathcal A_0\mathcal A_2
\quad\Longleftrightarrow\quad
\Delta=P_S'(1)^2-\frac4M\ge0, \tag{P12}
\]
using \(\mathcal A_2=M a_2=1\) for a code.

### 3.2 Test on the \(33\)-code

For the \(33\)-code,
\[
\mathcal A_0=\frac{72}{11},\qquad
\mathcal A_1=\frac{392}{33},\qquad
\mathcal A_2=\frac{448}{33},\qquad
\mathcal A_3=1.
\]
The first Newton inequality at \(j=1\) becomes
\[
(\mathcal A_1/3)^2\ge\mathcal A_0(\mathcal A_2/3)
\quad\Longleftrightarrow\quad
392^2\ge3\cdot216\cdot448.
\]
But \(392^2=153,664\) while \(3\cdot216\cdot448=290,304\). Thus the very first
Newton/spectral-moment inequality fails. The full cubic criterion fails more strongly:
\(\Delta_3<0\).

### 3.3 What survives: the exact \(n=2\) threshold theorem

For a code in \(G_2\), \(a_2=1/M\) and (P8) holds. Since the coefficients are
nonnegative, the two roots are nonpositive exactly when they are real, i.e. exactly
when \(\Delta\ge0\). Therefore
\[
P_C\text{ real-rooted with negative/nonpositive roots}
\iff \Delta=P_C'(1)^2-\frac4M\ge0. \tag{P13}
\]
By separation density (§4),
\[
P_C'(1)=2-W(C)\ge\frac23. \tag{P14}
\]
Hence
\[
\Delta\ge\frac49-\frac4M\ge0\qquad\text{for }M\ge9. \tag{P15}
\]
Conversely, the exhaustive table shows negative \(\Delta\) for sizes \(2,\dots,8\), so
\(M=9\) is the sharp universal threshold at \(n=2\). At \(M=9\), equality requires
\(P_C'(1)=2/3\), \(W(C)=4/3\), and both coordinates tight; the product code \(A_0^2\)
attains this with \(P=(t+2)^2/9\). Thus the only clean universal real-rooted statement
is:
\[
\boxed{\quad |C|\ge9,\ n=2\ \Longrightarrow\ P_C(t)
\text{ has both zeros in }(-\infty,0].\quad} \tag{P16}
\]
All \(980\) maximum \(n=2\) codes pass (with strict \(\Delta>0\), since \(M=10\) and
the actual \(W=29/25<4/3\)); the \(33\)-code shows (P16) does not extend to \(n=3\).

### 3.4 Why no general Hankel programme can be pursued blindly

The \(33\)-code refutes the root hypothesis for maximum codes. More conceptually, even
if one imposed nonpositive real roots as an extra axiom, those scalar conditions would
not bound \(|C|\). For arbitrary \(M\ge2\) and \(n\ge2\), let
\[
P_M(t)=t^{n-1}\Bigl(\bigl(1-\frac1M\bigr)+\frac1M t\Bigr).
\]
It has nonnegative coefficients, \(P_M(1)=1\), top coefficient \(1/M\), nonpositive
real roots \(0\) (multiplicity \(n-1\)) and \(-(M-1)\). Its mean is
\[
P_M'(1)=n-1+\frac1M\ge\frac n3\quad(n\ge2),
\]
so the separation-derived bound on \(P'(1)\) holds, and
\(W=n-P'(1)=1-1/M\le2n/3\). If one distributes the escape load equally, every
\(p_i=(1-1/M)/n\le2/3\). Thus all scalar spectral, root and separation inequalities
considered here admit this polynomial for arbitrarily large \(M\). It is not claimed
to be realizable by a code; it proves that the remaining constraints must encode
\(0\)-\(1\) autocorrelation/combinatorial structure, not just scalar moment and root
conditions.

---

## 4. Separation density and its combination with proximity

### 4.1 The single-coordinate bound

For a code \(C\subseteq G_n\), let
\[
n_a^{(i)}=\#\{x\in C:x_i=a\},\qquad p_i(C)=\Pr_{X,Y}(i\in E(X,Y)).
\]
Then
\[
M^2p_i(C)=2\sum_{\substack{a<b\\ |a-b|_7\ge2}}n_a^{(i)}n_b^{(i)}.
\]
The graph on seven values joining differences \(\pm2,\pm3\) is \(\overline{C_7}\);
its clique number is \(3\), and the maximum edge density of a blow-up is
\(1-1/3=2/3\). (Equivalently, the quadratic form is bounded by that of the balanced
distribution on a 3-clique.) Therefore
\[
p_i(C)\le\frac23,\qquad
W(C)=\sum_i p_i(C)\le\frac{2n}{3},\qquad
P_C'(1)=n-W(C)\ge\frac n3. \tag{P17}
\]
Equality \(p_i=2/3\) holds iff \(M\) is divisible by \(3\), the support of the \(i\)-th
marginal is a maximal independent triple
\(A_t=\{t,t+2,t+4\}\), and the three symbol counts are all \(M/3\). Thus equality is
rigid: a tight coordinate is uniform on one of the seven maximal triples.

### 4.2 Strict slack for maximum codes

Suppose \(C\) is a code with \(|C|>3^n\). Then not every coordinate can be tight: if all
\(p_i=2/3\), then for each \(i\) the coordinates of \(C\) lie in some
\(A_{t_i}\) with equal \(M/3\) counts. Hence
\[
C\subseteq A_{t_1}\times\cdots\times A_{t_n}.
\]
The product \(A_{t_1}\times\cdots\times A_{t_n}\) is itself a code of size \(3^n\), so
\(|C|\le3^n\), a contradiction. Therefore
\[
|C|>3^n\quad\Longrightarrow\quad W(C)<\frac{2n}{3}
\quad\Longleftrightarrow\quad
P_C'(1)>\frac n3. \tag{P18}
\]
For \(n\ge2\), \(\alpha_n\ge10\cdot3^{n-2}>3^n\): take the explicit ten-point code in
\(G_2\) and concatenate it with the product \(A_0^{n-2}\). Thus every maximum code in
dimension \(n\ge2\) has strict separation slack:
\[
W(C)<\frac{2n}{3},\qquad P_C'(1)>\frac n3. \tag{P19}
\]
At \(n=2\), the maximum \(10\)-code has \(W=29/25<4/3\); at \(n=3\), the displayed
\(33\)-code has \(W=1880/1089<2\). This is a rigorous qualitative difference from the
product/tight case, but it is only a strict inequality, not an exponential gap.

### 4.3 What it gives at \(n=2\), and what it does not give

Combining (P14) with (P8) already gives the sharp threshold (P16). At \(M=9\), equality
in (P15) forces tightness of both coordinates and chooses the product triple; at
\(M\ge10\), the lower bound (P15) is strictly larger than \(4/9-4/10=0.0444\), while
the actual maximum \(10\)-code has \(\Delta\approx0.3056\). For larger \(n\), (P17)
only controls the first moment \(P'(1)=n-W\), not the full coefficient vector. The
\(n=3\) maximum code has mean \(P'(1)=1387/1089\approx1.2736\), comfortably above the
bound \(1\); its failure is in the third coefficient and Newton inequality, not in the
first-moment separation bound.

Thus separation density supplies one genuine theorem (the \(n=2\) threshold) and a
strict-slack observation, but it does not by itself constrain the higher coefficients
enough to bound \(\alpha_n\).

---

## 5. Best theorem schema, next computation, and obstacles

### 5.1 Best theorem schema

**Theorem P1 (unconditional; proved here).** For \(n=2\), every code with \(|C|\ge9\)
has a real-rooted, nonpositively rooted proximity polynomial; \(9\) is sharp over all
codes. For every \(n\ge2\), every maximum code has strict separation slack
\(W(C)<2n/3\) and \(P_C'(1)>n/3\).

**Conditional schema P2 (what a root-based upper bound would require).** If for a
family \(\mathcal F\) of sets of size \(M\) one assumes every \(P_S\) is real-rooted,
then the spectral-moment inequalities (P11) are necessary and the polynomial is a
Poisson-binomial generating function. At \(n=2\) this reduces to
\((2-W(S))^2\ge4/M\), where the separation bound makes it automatic for \(M\ge9\). At
\(n=3\) the first inequality fails for an explicit maximum code, so no universal
version of this schema is available.

**Schema P3 (valid but insufficient scalar relaxation).** For actual codes one has the
unconditional linear/moment conditions:
\[
a_j\ge0,\quad\sum a_j=1,\quad a_n=\frac1M,\quad
P'(1)=n-W(C),\quad \frac n3\le P'(1)\le n-1+\frac1M,
\]
plus the spectral identities (P3), (P4), (P7). These are exact necessary conditions,
but the abstract polynomials \(P_M(t)\) in §3.4 show that they cannot by themselves
give a finite upper bound on \(M\). Any further progress must add a genuinely
combinatorial or Fourier-realizability constraint.

### 5.2 Proposed next finite computation

1. Generate several non-isomorphic maximum \(33\)-codes in \(G_3\), for example by
   adding random tie-breaking weights to the independent-set integer program, and
   compare their \((a_0,a_1,a_2,a_3)\), roots, Newton signs and spectral strata
   \(W_0,\dots,W_3\). Determine whether the complex-root/Norm-failure pattern is
   universal for maximum \(n=3\) codes.
2. Compute the exact support-strata vector \(W(S)\) for the \(n=2\) ten-point codes and
   the \(n=3\) \(33\)-code via (P2), then test the linear inequalities (P7) and search
   for additional valid linear inequalities in the \((W_0,\dots,W_n)\) coordinates
   using exact data from the finite lists.
3. At \(n=2\), enumerate the full coefficient region of all \(1,796,859\) codes
   (already available from the transfer table) and compare it with the cone cut out by
   (P7) and \(a_j\ge0\). Determine which facets are already explained by elementary
   probability constraints and which require the \(0\)-\(1\) Fourier autocorrelation.
4. Do not pursue universal real-rootedness/Newton bounds beyond the \(n=2\) theorem
   without an additional structural hypothesis; the \(33\)-code is an explicit
   counterexample.

### 5.3 Honest internal obstructions

- **A-I3 is false at both ends.** It fails for a two-point code in \(G_2\), for every
  size class \(2,\dots,8\) in the exhaustive \(n=2\) enumeration, and for a maximum
  \(33\)-code in \(G_3\). The Hankel/Newton programme cannot be a universal constraint.
- **The transform is linear, the set constraint is not.** Knowing all coefficients of
  \(P_S\) is equivalent to knowing the \(W_j(S)\); it does not characterize which
  signed spectral strata come from \(0\)-\(1\) sets. Optimization over the full B7
  Fourier cube-silent polytope would allow measures that need not be autocorrelation
  spectra of sets.
- **Separation density is only a first-moment bound.** It yields the \(n=2\)
  discriminant theorem because a quadratic has only one Newton inequality. At \(n=3\)
  the first Newton inequality already fails for a maximum code while the first moment
  remains well above its lower bound. Any extension to higher \(n\) will need
  information beyond \(W\) or beyond the scalar \(P_S\).
- **No exponential lower bound on separation slack follows from tightness alone.** The
  argument above gives only a strict inequality \(W<2n/3\); it does not quantify how
  far below, and the \(33\)-code has \(W\approx1.726\) versus \(2\).

---

## Appendix A. An explicit maximum \(33\)-code in \(G_3\)

The following set has size \(33\), all points distinct, and zero pairs whose coordinate
differences all lie in \(\{-1,0,1\}\). Since \(\alpha_3=33\), it is maximum.
\[
\begin{aligned}
\{&(0,0,1),(0,1,4),(0,3,0),(0,3,5),(0,5,0),\\
 &(1,0,6),(1,2,2),(1,4,3),(1,5,5),(1,6,3),\\
 &(2,1,4),(2,2,6),(2,4,1),(2,6,1),\\
 &(3,1,1),(3,3,4),(3,4,6),(3,5,4),(3,6,6),\\
 &(4,0,4),(4,1,6),(4,3,1),(4,5,2),\\
 &(5,0,1),(5,2,4),(5,3,6),(5,4,4),(5,5,0),\\
 &(6,1,6),(6,2,2),(6,4,2),(6,6,3),(6,6,5)\}.
\end{aligned}
\]
Its proximity counts are
\[
(216,392,448,33)\quad\text{in degrees }r=0,1,2,3,
\]
and its escape-set counts are
\[
\#\{E=\{1\}\}=73,\quad \#\{E=\{2\}\}=70,\quad
\#\{E=\{3\}\}=81,\quad
\]
together with \(67,63,66\) pairs having \(E=\{1,2\},\{1,3\},\{2,3\}\)
respectively, and \(108\) pairs with \(E=\{1,2,3\}\). The total is
\(528=\binom{33}{2}\).
