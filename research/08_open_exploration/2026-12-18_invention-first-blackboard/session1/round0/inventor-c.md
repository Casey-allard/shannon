# Inventor C — Round 0 clean-room note

*Flavour: translation and wild analogies. Everything here was generated from the Round-0
pack only. Mathematical statements labelled **[speculation]** are not asserted; labels are
only for bookkeeping.*

## Notation used throughout

Let \(G_n=(\mathbb Z/7\mathbb Z)^n\), \(N_n=7^n\), and let
\[
B_n=\{-1,0,1\}^n,\qquad Q_n=\{0,1\}^n .
\]
For a word \(x\in G_n\), \(x_i\) is its \(i\)-th coordinate. Two distinct words are adjacent
in \(C_7^{\boxtimes n}\) exactly when \(x-y\in B_n\setminus\{0\}\). Thus \(S\subseteq G_n\) is
a code iff \((S-S)\cap B_n=\{0\}\), equivalently iff every two distinct points of \(S\) have
Chebyshev distance at least \(2\) in the cyclic coordinate metric. Put
\[
\alpha_n=\alpha(C_7^{\boxtimes n}),\qquad \Theta=\lim_{n\to\infty}\alpha_n^{1/n}.
\]
For a set \(S\), let \(e(S)\) be the number of unordered pairs \(\{x,y\}\subset S\) that are
adjacent in \(C_7^{\boxtimes n}\). Let \(\zeta=e^{2\pi i/7}\), let
\(\widehat f(k)=\sum_{x\in G_n} f(x)\zeta^{-k\cdot x}\) for \(k\in G_n\), and put
\[
m(k)=\prod_{i=1}^n\bigl(1+2\cos(2\pi k_i/7)\bigr).
\]
The elementary facts \(\alpha_1=3,\alpha_2=10,\alpha_3=33\) and
\(\Theta\le \vartheta_7=7\cos(\pi/7)/(1+\cos(\pi/7))\approx3.3176672074\) are taken from
the clean-room pack.

---

## 1. Ten restatements in different languages

### 1.1 Spectral / Fourier restatement

The matrix \(W_n=I+A(C_7^{\boxtimes n})\) is convolution by \(1_{B_n}\); its Fourier
eigenvalues are \(m(k)\), \(k\in G_n\). For nonempty \(S\subseteq G_n\), define the probability
distribution on the dual group
\[
p_S(k)=\frac{|\widehat{1_S}(k)|^2}{7^n|S|},\qquad k\in G_n.
\]
Then
\[
S\text{ is a code}\quad\Longleftrightarrow\quad
\sum_{k\in G_n}p_S(k)m(k)=1. \tag{1.1}
\]
Indeed the left side is the average number of ordered pairs of points of \(S\) whose
difference lies in \(B_n\), divided by \(|S|\); it is always at least \(1\), with equality
precisely at codes. Consequently
\[
\alpha_n=\max\Bigl\{\|f\|_1:\ f:G_n\to\{0,1\},\ f\ne0,\
\frac{\sum_k|\widehat f(k)|^2m(k)}{\sum_k|\widehat f(k)|^2}=1\Bigr\}. \tag{1.2}
\]
The problem is to decide whether the exponential rate of these special \(0\)-\(1\) spectral
measures is \(\vartheta_7\). For \(n=1\), the elementary eigenvalue-ratio bound using
\(\lambda_{\min}(A(C_7))=2\cos(6\pi/7)\) already reproduces the stated value \(\vartheta_7\).

### 1.2 Geometric restatement: packing unit cubes in a 7-periodic torus

Give the torus \(T_7^n=(\mathbb R/7\mathbb Z)^n\) its standard cubical cellulation. To
\(s\in G_n\) attach the closed unit \(n\)-cube
\[
C_s=[s_1,s_1+1]\times\cdots\times[s_n,s_n+1]\subset T_7^n .
\]
Two such cubes have nonempty intersection iff their anchor difference lies in \(B_n\).
Therefore
\[
S\text{ is a code}\quad\Longleftrightarrow\quad \{C_s:s\in S\}\text{ is a family of pairwise disjoint closed unit cubes.}
\]
So \(\alpha_n\) is the maximum number of pairwise disjoint integer-anchored unit \(n\)-cubes
in \(T_7^n\). If
\[
\delta_n=\frac{2^n\alpha_n}{7^n}
\]
is the fraction of the torus covered by such a maximal packing, then
\[
\Theta=\frac72\lim_{n\to\infty}\delta_n^{1/n}. \tag{1.3}
\]
The question has become: what is the exponential packing efficiency of the translate set
\(Q_n=\{0,1\}^n\) on the odd \(7\)-torus? The small values are
\(\delta_1=6/7,\ \delta_2=40/49,\ \delta_3=264/343\).

### 1.3 Probabilistic restatement: minimum cube-collision probability

For a probability measure \(\mu\) on \(G_n\), define its \(B_n\)-collision probability
\[
c_n(\mu)=\mathop{\mathbb P}_{X,Y\stackrel{\rm iid}{\sim}\mu}(X-Y\in B_n)
=\sum_{b\in B_n}(\mu*\widetilde\mu)(b).
\]
Since \(0\in B_n\),
\[
c_n(\mu)\ge\sum_{x\in G_n}\mu(x)^2\ge\frac1{|\operatorname{supp}\mu|}.
\]
The first inequality loses only off-diagonal cube collisions; the second is Cauchy–Schwarz.
Equality in both holds exactly when \(\mu\) is uniform on a code. Hence
\[
\alpha_n^{-1}=\min_{\mu\in\mathcal P(G_n)}c_n(\mu),\qquad
\Theta^{-1}=\lim_{n\to\infty}\left(\min_{\mu\in\mathcal P(G_n)}c_n(\mu)\right)^{1/n}. \tag{1.4}
\]
Here \(B_n\) is a fixed set of \(3^n\) forbidden differences, and we are asking for the
smallest exponentially small probability that two iid draws differ inside this set. The
finite minima are \(1/3,1/10,1/33\) for \(n=1,2,3\).

### 1.4 Combinatorial-design restatement: separation length of a cyclic 7-colouring family

For \(m\ge2\), let \(c(m)\) be the least \(n\) for which there exist maps
\(\varphi_1,\dots,\varphi_n:[m]\to\mathbb Z/7\mathbb Z\) such that
\[
\forall\,a\ne b\in[m]\quad\exists i\in[n]:
\qquad \varphi_i(a)-\varphi_i(b)\in\{\pm2,\pm3\}\pmod 7. \tag{1.5}
\]
Equivalently, for every pair of messages some coordinate separates their values by cyclic
distance at least \(2\). The rows \((\varphi_i(a))_{i=1}^n\) then form a code of size \(m\),
and every code of length \(n\) arises this way. Thus
\[
\alpha_n\ge m\quad\Longleftrightarrow\quad c(m)\le n,
\]
and consequently
\[
\Theta=\lim_{m\to\infty}m^{1/c(m)}. \tag{1.6}
\]
This is the inverse staircase of \(\alpha_n\): \(c(m)=0\) for \(m=1\);
\(c(m)=1\) for \(m=2,3\); \(c(m)=2\) for \(4\le m\le10\); and
\(c(m)=3\) for \(11\le m\le33\), using the stated values of \(\alpha_1,\alpha_2,\alpha_3\).
The alternative language is a **7-cycle separating system** on \(m\) items.

### 1.5 Algebraic / tensor restatement: diagonal extraction from a matrix tensor power

Let \(W\) be the \(7\times7\) \(0\)-\(1\) circulant matrix
\[
W_{ab}=\mathbf 1[a-b\in\{-1,0,1\}],\qquad a,b\in\mathbb Z/7\mathbb Z .
\]
Then \(W^{\otimes n}=I+A(C_7^{\boxtimes n})\), since its \((x,y)\)-entry is \(1\) exactly when
\(x-y\in B_n\). A set \(S\subseteq G_n\) is a code iff the principal submatrix
\[
(W^{\otimes n})_{S,S}=I_{|S|}. \tag{1.7}
\]
Thus, writing
\[
\operatorname{dex}(M)=\max\{|S|:M_{S,S}\text{ is an identity matrix}\},
\]
we have \(\alpha_n=\operatorname{dex}(W^{\otimes n})\). In the group ring
\(\mathbb Z[G_n]\), if \(f=\sum_{s\in S}s\), then \(S\) is a code iff the coefficient of
every \(b\in B_n\setminus\{0\}\) in \(ff^*\) vanishes, while the identity coefficient is
\(|S|\). The problem is an extremal principal-idempotent problem for tensor powers of a
\(7\times7\) matrix.

### 1.6 Algorithmic / zero-error-coding restatement

Consider \(n\) uses of the following channel. An encoder receives a message \(M\) and writes
a word \(x\in\mathbb Z_7^n\). An adversary adds a word \(e\in B_n=\{ -1,0,1\}^n\), so the
decoder receives \(y=x+e\). A zero-error code of length \(n\) is exactly a code
\(S\subseteq G_n\), and \(\alpha_n\) is its largest possible cardinality. The number
\[
R_n=\frac{\log_2\alpha_n}{n}
\]
is the largest reliable rate in bits per channel use at block length \(n\), and
\(\lim R_n=\log_2\Theta\). Equivalently,
\[
\alpha_n=\max\Bigl\{\sum_{x\in G_n}z_x:\ z_x\in\{0,1\},\
z_x+z_y\le1\ \text{for }x-y\in B_n\setminus\{0\}\Bigr\}, \tag{1.8}
\]
a maximum independent-set integer program on a Cayley graph with \(7^n\) vertices and
degree \(3^n-1\).

### 1.7 Statistical-mechanics restatement: hard squares at zero temperature

Define the independence polynomial
\[
Z_n(z)=\sum_{S\subseteq G_n:\ S\text{ code}}z^{|S|},\qquad z\ge0. \tag{1.9}
\]
This is the partition function of a hard-core lattice gas on the \(n\)-dimensional
\(7\)-periodic torus: every \(x\in G_n\) is a lattice site, a codeword is a particle, and
two particles are forbidden at cyclic Chebyshev distance at most \(1\). For fixed \(n\),
\[
\alpha_n=\lim_{z\to\infty}\frac{\log Z_n(z)}{\log z}=\deg Z_n(z), \tag{1.10}
\]
and the leading coefficient of \(Z_n\) is the number of maximum codes. Therefore
\[
\log\Theta=\lim_{n\to\infty}\frac1n\lim_{z\to\infty}\frac{\log Z_n(z)}{\log z}. \tag{1.11}
\]
At \(n=1\), \(Z_1(z)=1+7z+14z^2+7z^3\). We are asking for the exponential growth of the
zero-temperature particle number when the dimension of the torus grows while its side
remains \(7\).

### 1.8 Topological restatement: largest face of an independence complex

Let \(\operatorname{Ind}_n\) be the simplicial complex on vertex set \(G_n\) whose faces are
exactly the codes \(S\subseteq G_n\) (including the empty face). It is a downward-closed
family, because every subset of a code is a code. Then
\[
\alpha_n=\dim \operatorname{Ind}_n+1,\qquad
\Theta=\lim_{n\to\infty}\bigl(\dim\operatorname{Ind}_n+1\bigr)^{1/n}. \tag{1.12}
\]
The \(f\)-vector entry \(f_k(\operatorname{Ind}_n)\) is the number of codes of size \(k\);
in particular \(f_{\alpha_n}\) is the number of maximum codes. Its reduced Euler
characteristic is
\[
\widetilde\chi(\operatorname{Ind}_n)=\sum_{S\text{ code}}(-1)^{|S|}=Z_n(-1). \tag{1.13}
\]
Thus the problem is the exponential growth rate of the dimension of a sequence of
independence complexes, and the polynomial in (1.9) is their Euler-characteristic
summary.

### 1.9 Logical / homomorphism restatement

Let \(\overline{G_n}\) denote the complement of \(C_7^{\boxtimes n}\) (no loops). An
independent set of size \(m\) in \(G_n\) is a clique of size \(m\) in \(\overline{G_n}\),
equivalently a graph homomorphism \(K_m\to\overline{G_n}\). Hence
\[
\alpha_n=\omega(\overline{G_n}),\qquad
\Theta=\lim_{n\to\infty}\omega(\overline{G_n})^{1/n}. \tag{1.14}
\]
In a first-order-style formula with coordinates, the statement \(\alpha_n\ge m\) is
\[
\exists x^{(1)},\dots,x^{(m)}\in G_n\ \
\bigwedge_{1\le a<b\le m}\ \bigvee_{i=1}^n
\Bigl(|x^{(a)}_i-x^{(b)}_i|_7\ge2\Bigr), \tag{1.15}
\]
where \(|\cdot|_7\) is cyclic distance on \(\mathbb Z/7\mathbb Z\). Thus \(\alpha_n\) is
the largest \(m\) satisfying an existential separation sentence of length growing with
\(n\).

### 1.10 Hypergraph-matching / relaxation restatement

Let \(\mathcal H_n\) be the \(2^n\)-uniform hypergraph on vertex set \(G_n\) whose hyperedges
are
\[
E_s=s+Q_n=\{s+\epsilon:\epsilon\in Q_n\},\qquad s\in G_n.
\]
Then \(E_s\cap E_t\ne\varnothing\) iff \(s-t\in B_n\). A code is therefore exactly a
family of pairwise disjoint hyperedges of \(\mathcal H_n\), so
\[
\alpha_n=\nu(\mathcal H_n),
\]
the maximum matching number. The hypergraph is \(2^n\)-regular: every vertex lies in
exactly \(2^n\) hyperedges. Its fractional matching number is exactly
\[
\nu^*(\mathcal H_n)=\frac{7^n}{2^n}=\left(\frac72\right)^n, \tag{1.16}
\]
attained by giving weight \(2^{-n}\) to every hyperedge. Thus
\[
\Theta=\frac72\lim_{n\to\infty}\left(\frac{\nu(\mathcal H_n)}{\nu^*(\mathcal H_n)}\right)^{1/n}. \tag{1.17}
\]
We are measuring the exponential integrality gap of maximum matching in a symmetric
cube hypergraph.

---

## 2. Ten new definitions, objects and invariants

### 2.1 Cube-packing efficiency sequence \(\delta_n\) and its root \(\rho\)

**Definition.** For \(n\ge1\),
\[
\delta_n=\frac{2^n\alpha_n}{7^n}\in(0,1],\qquad
\rho=\lim_{n\to\infty}\delta_n^{1/n}=\frac{2\Theta}{7}\in(0,1). \tag{2.1}
\]
**First property.** Product codes give \(\alpha_{m+n}\ge\alpha_m\alpha_n\), hence
\[
\delta_{m+n}\ge\delta_m\delta_n.
\]
Consequently, by Fekete's theorem applied to \(-\log\delta_n\), the limit \(\rho\) exists
and equals \(\sup_{n\ge1}\delta_n^{1/n}\). The packing
fraction itself tends to \(0\), since \(\delta_n\le(2\vartheta_7/7)^n\) with
\(2\vartheta_7/7\approx0.947905\). The first values are
\[
\delta_1=\frac67,\quad \delta_2=\frac{40}{49},\quad \delta_3=\frac{264}{343},
\qquad
\delta_1^{1/1}=0.857143,\
\delta_2^{1/2}\approx0.903508,\
\delta_3^{1/3}\approx0.9163.
\]
**Question.** Is the convergence strict, \(\delta_n^{1/n}<\rho\) for every finite \(n\);
and what is the next-order term in \(\delta_n^{1/n}-\rho\)? This is a geometric way to
ask whether product-type finite packings are always suboptimal.

### 2.2 Fourier spectral measure \(p_S\) and spectral defect \(D(S)\)

**Definition.** For nonempty \(S\subseteq G_n\) and \(k\in G_n\),
\[
p_S(k)=\frac{|\widehat{1_S}(k)|^2}{7^n|S|},\qquad
D(S)=\sum_{k\in G_n}p_S(k)\,m(k)-1. \tag{2.2}
\]
Thus \(p_S\) is a probability distribution on the dual group \(G_n^\vee\cong G_n\).
**First property.** Fourier inversion for the autocorrelation \(r_S(b)=|S\cap(S+b)|\)
gives
\[
D(S)=\frac{1}{|S|}\sum_{b\in B_n}r_S(b)-1
=\frac{2e(S)}{|S|}\ \ge0, \tag{2.3}
\]
with \(D(S)=0\) exactly when \(S\) is a code. So \(D(S)\) is twice the average internal
degree of the conflict graph on \(S\). One may also record the **negative spectral load**
\[
L(S)=\sum_{k:\,m(k)<0}p_S(k)\bigl(-m(k)\bigr)\ge0 . \tag{2.4}
\]
**Small examples.** For \(S=\mathbb Z/7\mathbb Z\), \(e(S)=7\), \(|S|=7\), so \(D(S)=2\).
For \(S=\{0,1,3\}\), \(|S|=3\), \(e(S)=1\), so \(D(S)=2/3\). For \(S=\{0,2,4\}\),
\(D(S)=0\). For every code of size \(M\), the weighted average of the signed numbers
\(m(k)\) under \(p_S\) is exactly \(1\).
**Question.** What lower bound on the negative spectral load \(L(S)\) is forced for a
large code, and how does \(L(S)\) interact with the size of the Fourier support? This
isolates a concrete way in which the signed eigenvalues \(m(k)<0\) balance \(m(0)=3^n\).

### 2.3 Repair distance \(r(S)\)

**Definition.** View the induced conflict graph on \(S\), with edges \(\{x,y\}\) whenever
\(x-y\in B_n\setminus\{0\}\). Put
\[
r(S)=|S|-\alpha\bigl(C_7^{\boxtimes n}[S]\bigr)
=\min\{|S\setminus T|:T\subseteq S\text{ is a code}\}. \tag{2.5}
\]
Equivalently, \(r(S)\) is the minimum vertex cover size of the internal conflict graph.
**First property.** \(r(S)=0\) iff \(S\) is a code. Also
\(r(G_n)=7^n-\alpha_n\), and for one edge plus isolated points \(r=1\). For
\(S=\{0,1,3\}\subset\mathbb Z/7\mathbb Z\), the only conflict is \(0\sim1\), so
\(r(S)=1\). For \(S=G_1\), \(r(G_1)=7-3=4\).
**Question.** Define the repair profile
\[
r_n(k)=\min\{r(S):S\subseteq G_n,\ |S|=\alpha_n+k\},\qquad k\ge1.
\]
What is \(r_n(k)\)? Are near-extremal sets forced to be at Hamming-like distance at least
\(k\) from every maximum code? This turns finite-size stability into a sequence of
integer invariants.

### 2.4 Separation length \(c(m)\)

**Definition.** For \(m\ge2\), let \(c(m)\) be the least \(n\) for which there exist
\(\varphi_1,\dots,\varphi_n:[m]\to\mathbb Z/7\mathbb Z\) satisfying (1.5); set
\(c(1)=0\). This is the minimum number of cyclic \(7\)-way coordinates needed to separate
all pairs of an \(m\)-element set by a gap of at least \(2\).
**First property.**
\[
\alpha_n\ge m\iff c(m)\le n,
\]
so \(c(m)=\min\{n:\alpha_n\ge m\}\). In particular
\[
c(2)=c(3)=1,\qquad c(4)=\cdots=c(10)=2,\qquad c(11)=\cdots=c(33)=3.
\]
Product codes imply \(c(ab)\le c(a)+c(b)\). The inverse relation gives (1.6).
**Question.** Determine \(c(m)\) around the next thresholds, beginning with \(c(34)\), and
find a direct construction of the extremal separating matrices.
**Small example.** A \(10\times2\) matrix is given in §4.1.

### 2.5 Fractional separation number \(c^*(m)\)

**Definition.** Let \(\Sigma_m\) be the set of all maps \(\varphi:[m]\to\mathbb Z/7\mathbb Z\).
For \(a<b\), write \(\varphi\vdash(a,b)\) when
\(|\varphi(a)-\varphi(b)|_7\ge2\). Set
\[
c^*(m)=\min\Bigl\{\sum_{\varphi\in\Sigma_m}w_\varphi:\
w_\varphi\ge0,\
\sum_{\varphi\vdash(a,b)}w_\varphi\ge1\ \ \forall a<b\Bigr\}. \tag{2.6}
\]
This is the fractional covering number of the complete graph \(K_m\) by the separation
graphs of single coordinates.
**First property.** For every \(m\), choosing the map values independently and uniformly
from \(\{0,2,4\}\) separates each fixed pair with probability \(2/3\), so \(c^*(m)\le3/2\).
Conversely, for any one map with fibre sizes \(n_0,\dots,n_6\) (\(\sum n_i=m\)),
\[
|\operatorname{Sep}(\varphi)|=\sum_{\substack{i<j\\ |i-j|_7\in\{2,3\}}}n_in_j
\le \frac{m^2}{3},
\]
because the separation graph on the seven values is \(\overline{C_7}\), whose clique
number is \(3\). Summing (2.6) over all \(\binom m2\) pairs yields
\[
c^*(m)\ge \frac{\binom m2}{m^2/3}=\frac{3(m-1)}{2m}.
\]
Hence
\[
\frac{3(m-1)}{2m}\le c^*(m)\le\frac32,\qquad c^*(2)=c^*(3)=1. \tag{2.7}
\]
**Question.** The limit in (3.6) is \(3/2\), while \(c(m)\sim\log m/\log\Theta\) is
logarithmic: the integrality gap is asymptotically the whole separation cost. What is
the sharp second-order term in \(c(m)-c^*(m)\)?

### 2.6 Secant direction–radius profile \(\Pi(S)\)

**Definition.** Let \(\mathrm{PG}(n-1,7)=(\mathbb F_7^n\setminus\{0\})/\mathbb F_7^\times\)
be the set of projective directions. A direction \(\ell\) is **short** if its line
contains a nonzero vector of \(B_n\). Since nonzero entries of \(B_n\) are \(\pm1\),
each short line has exactly two nonzero vectors of \(B_n\), namely \(\pm b_\ell\); write
\(\mathcal D_n\) for the set of short directions, so
\[
|\mathcal D_n|=\frac{3^n-1}{2}.
\]
For a short line choose \(b_\ell\in B_n\) with \([b_\ell]=\ell\). For a set \(S\subseteq G_n\)
and \(d\in\{1,2,3\}\), put
\[
N_{\ell,d}(S)=\#\bigl\{\{x,y\}\subset S:\ x-y=\pm d\,b_\ell\bigr\}.
\]
For a long line \(\ell\notin\mathcal D_n\), put
\[
N_\ell(S)=\#\bigl\{\{x,y\}\subset S:\ [x-y]=\ell\bigr\}.
\]
The collection of all these numbers is the **secant direction–radius profile** \(\Pi(S)\).
**First property.** The entries sum to \(\binom{|S|}{2}\). A set \(S\) is a code iff
\(N_{\ell,1}(S)=0\) for every short \(\ell\). Along a short line the allowed radii for a
code are only \(2\) and \(3\); along a long line every nonzero scalar is allowed.
**Small examples.** For \(n=1\), there is one short direction and \(S=\{0,2,4\}\) has
\((N_{\ell,2},N_{\ell,3})=(2,1)\). For \(n=2\) there are four short and four long
directions. The ten-point code displayed in §4.1 uses all eight directions; among its
\(45\) pairs, \(13\) have short directions (with both radii \(2\) and \(3\) occurring) and
\(32\) have long directions.
**Question.** Which profiles \(\Pi(S)\) occur for maximum codes, and are some directions
or radii forced? This is a finite-geometric coordinate system for the forbidden cubes.

### 2.7 Tensor diagonal capacity \(\kappa(M)\)

**Definition.** For a finite nonnegative matrix \(M\) with all diagonal entries \(1\), let
\[
\operatorname{dex}(M)=\max\{|S|:M_{S,S}=I_{|S|}\},
\qquad
\kappa(M)=\lim_{n\to\infty}\operatorname{dex}(M^{\otimes n})^{1/n}. \tag{2.8}
\]
The limit exists because \(\operatorname{dex}(M\otimes N)\ge
\operatorname{dex}(M)\operatorname{dex}(N)\), so \(\log\operatorname{dex}(M^{\otimes n})\)
is superadditive and linearly bounded.
**First property.** With \(W\) the \(7\times7\) matrix of §1.5,
\[
\kappa(W)=\Theta,\qquad
\operatorname{dex}(W)=3,\quad \operatorname{dex}(W^{\otimes2})=10,\quad
\operatorname{dex}(W^{\otimes3})=33.
\]
**Question.** Which spectral, rank or \(*\)-algebraic quantities bound \(\kappa(M)\) from
above? Is there a semidefinite relaxation of \(\operatorname{dex}(M^{\otimes n})\) whose
exponential rate is strictly smaller than \(\vartheta_7\) for this particular zero pattern?

### 2.8 Independence-complex Betti profile and homological capacity

**Definition.** For each \(n\), let \(\beta_{n,p}=\dim_{\mathbb Q}\widetilde H_p(
\operatorname{Ind}_n;\mathbb Q)\) be the reduced Betti numbers of the independence
complex of §1.8. Define
\[
\beta_n^{\rm tot}=\sum_{p\ge0}\beta_{n,p},\qquad
\mathsf h=\limsup_{n\to\infty}\bigl(\beta_n^{\rm tot}\bigr)^{1/n}. \tag{2.9}
\]
**First property.** \(\operatorname{Ind}_n\) has dimension \(\alpha_n-1\), its faces are
codes, and
\[
\sum_{p\ge0}(-1)^p\beta_{n,p}
=\sum_{S\text{ code}}(-1)^{|S|}=Z_n(-1).
\]
For \(n=1\), \(\operatorname{Ind}_1\) has \(f\)-vector \((1,7,14,7)\), and a direct boundary
calculation gives
\[
\widetilde H_2(\operatorname{Ind}_1;\mathbb Q)\cong\mathbb Q,\qquad
\widetilde H_p=0\ \ (p\ne2).
\]
So already the one-coordinate complex has a nontrivial top-dimensional homology class.
**Question.** Is the top reduced homology of \(\operatorname{Ind}_n\) nonzero for every
\(n\), and is \(\mathsf h=\Theta\)? This makes the exponential top-face count into a
homological growth rate.

### 2.9 One-coordinate fibre-profile polytope \(P_n\)

**Definition.** For \(n\ge2\) and a code \(S\subseteq G_n\), slice the last coordinate:
\[
S^{(j)}=\{u\in G_{n-1}:(u,j)\in S\},\qquad j\in\mathbb Z/7\mathbb Z,
\]
and define the profile \(v(S)=(|S^{(0)}|,\dots,|S^{(6)}|)\in\mathbb R^7\). Let
\[
P_n=\operatorname{conv}\{v(S):S\subseteq G_n\text{ is a code}\}\subset\mathbb R^7. \tag{2.10}
\]
**First property.** For every \(S\) and every \(j\): \(S^{(j)}\) is a code in \(G_{n-1}\);
and \(S^{(j)},S^{(j+1)}\) are **cross-independent**, meaning
\((S^{(j)}-S^{(j+1)})\cap B_{n-1}=\varnothing\), because their last coordinates differ
by \(1\). Hence their union is a code in \(G_{n-1}\), and
\[
|S^{(j)}|+|S^{(j+1)}|\le\alpha_{n-1}. \tag{2.11}
\]
In particular \(P_n\subseteq\{v\ge0:\ v_j+v_{j+1}\le\alpha_{n-1}\}\), and
\(\alpha_n=\max\{\sum_j v_j:v\in P_n\}\).
**Small examples.** For \(n=2\), the nine-point product code \(\{0,2,4\}^2\) has last-coordinate
profile \((3,0,3,0,3,0,0)\). The ten-point code in §4.1 has profiles
\[
(1,2,1,2,1,2,1)\quad\text{(last coordinate)},\qquad
(2,1,2,1,2,1,1)\quad\text{(first coordinate)}.
\]
**Question.** What are the facet-defining inequalities of \(P_n\), and do the nearly
balanced integer vectors with coordinates \(\lfloor\alpha_n/7\rfloor\) and
\(\lceil\alpha_n/7\rceil\) (summing to \(\alpha_n\)) belong to \(P_n\) for every \(n\)?
This is a potential recursive-linear-programming handle on \(\alpha_n\).

### 2.10 Linear packing dimension \(d_n\) and linear capacity \(\Theta_{\rm lin}\)

**Definition.** Let \(\mathbb F_7=\mathbb Z/7\mathbb Z\), and let
\[
d_n=\max\{\dim_{\mathbb F_7}V:V\le\mathbb F_7^n,\ (V\setminus\{0\})\cap B_n=\varnothing\}. \tag{2.12}
\]
Such a \(V\) is a linear code all of whose nonzero words are allowed differences. Because
direct sums of linear codes preserve \(B_n\)-avoidance,
\(d_{m+n}\ge d_m+d_n\), so
\[
r_{\rm lin}:=\lim_{n\to\infty}\frac{d_n}{n},\qquad
\Theta_{\rm lin}:=7^{r_{\rm lin}}\le\Theta. \tag{2.13}
\]
**First property.** \(d_1=0\); \(d_2=1\), witnessed by
\(V=\operatorname{span}\{(1,2)\}\subset\mathbb F_7^2\), whose nonzero words
\((1,2),(2,4),(3,6),(4,1),(5,3),(6,5)\) all avoid \(\{0,\pm1\}^2\); and \(d_2\ne2\) since
the whole plane contains \((1,0)\). A random-subspace first-moment argument gives
\[
d_n\ge\bigl(1-\log_7 3-o(1)\bigr)n,
\quad\text{so}\quad r_{\rm lin}\ge\log_7\frac73,\quad
\Theta_{\rm lin}\ge\frac73\approx2.3333.
\]
Indeed a random \(k\)-subspace \(V\le\mathbb F_7^n\) has expected number
\((3^n-1)(7^k-1)/(7^n-1)\) of nonzero words in \(B_n\), which tends to \(0\) when
\(k/n<1-\log_7 3\).
**Question.** Is every linear packing asymptotically detected by the random threshold
\(7/3\), or can structured linear subspaces beat it? This is a sharply defined algebraic
subproblem of the original problem.

---

## 3. Five conjectures and identities

### 3.1 Fourier–collision identity (proved identity)

For every \(n\ge1\) and every nonempty \(S\subseteq G_n\),
\[
\frac{1}{7^n|S|}\sum_{k\in G_n}|\widehat{1_S}(k)|^2\,m(k)
=1+\frac{2e(S)}{|S|}. \tag{3.1}
\]
Equivalently,
\[
\sum_{b\in B_n}r_S(b)=|S|+2e(S). \tag{3.2}
\]
*Proof sketch.* Let \(r_S(b)=|S\cap(S+b)|\). Fourier inversion gives
\(r_S(b)=7^{-n}\sum_k|\widehat{1_S}(k)|^2\zeta^{k\cdot b}\). Summing over \(b\in B_n\)
produces the left side, while the right side counts ordered pairs of points of \(S\)
whose difference lies in \(B_n\): the \(|S|\) diagonal pairs and two orientations for
each of the \(e(S)\) adjacent pairs. \(\square\)

### 3.2 Strict product-gain conjecture **[speculation]**

For all integers \(m,n\ge1\),
\[
\alpha_{m+n}>\alpha_m\alpha_n. \tag{3.3}
\]
Equivalently, \(\delta_{m+n}>\delta_m\delta_n\) for all \(m,n\ge1\). The cases
\(m=n=1\) (\(10>9\)) and \(m=1,n=2\) (\(33>30\)) hold. If true, no finite product code is
optimal at any product length, and \(\delta_n^{1/n}<\rho\) for every finite \(n\).

### 3.3 Balanced-marginal conjecture **[speculation]**

For every \(n\ge1\), there exists a maximum code \(S\subseteq G_n\) such that for every
coordinate \(i\in[n]\) and all \(j,k\in\mathbb Z/7\mathbb Z\),
\[
\Bigl|\#\{x\in S:x_i=j\}-\#\{x\in S:x_i=k\}\Bigr|\le1. \tag{3.4}
\]
This holds for \(n=1\) with \(S=\{0,2,4\}\) (counts \(1,0,1,0,1,0,0\)) and for \(n=2\)
with the explicit ten-point code in §4.1, whose first- and last-coordinate profiles are
both permutations of four \(1\)'s and three \(2\)'s. It is a strong finite-dimensional
balance statement and is directly testable by integer programming.

### 3.4 Linear-capacity threshold conjecture **[speculation]**

The random-subspace lower bound is sharp:
\[
r_{\rm lin}=\log_7\frac73,\qquad \Theta_{\rm lin}=\frac73. \tag{3.5}
\]
Since \(\Theta>\alpha_3^{1/3}\approx3.2075>\frac73\), this would give an exponential
separation between linear and nonlinear codes. The conjecture is that no non-random
subspace geometry can push the linear rate beyond the first-moment threshold.

### 3.5 Fractional-separation limit (proved identity)

For every \(m\ge2\), inequalities (2.7) hold, and therefore
\[
\lim_{m\to\infty}c^*(m)=\frac32. \tag{3.6}
\]
Together with \(\alpha_n\ge m\iff c(m)\le n\), this also gives
\[
\lim_{m\to\infty}\frac{\log m}{c(m)}=\log\Theta. \tag{3.7}
\]
Thus deterministic cyclic separation has logarithmic cost, while its natural
fractional relaxation has a finite limit \(3/2\); the integrality gap is not a small
rounding error but carries the entire capacity.

---

## 4. Three wild analogies and translations

### 4.1 Separating systems / coin-weighing with a seven-position circular outcome

**Dictionary.** Think of \(m\) items (messages) and \(n\) tests. In test \(i\), each item is
assigned one of seven cyclic positions \(\varphi_i(a)\in\mathbb Z_7\). A pair of items is
**certified distinct** by the test iff their positions differ by \(2\) or \(3\) modulo
\(7\); same or neighbouring positions do not certify. A test plan is an
\(m\times n\) matrix over \(\mathbb Z_7\) in which every pair of rows is certified by at
least one column. Then \(c(m)\) is the minimum number of tests, and a code of size \(m\) in
\(C_7^{\boxtimes n}\) is exactly a feasible matrix.
**Why this is a useful outside translation.** It is a separating/perfect-hash-family
problem with a *circular non-adjacency* relation rather than equality. Integer covering of
pairs is logarithmic in \(m\), whereas a fractional test plan can put weight \(3/2\) on
random maps into a triangle \(\{0,2,4\}\), so the fractional number of tests is bounded
while the integral number diverges. This gives a very concrete place to look for a
deterministic derandomization or an obstruction.
**Explicit testable witness.** The ten-point two-coordinate code whose points are
\[
(0,2),(0,4),(1,0),(2,3),(2,5),(3,1),(4,3),(4,5),(5,1),(6,6)
\]
gives the following \(10\times2\) test matrix:
\[
\begin{array}{c|cc}
a&\varphi_1(a)&\varphi_2(a)\\\hline
0&0&2\\
1&0&4\\
2&1&0\\
3&2&3\\
4&2&5\\
5&3&1\\
6&4&3\\
7&4&5\\
8&5&1\\
9&6&6
\end{array} \tag{4.1}
\]
Every pair of rows differs by cyclic distance at least \(2\) in at least one column. The
pack's \(\alpha_2=10\) says this is optimal for two tests; the pack's values imply
\(c(4)=\cdots=c(10)=2\) and \(c(11)=\cdots=c(33)=3\). One can test the dictionary by
asking whether a maximum \(33\)-point code gives a \(33\times3\) matrix with this circular
separation property. This is the object I would hand to a design theorist first.

### 4.2 Finite-field geometry: a radial cap avoiding central radii on short directions

**Dictionary.** Work affinely in \(\mathbb F_7^n\). For two points \(x\ne y\), the
projective direction \([x-y]\) is **short** when the line through \(0\) in that direction
meets \(B_n\setminus\{0\}\). Each short line then has exactly two points of \(B_n\),
\(\pm b_\ell\). The six nonzero scalars form three radius classes in
\(\mathbb F_7^\times/\{\pm1\}\), labelled \(1,2,3\). The rule
defining a code says: when the secant direction is short, the
radius class \(1\) is forbidden; radius classes \(2\) and \(3\) are allowed. When the
direction is long, every radius is allowed. So a code is a **radial cap**: an affine
point set whose secants avoid only the central radius on each short projective direction.
**Why it is wild but formal.** Ordinary finite-geometric caps forbid all secants in a
direction set, or all points on a quadratic hypersurface; here the forbidden set is a
small radial segment of each short line, while the same line becomes usable at doubled
or tripled displacement. The vectors \(B_n\) can be read as the \(\{\pm1,0\}\)-valued
directions, and \([x-y]\) forgets magnitude exactly in a controlled way.
**Testable entry points.** The profile \(\Pi(S)\) of §2.6 records the full secant
statistics. For \(n=2\), \(\mathrm{PG}(1,7)\) has eight directions, four short. The
ten-point code (4.1) uses all eight and has \(13\) short-direction pairs and \(32\)
long-direction pairs. A concrete finite computation is: enumerate all ten-point radial
caps in \(\mathbb F_7^2\) (or all images under affine and dihedral symmetries) and check
whether every one uses all eight directions and both allowed short radii. A second is to
ask for an analogue of a direction theorem for ordinary caps, but now with radius
classes. No claim is made here that such a theorem exists; this is exactly the kind of
translation that could either produce a finite lemma or expose a new obstruction.

### 4.3 Morse–Betti complexity of the independence complex

**Dictionary.** A code is a simplex of \(\operatorname{Ind}_n\); a maximum code is a
top-dimensional simplex; the independence polynomial \(Z_n(z)\) records the \(f\)-vector by
degree; \(Z_n(-1)\) is the Euler characteristic. An elementary collapse in a simplicial
complex pairs a free face with a facet, and a discrete Morse matching packages such
pairs; the unpaired cells are the critical cells from which homology is computed. One may
therefore think of the capacity question as: how large is the top-dimensional homology
of a sequence of \(7^{n}\)-vertex complexes built from a fixed local exclusion rule?
**Why this is a different world.** In Morse theory, the number of top-dimensional
critical cells is controlled by signed cancellations with lower Betti numbers. A
nontrivial top homology class cannot cancel, so it gives a lower bound on the number of
maximum faces: the top Betti number is the dimension of the kernel of the top boundary
map and is at most the number of top-dimensional simplices. It converts an
extremal-counting question into a homological vanishing question.
**Testable quantities.** For \(n=1\), the reduced Betti vector is
\((0,0,1)\) in degrees \(0,1,2\): the complex has the rational homology of \(S^2\), so the
largest codes are supported by genuine degree-\(2\) topology. For \(n=2\), the complex has
\(49\) vertices and its boundary matrices are sparse enough to compute ranks over a finite
field in principle. The homological capacity \(\mathsf h\) of §2.8 and the
top-degree quantity
\[
\mathsf h_{\rm top}=\limsup_{n\to\infty}
\bigl(\beta_{n,\alpha_n-1}\bigr)^{1/n} \tag{4.2}
\]
are then measurable invariants; comparing them with \(\Theta\) is a sharply stated
topological experiment. **[speculation]** A tempting outcome would be
\(\mathsf h_{\rm top}=\Theta\), but no evidence beyond the \(n=1\) computation is claimed.

---

## 5. Three “if I had a genie” requests

### 5.1 The negative-spectral-load certificate

I would ask for an explicit sequence of functionals \(\mathcal O_n\) defined only from
the Fourier data \((|\widehat{1_S}(k)|^2)_{k\in G_n}\), the signs of the eigenvalues
\(m(k)\), and \(|S|\), with the following property: \(\mathcal O_n(S)\ge0\) for every code
\(S\subseteq G_n\), while \(\mathcal O_n(S)<0\) for every \(0\)-\(1\) set whose size is at
least \((\vartheta_7-\varepsilon)^n\) for some fixed \(\varepsilon>0\). Equivalently, a
manifestly nonnegative expression in the \(p_S(k)\) and \(m(k)\) that forbids spectral
measures with average \(1\) and exponential mass above a lower rate. This is the
missing theorem-shape for the Fourier restatement: not merely another upper-bound
inequality on \(\alpha_n\), but a certificate that turns the exact identity
\(\mathbb E_{p_S}[m]=1+2e(S)/|S|\) into a strict exponential obstruction. If the
opposite (equality) holds, I would want the matching sequence of codes and spectral
measures saturating it, so the same object decides the problem either way.

### 5.2 A perfect cyclic separating system

I would ask for a strongly explicit family of matrices
\(H^{(m)}\in(\mathbb Z/7\mathbb Z)^{m\times c(m)}\) whose number of columns satisfies
\[
c(m)=\frac{\log m}{\log\Theta}+O(1),
\]
together with an independently checkable lower-bound certificate for every \(m\).
The object to possess is a **deterministic derandomization of the \(3/2\)-weighted
fractional test plan** into an optimal integral cyclic separating system: a finite
combinatorial design whose inverse staircase recovers \(\Theta\). In particular I would
want the next few exact values around the first uncomputed thresholds, starting with
\(c(34)\), as a consistency check on any proposed construction. This is the lower-bound
side of the problem, but as a concrete object rather than an asymptotic phrase.

### 5.3 A homological theta function

I would ask for a multiplicative invariant \(\mathcal H_n\), computed from
\(\operatorname{Ind}_n\) or from a controlled filtered cubical complex, which satisfies
\[
\alpha_n\le\mathcal H_n,\qquad
\mathcal H_{m+n}\le\mathcal H_m\mathcal H_n,
\qquad
\limsup_{n\to\infty}\mathcal H_n^{1/n}<\vartheta_7. \tag{5.1}
\]
A **homological theta** of this kind would prove \(\Theta<\vartheta_7\) by purely
topological tensor multiplicativity, without needing an explicit description of all codes.
If no such strict bound exists, the genie’s alternative gift should be an explicit
top-dimensional homology class in \(\operatorname{Ind}_n\) for infinitely many \(n\)
whose count has root at least \(\Theta-\eta\), or a rank formula expressing
\(\alpha_n\) as the rank of a small matrix natural under tensor products. Either
outcome would turn the Betti profile from a measurement into a proof mechanism.
