# Inventor B — Round 0 clean-room note on Θ(C₇)

**Conventions.** Work in \(G_n=(\mathbb Z/7\mathbb Z)^n\). Put
\[
D_n=\{0,\pm1\}^n,\qquad Q_n=\{0,1\}^n.
\]
Since \(Q_n-Q_n=D_n\), the two cubes are dual in the difference-set sense. For \(x\in\mathbb Z/7\mathbb Z\), let \(|x|_7=\min\{x,7-x\}\), and for words let
\[
d_n(x,y)=\max_i |x_i-y_i|_7,\qquad |x|_{\infty,7}=d_n(x,0).
\]
A code is a subset \(C\subseteq G_n\) such that \(d_n(x,y)\ge2\) for all distinct \(x,y\in C\). Equivalently
\[
(C-C)\cap D_n=\{0\}.
\]
Write \(\alpha_n=\alpha(C_7^{\boxtimes n})\) and
\[
\Theta=\Theta(C_7)=\lim_{n\to\infty}\alpha_n^{1/n}=\sup_{n\ge1}\alpha_n^{1/n},\qquad
\theta=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}\approx3.3176672073940954.
\]
All arithmetic on coordinates is modulo \(7\). Numerical values below are decimal illustrations, not replacements for definitions.

---

## 1. Ten restatements of the problem

### 1.1 Spectral / orthonormal-vector restatement

Let \(\mathcal U\) be the set of pairs \((u,h)\) where \(u_0,\dots,u_6\) and \(h\) are unit vectors and \(u_i\perp u_j\) whenever \(i-j\notin\{0,\pm1\}\). Lovász's minimax quantity is
\[
\theta=\min_{(u,h)\in\mathcal U}\ \max_{i\in\mathbb Z_7}|\langle u_i,h\rangle|^{-2}.
\]
For a word \(x\in G_n\), tensor the one-coordinate vectors: \(u_x=u_{x_1}\otimes\cdots\otimes u_{x_n}\), with handle \(h_n=h^{\otimes n}\). Distinct nonadjacent vertices have orthogonal tensors, so for a code \(C\), the vectors \(\{u_c:c\in C\}\) are orthonormal. Bessel gives
\[
|C|\min_{x\in G_n}\prod_i|\langle u_{x_i},h\rangle|^2\le1,
\]
and optimizing gives \(|C|\le\theta^n\). Thus the problem is the following sharpening question: is the orthonormal-representation ceiling asymptotically attained?

**Restatement 1.** Determine whether
\[
\forall\varepsilon>0\ \exists N\ \forall n\ge N\ \exists C_n\subseteq G_n:\quad C_n\text{ is a code and }|C_n|\ge(\theta-\varepsilon)^n.
\]
An affirmative answer is exactly \(\Theta=\theta\); a negative answer is \(\Theta<\theta\).

### 1.2 Geometric restatement: toroidal nonattacking kings

Put the toroidal Chebyshev metric \(d_n\) on \((\mathbb R/7\mathbb Z)^n\) restricted to integer points. A code is a set of points with pairwise toroidal Chebyshev distance at least \(2\). Equivalently, place kings on the \(7\times\cdots\times7\) torus so that no two are equal or adjacent in every coordinate. Then \(\alpha_n\) is the maximum number of such points, and \(\Theta\) is their exponential packing rate.

For \(n=2\), the following ten points are a code:
\[
\{(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)\},
\]
so \(\alpha_2=10\) is the maximum number of nonattacking toroidal kings on this board.

### 1.3 Combinatorial restatement: disjoint translates of a unit cube

Associate to \(x\in G_n\) the discrete \(2^n\)-point cube
\[
E_x=x+Q_n=\{x+e:e\in Q_n\}.
\]
For distinct \(x,y\),
\[
E_x\cap E_y\ne\varnothing
\iff y-x\in Q_n-Q_n=D_n
\iff d_n(x,y)\le1.
\]
Hence a code is exactly a family \(\{E_x:x\in C\}\) of pairwise disjoint translates of \(Q_n\) in the finite torus \(G_n\). The volume bound is immediate:
\[
|C|\,2^n\le7^n,\qquad \alpha_n\le(7/2)^n.
\]
The question \(\Theta\stackrel{?}{=}\theta\) is therefore a sharp small-cube packing question: how much of the volume can be packed asymptotically, and how far below \(7/2\) is the best exponential packing rate?

### 1.4 Additive / group-ring restatement: difference avoidance and autocorrelation

For \(C\subseteq G_n\), define its difference multiplicity
\[
R_C(t)=|C\cap(C+t)|=\#\{(c,c')\in C^2:c-c'=t\}.
\]
Then
\[
C\text{ is a code}\iff R_C(t)=0\text{ for every }t\in D_n\setminus\{0\},
\qquad R_C(0)=|C|.
\]
Equivalently, with \(P_C(X)=\sum_{c\in C}X^c\) in the group ring
\(\mathbb Z[X_0,\dots,X_{n-1}]/(X_i^7-1)\), the coefficient of \(X^t\) in
\(P_C(X)P_C(X^{-1})\) is \(R_C(t)\). Thus the problem is to maximize the cardinality of a \(0\)-\(1\) group-ring element whose autocorrelation has support disjoint from the small cube \(D_n\setminus\{0\}\).

### 1.5 Probabilistic / zero-error information restatement

Consider a memoryless channel with input and output alphabet \(\mathbb Z_7\) where input \(x\) can produce exactly the output pair \(\{x,x+1\}\). For \(n\) independent uses, input word \(x\in G_n\) can produce any output in the subcube \(x+Q_n\). Two inputs \(x,y\) are confusable in a block exactly when their output subcubes intersect, i.e. when \(y-x\in D_n\).

Thus a block code of zero error is exactly a set of inputs whose subcubes are pairwise disjoint: it is a code in the sense above. The blocklength-\(n\) problem has \(\alpha_n\) messages, so the Shannon zero-error capacity in bits is
\[
C_0(C_7)=\lim_{n\to\infty}\frac1n\log_2\alpha_n=\log_2\Theta(C_7).
\]
The question is to compute this zero-error capacity, or at least decide whether it equals \(\log_2\theta\).

### 1.6 Fourier / harmonic restatement

Let \(\omega=e^{2\pi i/7}\), and for \(C\subseteq G_n\) put
\[
\widehat{1_C}(k)=\sum_{x\in C}\omega^{-k\cdot x},\qquad
p_C(k)=\frac{|\widehat{1_C}(k)|^2}{7^n|C|}.
\]
Then \(p_C\) is a probability distribution on the dual group \(G_n\), and Fourier inversion gives for every \(t\in G_n\)
\[
\sum_{k\in G_n}p_C(k)\omega^{k\cdot t}
 =\frac{R_C(-t)}{|C|}.
\]
Consequently
\[
C\text{ is a code}\iff
\sum_{k\in G_n}p_C(k)\omega^{k\cdot t}=0
\quad\text{for every }t\in D_n\setminus\{0\}.
\]
The problem becomes: how concentrated can a probability distribution \(p_C\) arising from a \(0\)-\(1\) indicator be while its Fourier transform is prescribed to vanish on the small cube?

### 1.7 Algorithmic restatement: a sparse \(0\)-\(1\) linear program

Introduce a binary variable \(z_x\in\{0,1\}\) for every \(x\in G_n\). Then
\[
\alpha_n=\max\Bigl\{\sum_{x\in G_n}z_x:
\sum_{q\in Q_n}z_{y-q}\le1\ \ \forall y\in G_n,\quad z_x\in\{0,1\}\Bigr\}.
\]
Indeed, the left side of a constraint counts how many selected cubes \(x+Q_n\) cover \(y\). The linear-programming relaxation (drop integrality) has the feasible uniform point \(z_x=2^{-n}\), with objective \((7/2)^n\); it is in fact optimal by the uniform dual point \(y_x=2^{-n}\). Thus the exact capacity is the exponential rate at which this particular \(0\)-\(1\) packing problem loses against its LP relaxation.

### 1.8 Logical / separating-coordinate restatement

For an integer \(M\ge1\), let \(\operatorname{sep}_7(M)\) be the least \(n\ge0\) for which there exist functions
\(f_1,\dots,f_n:[M]\to\mathbb Z_7\) such that
\[
\forall p\ne q\in[M]\ \exists i\in\{1,\dots,n\}:\quad
|f_i(p)-f_i(q)|_7\ge2.
\]
(For \(M=1\), \(\operatorname{sep}_7(1)=0\).) A family witnessing \(\operatorname{sep}_7(M)\le n\) is the same thing as a code \(C=\{ (f_1(p),\dots,f_n(p)):p\in[M]\}\) of size \(M\). Hence
\[
\alpha_n\ge M\iff \operatorname{sep}_7(M)\le n,
\qquad
\Theta=\sup_{M\ge2}M^{1/\operatorname{sep}_7(M)}.
\]
In logical form: minimize the number of \(\mathbb Z_7\)-valued coordinates needed to separate every pair of \(M\) objects by a distance-\(\ge2\) symbol in at least one coordinate.

### 1.9 Finite-state / graph-homomorphism restatement

Slice a code in \(G_{m+n}\) according to its first \(m\) coordinates. For \(u\in G_m\), let
\[
A_u=\{v\in G_n:(u,v)\in C\}
\]
be the fiber over \(u\). Each \(A_u\) is an independent set in \(C_7^{\boxtimes n}\). Whenever \(u-v\in D_m\setminus\{0\}\), no \(a\in A_u\) and \(b\in A_v\) can satisfy \(a-b\in D_n\), since then \((u,a)\) and \((v,b)\) would be adjacent. Conversely any assignment of subsets \(A_u\subseteq G_n\) satisfying these conditions gives a code. Therefore
\[
\alpha_{m+n}=
\max\Bigl\{\sum_{u\in G_m}|A_u|:\
A_u\subseteq G_n,\quad
(A_u-A_u)\cap D_n=\{0\},\quad
(A_u-A_v)\cap D_n=\varnothing
\ \text{for }u-v\in D_m\setminus\{0\}
\Bigr\}.
\]
This makes the multi-dimensional packing problem a weighted graph-homomorphism problem; the target graph is made explicit in §2.4.

### 1.10 Statistical-mechanical restatement

Treat a code as a packing configuration of hard \(2\)-cubes and introduce a fugacity \(z>0\):
\[
Z_n(z)=\sum_{C\subseteq G_n,\ C\text{ code}}z^{|C|}.
\]
Products of codes show \(Z_{m+n}(z)\ge Z_m(z)Z_n(z)\), so the pressure
\[
p(z)=\lim_{n\to\infty}\frac1n\log Z_n(z)
\]
exists. At zero temperature,
\[
\alpha_n=\lim_{z\to\infty}\frac{\log Z_n(z)}{\log z},
\]
and \(\Theta\) is the exponential growth rate of these ground-state occupancies. The question is whether the zero-temperature packing density is governed by the spectral ceiling \(\theta\) or by a strictly smaller limiting free energy per dimension.

---

## 2. Ten definitions, objects, and invariants

### 2.1 Toroidal \(2\)-cube hypergraph \(\mathcal K_n\) and packing gap \(\gamma_n\)

Let \(\mathcal K_n\) be the hypergraph with vertex set \(G_n\) and edge set \(\{x+Q_n:x\in G_n\}\). Call a set of hyperedges a matching if they are pairwise disjoint. Then the matching number is
\[
\nu(\mathcal K_n)=\alpha_n.
\]
Let \(\nu^*(\mathcal K_n)\) denote the fractional matching number:
\[
\nu^*(\mathcal K_n)=\max\Bigl\{\sum_{x\in G_n}w_x:
w_x\ge0,\ \sum_{q\in Q_n}w_{y-q}\le1\ \forall y\Bigr\}.
\]
Since every point lies in exactly \(2^n\) cubes, \(w_x=2^{-n}\) is feasible and has value \((7/2)^n\); the uniform dual certificate \(y_x=2^{-n}\) shows this is optimal. Hence
\[
\nu^*(\mathcal K_n)=(7/2)^n.
\]
Define the (multiplicative) packing gap
\[
\gamma_n=\frac{\nu^*(\mathcal K_n)}{\nu(\mathcal K_n)}
=\frac{(7/2)^n}{\alpha_n}\ge1.
\]
First property:
\[
|C|\,2^n\le7^n\Longrightarrow \Theta=\frac{7/2}{\lim_{n\to\infty}\gamma_n^{1/n}},
\qquad
1\le\lim_{n\to\infty}\gamma_n^{1/n}\le\frac76.
\]
Small example: \(n=1\), \(\mathcal K_1\) is the edge set of the \(7\)-cycle; the maximum matching has \(3\) edges and the fractional optimum is \(7/2\), so \(\gamma_1=7/6\approx1.1667\). First question: is the gap \(\gamma_n\) produced by a “local” finite obstruction, or does \(\gamma_n^{1/n}\) require genuinely growing state?

### 2.2 Relative anticode volume \(A(C)\)

For a code \(C\subseteq G_n\), define its family of admissible anticodes and its relative anticode volume by
\[
\mathfrak A(C)=\{A\subseteq G_n:(C-C)\cap(A-A)=\{0\}\},
\qquad
A(C)=\max_{A\in\mathfrak A(C)}|A|.
\]
(The set \(A=\varnothing\) is allowed in the family if desired; the maximum is over nonempty \(A\).) If \(A\in\mathfrak A(C)\), the addition map
\[
C\times A\longrightarrow G_n,\qquad(c,a)\longmapsto c+a
\]
is injective: \(c+a=c'+a'\) gives \(c-c'=a'-a\in(C-C)\cap(A-A)=\{0\}\). Therefore
\[
|C|\,A(C)\le7^n.
\]
For every code, \(Q_n\in\mathfrak A(C)\), because \(Q_n-Q_n=D_n\) and \(C-C\) meets \(D_n\) only at \(0\). Hence
\[
A(C)\ge2^n,\qquad |C|\le\frac{7^n}{A(C)}\le(7/2)^n.
\]
Small example: \(n=1\), \(C=\{0,2,4\}\). Then \(C-C=\{0,2,3,4,5\}\), so \(A-A\subseteq\{0,\pm1\}\); any such \(A\) has size at most \(2\), and \(A=\{0,1\}\) works. Thus \(A(C)=2\), and \(3\cdot2\le7\). First question: can a large code have \(A(C)>2^n\), and if so does the excess produce an upper bound sharper than \(7/2\)? The product code suggests cube-shaped anticodes may already be extremal (see §3.4).

### 2.3 Saturation shadow \(\mathcal N^+(C)\) and slack \(s(C)\)

Define the closed neighborhood and the free-word slack of a code \(C\) by
\[
\mathcal N^+(C)=C+D_n=\bigcup_{c\in C}(c+D_n),\qquad
s(C)=7^n-|\mathcal N^+(C)|.
\]
A word \(x\notin C\) can be adjoined to \(C\) while keeping it a code exactly when \(x\notin\mathcal N^+(C)\). Indeed, that condition says \(x-c\notin D_n\) for every \(c\in C\), so \(x\) is neither equal nor adjacent to a codeword. Thus
\[
s(C)=|\{x\in G_n:C\cup\{x\}\text{ is a code}\}|,
\]
and \(C\) is maximal precisely when \(s(C)=0\). For \(n=1\) and \(C=\{0,2\}\), one has
\[
\mathcal N^+(C)=\{6,0,1,2,3\},\qquad s(C)=2,
\]
with free words \(4,5\). For \(C=\{0,2,4\}\), \(\mathcal N^+(C)=\mathbb Z_7\) and \(s(C)=0\). First question: among all codes of cardinality \(k\), determine the isoperimetric profile
\[
I_n(k)=\min\{|\mathcal N^+(C)|:|C|=k,\ C\text{ a code}\};
\]
this shadow profile is another exact rephrasing of the packing problem, and its smallest-\(k\) behavior controls how maximal codes can be grown.

### 2.4 Block-compatibility graph \(\mathsf X_n\)

Let \(\mathscr I_n\) be the family of all independent subsets of \(C_7^{\boxtimes n}\) (including \(\varnothing\)). For \(A,B\in\mathscr I_n\), define
\[
A\perp_n B\quad\Longleftrightarrow\quad
\forall a\in A,\ \forall b\in B:\ a-b\notin D_n.
\]
Notice that \(A\perp_n A\) holds only for \(A=\varnothing\), and that \(A\perp_n B\) implies \(A\cap B=\varnothing\) when \(A,B\ne\varnothing\). Let \(\mathsf X_n\) be the graph with vertex set \(\mathscr I_n\), an edge between \(A,B\) when \(A\perp_nB\), and a loop at \(\varnothing\).

Then for all \(m,n\ge1\),
\[
\alpha_{m+n}=
\max_{\substack{\varphi:G_m\to V(\mathsf X_n)\\\varphi\text{ a graph homomorphism}}}
\ \sum_{u\in G_m}|\varphi(u)|.
\]
Here the source graph is \(C_7^{\boxtimes m}\); a map is a homomorphism in the looped-graph sense. This is the exact slicing identity of §1.9 in graph language. For \(m=n=1\), \(\mathsf X_1\) has \(29\) vertices (the independent sets of a \(7\)-cycle), weighted by their sizes; the maximum weight of a \(7\)-cycle labeling by pairwise-compatible consecutive states is \(\alpha_2=10\), with the ten-point configuration of §1.2 as a witness. First question: can \(\mathsf X_n\), or its weighted-homomorphism problem, be compressed by a symmetry/lumping into a much smaller exact state graph? The hierarchy \(\mathsf X_1,\mathsf X_2,\dots\) is a finite-state presentation of the capacity problem.

### 2.5 \(C_7\)-separation dimension \(\operatorname{sep}_7(M)\)

For \(M\ge1\), let \(\operatorname{sep}_7(M)\) be the least \(n\ge0\) for which there exist maps \(f_1,\dots,f_n:[M]\to\mathbb Z_7\) such that
\[
\forall p\ne q\in[M]\quad \exists i:\ |f_i(p)-f_i(q)|_7\ge2.
\]
This is the minimum number of \(7\)-symbol coordinates that retain a guaranteed non-neighbor difference between every pair of \(M\) objects. First properties:
\[
M\le\alpha_n\iff \operatorname{sep}_7(M)\le n,
\qquad
\Theta=\sup_{M\ge2}M^{1/\operatorname{sep}_7(M)}.
\]
Small examples: \(\operatorname{sep}_7(3)=1\), via the images \(0,2,4\in\mathbb Z_7\), while \(\operatorname{sep}_7(4)=2\): one coordinate cannot separate four objects because \(\alpha_1=3\), and the four words \((0,0),(0,2),(2,0),(2,2)\) separate four objects in two coordinates. First question: estimate the inverse function \(\operatorname{sep}_7(M)\) beyond the elementary bounds; it is the “sketch length” needed for \(C_7\)-distance separation.

### 2.6 Signed-sum-free column sequence and linear defect \(d_7(n)\)

Let \(\mathbb F_7^r\) be the \(r\)-dimensional vector space over \(\mathbb F_7\). A sequence
\[
a=(a_1,\dots,a_n)\in(\mathbb F_7^r)^n
\]
is \(\{0,\pm1\}\)-dissociated if
\[
\sum_{i=1}^n\varepsilon_i a_i=0,\quad \varepsilon_i\in\{-1,0,1\}
\quad\Longrightarrow\quad \varepsilon_1=\cdots=\varepsilon_n=0.
\]
Let
\[
d_7(n)=\min\{r\ge1:\text{there exists a }\{0,\pm1\}\text{-dissociated sequence of length }n\text{ in }\mathbb F_7^r\}.
\]
Equivalently, for \(a\) minimal, the linear code
\[
H(a)=\Bigl\{x\in\mathbb F_7^n:\sum_{i=1}^n x_i a_i=0\Bigr\}
\]
has dimension \(n-d_7(n)\) and contains no nonzero word of \(D_n\): a nonzero \(x\in H(a)\cap D_n\) would be a forbidden signed relation. Hence
\[
\alpha_n\ge7^{\,n-d_7(n)},\qquad
\Lambda_{\mathrm{lin}}(C_7):=\sup_{n\ge1}7^{\,1-d_7(n)/n}\le\Theta.
\]
Small examples: \(d_7(1)=1\); \(d_7(2)=1\), because \(1,2\in\mathbb F_7^1\) are dissociated (the only candidate relation \(1+\varepsilon\cdot2=0\) is impossible for \(\varepsilon\in\{\pm1\}\)), giving the linear code \(\{(x,y):x+2y=0\}\) of size \(7\) in \(G_2\); and \(d_7(3)\le2\), using the columns \((1,0),(0,1),(1,2)\in\mathbb F_7^2\). First question: determine \(\lim d_7(n)/n\) and the linear-code capacity \(\Lambda_{\mathrm{lin}}\); they are concrete algebraic lower-bound invariants for \(\Theta\).

### 2.7 Fourier cube-silent spectrum \(\mathcal P_n\)

With \(\omega=e^{2\pi i/7}\), define
\[
\mathcal P_n=\Bigl\{p:G_n\to[0,1]:
\sum_k p(k)=1,\quad
\sum_k p(k)\omega^{k\cdot t}=0
\ \ \forall t\in D_n\setminus\{0\}\Bigr\}.
\]
The Fourier inversion in §1.6 shows that every code \(C\subseteq G_n\) produces
\[
p_C(k)=\frac{|\widehat{1_C}(k)|^2}{7^n|C|}\in\mathcal P_n.
\]
The map \(p\mapsto g_p(t)=\sum_kp(k)\omega^{k\cdot t}\) identifies \(\mathcal P_n\) with positive-definite functions \(g\) on \(G_n\) satisfying \(g(0)=1\) and \(g(t)=0\) on \(D_n\setminus\{0\}\). Small example: for \(n=1\) and \(C=\{0,2,4\}\), \(p_C(0)=3/7\) and, in the order \(k=0,\dots,6\),
\[
p_C\approx(0.428571,\ 0.014666,\ 0.030624,\ 0.240425,\ 0.240425,\ 0.030624,\ 0.014666).
\]
First question: characterize the subset \(\{p_C:C\text{ a code}\}\subseteq\mathcal P_n\); optimizing linear functionals over the full polytope \(\mathcal P_n\) is the spectral/positive-definite relaxation, whereas \(p_C\) carries the extra nonlinear information of being an autocorrelation spectrum.

### 2.8 Coordinate information rent \(R(C)\)

Let \(X\) be uniform on a code \(C\subseteq G_n\), and write \(X=(X_1,\dots,X_n)\). Use logarithms base \(7\), and define
\[
R(C)=\sum_{i=1}^n H_7(X_i)-H_7(X)
=\sum_{i=1}^n H_7(X_i)-\log_7|C|.
\]
This is the total correlation (multi-information) of the coordinate marginals, equivalently
\[
R(C)=D_{\mathrm{KL}}\!\left(\mathrm{Law}(X)\;\Big\|\;\bigotimes_{i=1}^n\mathrm{Law}(X_i)\right).
\]
First properties: \(R(C)\ge0\); \(R(C)=0\) if and only if \(C\) is a Cartesian product \(\prod_i\pi_i(C)\), and then each \(\pi_i(C)\) must be an independent set of \(C_7\) with size at most \(3\), so
\[
R(C)=0\Longrightarrow |C|\le3^n.
\]
For the product code \(C=\{0,2,4\}^n\), \(R(C)=0\). For the ten-point \(n=2\) code listed in §1.2, each coordinate has symbol-count multiset \(\{2,2,2,1,1,1,1\}\); hence \(H_7(X_1)=H_7(X_2)\approx0.96957\), \(\log_7 10\approx1.18329\), and
\[
R(C)\approx2(0.96957)-1.18329=0.75585.
\]
First question: how much rent must a code pay for exceeding the product rate \(3^n\)? Is there a universal lower bound \(R(C)\ge f(|C|/3^n)\)? This is a quantitative version of “non-product structure is the source of extra capacity.”

### 2.9 Maximal-triple box collision \(\kappa(C)\)

The seven maximal independent triples of \(C_7\) are
\[
A_t=t+\{0,2,4\}=\{t,t+2,t+4\},\qquad t\in\mathbb Z_7.
\]
Indeed, the cyclic gaps of an independent \(3\)-subset of a \(7\)-cycle are a permutation of \((2,2,3)\), hence every such triple is a translate of \(\{0,2,4\}\). For \(t=(t_1,\dots,t_n)\in G_n\), put
\[
B_t=A_{t_1}\times\cdots\times A_{t_n}.
\]
Each \(B_t\) is an independent set of size \(3^n\) in \(C_7^{\boxtimes n}\). For a code \(C\) define
\[
M_C(t)=|C\cap B_t|,\qquad
Q_C(t)=\frac{M_C(t)}{3^n|C|},\qquad
\kappa(C)=7^n\sum_{t\in G_n}Q_C(t)^2.
\]
Since each symbol \(x_i\) belongs to exactly three of the triples \(A_t\), every codeword belongs to exactly \(3^n\) boxes \(B_t\). Therefore
\[
\sum_{t\in G_n}M_C(t)=3^n|C|,\qquad \sum_tQ_C(t)=1.
\]
By Cauchy–Schwarz, \(\kappa(C)\ge1\) (uniformity over the \(7^n\) boxes), and \(\kappa(C)\le7^n\). For \(n=1\), \(C=A_0=\{0,2,4\}\) gives
\[
(M_C(0),\dots,M_C(6))=(3,0,2,1,1,2,0),
\]
so
\[
\kappa(C)=7\cdot\frac{3^2+2^2+1^2+1^2+2^2}{9^2}
=\frac{133}{81}\approx1.642.
\]
For the product \(A_0^n\), \(\kappa(A_0^n)=(133/81)^n\). First question: do maximum codes delocalize over the maximal-triple boxes (\(\kappa\) near \(1\)), or are they forced to concentrate? Does \(\kappa(C)\) give a new finite-dimensional relaxation of the packing problem?

### 2.10 Lovász Bessel defect \(\delta(C)\) and handle-leak projector

The theta value has a concrete \(5\)-dimensional orthonormal representation. Let
\[
a=\theta^{-1/2},
\]
and let \(b,c>0\) be the positive solution of
\[
a^2+b^2+c^2=1,\qquad
a^2+b^2\cos\frac{4\pi}{7}+c^2\cos\frac{8\pi}{7}=0,\qquad
a^2+b^2\cos\frac{6\pi}{7}+c^2\cos\frac{12\pi}{7}=0.
\]
Numerically,
\[
a^2\approx0.3014166092,\qquad b^2\approx0.4834347062,\qquad c^2\approx0.2151486847.
\]
For \(x\in\mathbb Z_7\), set
\[
u_x=\left(a,\ b\cos\frac{2\pi x}{7},\ b\sin\frac{2\pi x}{7},\
c\cos\frac{4\pi x}{7},\ c\sin\frac{4\pi x}{7}\right)\in\mathbb R^5,
\qquad h=(1,0,0,0,0).
\]
Then \(\|u_x\|=\|h\|=1\), \(\langle u_x,h\rangle=a\), and
\[
\langle u_x,u_y\rangle
=a^2+b^2\cos\frac{2\pi(x-y)}7+c^2\cos\frac{4\pi(x-y)}7
=\begin{cases}
1,&x=y,\\
\approx0.554958,&x-y=\pm1,\\
0,&x-y\in\{\pm2,\pm3\}.
\end{cases}
\]
For \(n\ge1\), let \(U_x=u_{x_1}\otimes\cdots\otimes u_{x_n}\in(\mathbb R^5)^{\otimes n}\) and \(H_n=h^{\otimes n}\). If \(C\subseteq G_n\) is a code, then \(\{U_c:c\in C\}\) is orthonormal and
\[
|\langle U_c,H_n\rangle|^2=a^{2n}=\theta^{-n}\qquad(c\in C).
\]
Let \(P_C=\sum_{c\in C}|U_c\rangle\langle U_c|\). Define the Bessel defect (handle leak)
\[
\delta(C)=1-\|P_CH_n\|^2=1-\sum_{c\in C}|\langle U_c,H_n\rangle|^2
=1-\frac{|C|}{\theta^n}.
\]
Bessel's inequality is exactly \(\delta(C)\ge0\). For nonempty codes, \(0\le\delta(C)<1\). Put \(\delta_n=1-\alpha_n/\theta^n\). Small maximum-code values are
\[
\delta_1=1-\frac3\theta\approx0.095750,\qquad
\delta_2=1-\frac{10}{\theta^2}\approx0.091480,\qquad
\delta_3=1-\frac{33}{\theta^3}\approx0.096318.
\]
First question: does \(\inf_{n\ge1}\delta_n=0\)? If \(\Theta=\theta\) this could hold if convergence is fast enough, but it is stronger than \(\Theta=\theta\): \(\delta_n\not\to0\) is compatible with the root \(\alpha_n^{1/n}\) tending to \(\theta\). Conversely, if \(\Theta<\theta\), then \(\delta_n\to1\) exponentially.

---

## 3. Five conjectures and identities

### 3.1 Exact slicing identity

For all integers \(m,n\ge1\),
\[
\alpha_{m+n}=
\max\Bigl\{\sum_{u\in G_m}|A_u|:\
A_u\subseteq G_n,\quad (A_u-A_u)\cap D_n=\{0\}\ \forall u,\quad
(A_u-A_v)\cap D_n=\varnothing\ \text{when }u-v\in D_m\setminus\{0\}
\Bigr\}.
\]
This is an identity (the proof is the fiber decomposition of §1.9), not a conjecture. It makes the compatibility graph \(\mathsf X_n\) of §2.4 an exact, rather than relaxed, reformulation.

### 3.2 Bessel non-vanishing conjecture (speculative)

\[
\exists c>0\ \forall N\ge1\ \exists n\ge N:\qquad \alpha_n\ge c\,\theta^n.
\]
Equivalently, \(\limsup_{n\to\infty}\alpha_n/\theta^n>0\). This is stronger than \(\Theta=\theta\): it requires the normalized Bessel handle weight not to decay to \(0\) along a subsequence. It is consistent with the small values \(\alpha_n/\theta^n\approx0.904,0.909,0.904\) for \(n=1,2,3\).

### 3.3 Linear dissociation conjecture (speculative)

\[
\lim_{n\to\infty}\frac{d_7(n)}{n}=1-\log_7\theta.
\]
The inequality \(d_7(n)/n\ge1-\log_7\theta\) follows from \(7^{\,n-d_7(n)}\le\alpha_n\le\theta^n\). Equality would say that linear codes over \(\mathbb F_7\) already attain the Lovász ceiling, hence \(\Lambda_{\mathrm{lin}}(C_7)=\theta\) and in particular \(\Theta=\theta\).

### 3.4 Anticode-rigidity conjecture for the product code (speculative)

Let \(A_0=\{0,2,4\}\). For every \(n\ge1\),
\[
\max\bigl\{|A|:A\subseteq G_n,\ (A-A)\cap(A_0^n-A_0^n)=\{0\}\bigr\}=2^n.
\]
Because \(A_0^n-A_0^n=\{0,\pm2,\pm3\}^n\), this says that a subset \(A\subseteq G_n\) such that every nonzero difference \(a-a'\) has at least one coordinate equal to \(\pm1\) has size at most \(2^n\). The statement is immediate for \(n=1\) and agrees with a direct check for \(n=2\); the all-\(n\) assertion is the speculation. If true, cube-shaped anticodes are volume-extremal for every product code.

### 3.5 Rent-advantage inequality (speculative)

For every \(n\ge1\) and every code \(C\subseteq G_n\),
\[
R(C)\ge\log_7\frac{|C|}{3^n},
\qquad\text{equivalently}\qquad
\log_7|C|\le n\log_7 3+R(C),
\]
where \(R(C)\) is the base-\(7\) coordinate information rent of §2.8. The inequality is trivial for \(|C|\le3^n\) and is an equality for the product code \(C=\{0,2,4\}^n\), since both sides are then \(0\). It is speculative for \(|C|>3^n\); the ten-point \(n=2\) code satisfies it with slack \(0.75585-\log_7(10/9)\approx0.702\).

---

## 4. Three wild analogies/translations from outside graph capacity

### 4.1 Statistical mechanics: hard \(2\)-cubes above close packing

**Translation.** Regard \(G_n\) as a toroidal box and \(Q_n\) as a hard cube of volume \(2^n\). A code is a hard-cube packing; in the grand-canonical ensemble the fugacity is \(z>0\), the partition function is
\[
Z_n(z)=\sum_{C\text{ code}}z^{|C|},
\]
and the pressure per dimension is \(p(z)=\lim_{n\to\infty}n^{-1}\log Z_n(z)\). The zero-temperature ground-state occupation is \(\alpha_n\), and the ground-state entropy per dimension is
\[
s_n=\frac1n\log\mathfrak g_n,\qquad
\mathfrak g_n=\#\{C:C\text{ is a code of size }\alpha_n\}.
\]
The low-temperature expansion has the exact finite-volume form
\[
\log Z_n(z)=\alpha_n\log z+\log\mathfrak g_n+O(z^{-1})\qquad(z\to\infty).
\]
**Why it is wild but testable.** This says the capacity question is a zero-temperature phase question for a packing model whose obvious “crystal” is the product \(A_0^n\) of maximal independent triples, of size \(3^n\) and cube-coverage density \((6/7)^n\). But already \(\alpha_2=10>3^2\), so the ground state is not the naive product crystal at \(n=2\). Concrete tests: enumerate \(\mathfrak g_n\) and the maximum packings for \(n=1,2,3\); fit \(s_n\); compare the exact pressure at large \(z\) with \(\alpha_n\log z\). A useful structural question is whether maximum packings are entropically ordered (subexponential \(\mathfrak g_n\)) or disordered (exponential \(\mathfrak g_n\)).

### 4.2 Quantum information: an orthogonal product-state dictionary with a product vacuum

**Translation.** Use the five-dimensional unit vectors \(u_x\) and handle \(h\) of §2.10. Each coordinate is one of seven rays \(\{u_0,\dots,u_6\}\). A word \(x\in G_n\) corresponds to the product state
\[
|U_x\rangle=|u_{x_1}\rangle\otimes\cdots\otimes|u_{x_n}\rangle,
\qquad H_n=|h\rangle^{\otimes n}.
\]
Nonadjacent words give orthogonal product states; a code is a set of pairwise orthogonal states drawn from the seven-ray product dictionary, and each has vacuum amplitude \(\theta^{-n/2}\) along \(H_n\). Bessel's inequality says the total vacuum weight of any such orthogonal set is at most \(1\). Thus
\[
\omega_n:=\max_{\substack{C\subseteq G_n\text{ code}}}
\sum_{c\in C}|\langle U_c,H_n\rangle|^2
=\frac{\alpha_n}{\theta^n}.
\]
**Why it is wild but testable.** The problem becomes a quantum-information extremal question: how much weight can a \(H_n\)-aligned, dictionary-restricted orthogonal product ensemble carry? The dictionary restriction is essential: if one relaxes the states \(U_c\) to arbitrary product states in \((\mathbb C^5)^{\otimes n}\), the single state \(H_n\) already has total vacuum weight \(1\), so the relaxation becomes trivial. Natural numerical tests are (i) optimize the vacuum weight of small orthogonal subsets of \(\{|U_x\rangle\}\) for \(n\le4\); (ii) compare the exact \(\omega_n\) with bond-dimension-\(D\) matrix-product-state relaxations that retain the local seven-ray support; (iii) test whether increasing the local dimension or allowing entangled states changes the optimal exponential rate. A positive answer to a nontrivial quantum relaxation would suggest the obstruction is not merely “classical orthogonality”; a negative answer would quantify how much the seven-ray tensor product structure costs.

### 4.3 Communication complexity: a fooling-set matrix and its tensor powers

**Translation.** Define the \(7^n\times7^n\) \(0\)-\(1\) matrix
\[
M_n(x,y)=\mathbf1_{x-y\in D_n}.
\]
Then \(M_n(x,x)=1\), and for \(x\ne y\), \(M_n(x,y)=0\) exactly when \(x\) and \(y\) may simultaneously belong to a code. Therefore a code \(C\subseteq G_n\) is precisely a fooling set: the principal submatrix \(M_n[C,C]\) is the identity matrix \(I_{|C|}\). Hence
\[
\alpha_n=\text{maximum size of a fooling set for }M_n.
\]
For any field \(\mathbb F\), the rank bound gives
\[
\alpha_n\le\operatorname{rank}_{\mathbb F}(M_n),
\]
because a principal identity of size \(|C|\) has rank \(|C|\). Moreover \(M_n=M_1^{\otimes n}\) as a Kronecker power, so ranks multiply under tensor powers. A direct computation gives
\[
\operatorname{rank}_{\mathbb F_p}(M_1)\in\{7,6,7,7\}
\quad\text{for }p=2,3,5,7,
\]
and \(\operatorname{rank}_{\mathbb R}(M_1)=7\). Thus the best of these elementary rank bounds is \(|C|\le6^n\), with exponential rate \(6\), far above \(\theta\).

**Why it is wild but testable.** The capacity problem is an extremal fooling-set problem whose matrix is a tensor power of a tiny \(7\times7\) convolution matrix. One can test non-classical or nonlinear rank/invariant relaxations of this matrix: nonnegative rank, Boolean rank, PSD factorizations with zero patterns, or higher-order tensor rank. Any multiplicative rank-like invariant \(r\) with \(r(M_1)<\theta\) would give \(\alpha_n\le r(M_1)^n\) and settle the strict-gap alternative. Conversely, producing fooling sets of size near \(r(M_1)^n\) tests how loose each relaxation is.

---

## 5. Three “if I had a genie” requests

1. **A sharp multiplicative upper-bound object.** I would ask for a graph parameter \(\Phi\), defined on every finite graph by a finite, human-checkable rule, with
   \[
   \alpha(G)\le\Phi(G),\qquad
   \Phi(G\boxtimes H)\le\Phi(G)\Phi(H)
   \]
   for all finite graphs \(G,H\), and with
   \[
   \Phi(C_7)<\theta(C_7).
   \]
   Such a \(\Phi\) would prove \(\Theta(C_7)<\theta(C_7)\) by a multiplicative certificate. The particular unreachable object I want is a strengthening of the orthonormal-representation bound that is not tensor-product-rigid at the Bessel extremal point.

2. **A compact near-\(\theta\) code family.** I would ask for an explicit family of codes \(C_n\subseteq G_n\) together with a proof of independence, such that for every \(\varepsilon>0\) there is \(N(\varepsilon)\) with
   \[
   |C_n|\ge(\theta-\varepsilon)^n\qquad\text{for all }n\ge N(\varepsilon),
   \]
   and such that \(C_n\) is generated by a compact formula (for example, cyclic orbits, a substitution rule, a finite-state automaton, or a character-sum construction). This would settle \(\Theta(C_7)=\theta\). I would want not just existence, but a description whose independence proof uses the seven-symbol arithmetic.

3. **A finite-state compression of the exact hierarchy.** I would ask for a finite weighted graph/automaton \(\mathcal A\) and an explicit asymptotic equivalence between its closed-walk growth and the slicing hierarchy \(\{\mathsf X_n\}_{n\ge1}\) of §2.4—for example, a finitely presentable max-plus operator whose asymptotic weight equals \(\alpha_{m+n}\) up to a subexponential factor, with a proof. Such an object would turn the infinite-dimensional capacity question into a finite spectral computation and would ideally expose the exact algebraic number or phase transition governing \(\Theta(C_7)\).

---

*Speculation is explicitly marked in §3.2–§3.5 and in the structural questions of §2. All definitions and identities in §2–§3.1 are offered as precise objects for later testing.*
