# Inventor A — Round 0 clean-room note

*Clean-room note written from the Round-0 pack alone. Statements labelled **identity**, **lemma**, or **proof** are intended as assertions; everything labelled **conjecture**, **question**, or **speculation** is a proposal, not a claim.*

**Notation.** Put \(V_n=(\mathbb Z/7\mathbb Z)^n\), \(B_1=\{-1,0,1\}\subset\mathbb Z/7\mathbb Z\), and
\[
B_n=B_1^n,\qquad B_n^*=B_n\setminus\{0\}.
\]
A subset \(C\subseteq V_n\) is a code (independent in \(G_n=C_7^{\boxtimes n}\)) exactly when
\[
(x,y\in C,\ x\ne y)\quad\Longrightarrow\quad x-y\notin B_n^*.
\]
Let \(\alpha_n=\alpha(C_7^{\boxtimes n})\) (with \(\alpha_0=1\)), \(\Theta=\Theta(C_7)\), and let
\[
\theta=\vartheta(C_7)=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}.
\]
For a word pair write the **escape set**
\[
E(x,y)=\{i\in[n]:x_i-y_i\in\{\pm2,\pm3\}\}.
\]
Thus a nonempty \(C\) is a code iff \(E(x,y)\ne\varnothing\) for every distinct \(x,y\in C\).

For Fourier calculations, use \(\omega=e^{2\pi i/7}\) and
\[
\widehat f(k)=\sum_{x\in V_n}f(x)\omega^{k\cdot x}.
\]
Let \(T\) be the \(7\times7\) circulant matrix with \(T_{uv}=1\) if \(u-v\in B_1\), and put \(A_n=T^{\otimes n}-I\), the adjacency matrix of \(G_n\). The eigenvalues of \(T\) are
\[
\begin{array}{c|ccccccc}
r&0&1&6&2&5&3&4\\ \hline
\lambda_r=1+2\cos(2\pi r/7)&3&2.2469796&2.2469796&0.5549581&0.5549581&-0.8019377&-0.8019377 .
\end{array}
\]
Write \(\Lambda_k=\prod_{i=1}^n\lambda_{k_i}\). Thus \(A_n\) has eigenvalues \(\Lambda_k-1\), and the box kernel \(K_n(d)=\mathbf 1_{d\in B_n}\) has Fourier eigenvalues \(\Lambda_k\).

---

## 1. Ten restatements of the \(\Theta(C_7)\) problem

### R1. Combinatorial: clique number of an OR-power.
Let \(H_1\) be the complement of \(C_7\): its edges join differences \(\pm2,\pm3\). More generally let \(H_n\) have vertex set \(V_n\) and an edge \(x\sim y\) exactly when \(x\ne y\) and \(x-y\notin B_n\). Then
\[
\alpha_n=\omega(H_n)=\max\{|C|:C\subseteq V_n,\ x\ne y\in C\Rightarrow x-y\notin B_n\}.
\]
The graph \(H_n\) is the co-normal (OR) power of \(H_1\): two words are adjacent when they are decisively different in at least one coordinate. Hence
\[
\Theta(C_7)=\sup_{n\ge1}\omega\!\left(H_1^{\vee n}\right)^{1/n}.
\]
This is the dual combinatorial statement: a code is a largest family of words which is pairwise separated in at least one coordinate.

### R2. Spectral/Fourier: zero quadratic energy under the Boolean box kernel.
Since \(A_n\) is symmetric, a \(0\)-\(1\) vector \(f=\mathbf 1_C\) is the indicator of a code exactly when
\[
f^{\mathsf T}A_nf=0.
\]
Equivalently, with \(N=|C|=\mathbf 1^{\mathsf T}f\),
\[
\alpha_n=\max_{\substack{f\in\{0,1\}^{V_n}\\f\ne0,\ f^{\mathsf T}A_nf=0}}\frac{(\mathbf 1^{\mathsf T}f)^2}{f^{\mathsf T}f}
\]
(the ratio is simply \(|C|\) on a \(0\)-\(1\) vector). Expanding in the character basis gives the spectral fingerprint of a code:
\[
\frac{1}{7^n}\sum_{k\in V_n}\Lambda_k\,|\widehat f(k)|^2=|C|.
\tag{R2.1}
\]
Indeed the left side is \(\sum_{x,y\in C}K_n(x-y)\), and \(K_n(x-y)=0\) for distinct code words, \(1\) on the diagonal. Also \(A_n=T^{\otimes n}-I\) gives
\[
\Theta(C_7)=\sup_n\left(\max\{\mathbf 1^{\mathsf T}f:f\in\{0,1\}^{V_n},\ f^{\mathsf T}(T^{\otimes n}-I)f=0\}\right)^{1/n}.
\]

### R3. Geometric: toroidal \(L^\infty\) packing.
For \(a,b\in\mathbb Z/7\mathbb Z\), let \(d_7(a,b)=\min_{t\in\mathbb Z}|a-b-7t|\in\{0,1,2,3\}\). For \(x,y\in V_n\), put
\[
d_\infty(x,y)=\max_{1\le i\le n}d_7(x_i,y_i).
\]
Then two distinct vertices are adjacent in \(G_n\) exactly when \(d_\infty(x,y)\le1\). Hence a code is a packing of points in the discrete torus \((\mathbb Z_7)^n\) with pairwise Chebyshev distance at least \(2\). If \(A_\infty(7,n,2)\) denotes the largest such packing, then
\[
\Theta(C_7)=\sup_{n\ge1} A_\infty(7,n,2)^{1/n}
=\lim_{n\to\infty}A_\infty(7,n,2)^{1/n}.
\]
The closed radius-one balls \(c+B_n\) have volume \(3^n\); they may intersect when two centers are at distance \(2\).

### R4. Information-theoretic/probabilistic: zero-error channel capacity.
Let the input alphabet be \(\mathbb Z_7\) and let the output alphabet be the seven edges of the cycle \(C_7\). On input \(i\), output uniformly one of the two cycle edges incident with \(i\). Two inputs have a common possible output exactly when they are equal or adjacent in \(C_7\). Therefore the confusability graph of this one-use channel is \(C_7\), its \(n\)-use confusability graph is \(C_7^{\boxtimes n}\), and
\[
\Theta(C_7)=C_0(W)
:=\sup_{n\ge1}\alpha(C_7^{\boxtimes n})^{1/n},
\]
the zero-error capacity of \(W\) without feedback. Probabilistically, if \(X,Y\) are independent uniform codewords in a code \(C\subseteq V_n\), then
\[
\Pr\bigl(d_\infty(X,Y)\le1\bigr)=\frac1{|C|},
\qquad
H(X)=\log_2|C|\le \sum_{i=1}^n H(X_i)\le n\log_2 7.
\]
The quantity \(\log_2\Theta\) is the optimal zero-error rate per use.

### R5. Algebraic: box-free group-algebra autocorrelation.
In the real group algebra of \(V_n\), identify \(e_x\leftrightarrow z^x\) with \(z_i^7=1\). For \(p_C(z)=\sum_{x\in C}z^x\),
\[
p_C(z)\,p_C(z^{-1})
   =|C|+\sum_{d\in V_n\setminus B_n}a_d(C)\,z^d
\]
for some integers \(a_d(C)\ge0\). In other words every coefficient of \(z^d\) with \(d\in B_n^*\) vanishes. Equivalently, in
\[
R_n=\mathbb R[z_1^{\pm1},\ldots,z_n^{\pm1}]/(z_1^7-1,\ldots,z_n^7-1),
\]
a \(0\)-\(1\) element \(p=\sum_{x\in C}z^x\) represents a code iff
\[
\operatorname{Supp}\!\left(p(z)p(z^{-1})-|C|\right)\cap B_n^*=\varnothing.
\]
The same statement in the quotient by the monomial box ideal gives an algebraic feasibility problem for \(0\)-\(1\) polynomials of degree \(n\).

### R6. Algorithmic/optimisation: a huge sparse \(0\)-\(1\) program.
\[
\alpha_n=
\max\Bigl\{\sum_{x\in V_n}p_x:
p_x\in\{0,1\},\quad p_x+p_y\le1
\ \text{for all distinct }x,y\text{ with }x-y\in B_n^*\Bigr\}.
\]
This is a maximum independent-set / maximum-clique instance on \(7^n\) variables and \(\approx7^n3^n/2\) conflicts. Equivalently, it is a maximum-likelihood decoding problem for a code in the Chebyshev metric, or a length-\(n\) constraint satisfaction problem whose \(n\) coordinates are tests. The requested quantity is the exponential growth rate of the integer optimum. Semidefinite/SOS hierarchies for this program give a concrete family of algorithmic relaxations (see D10).

### R7. Logical/model-theoretic: an asymptotic finite-model spectrum.
Let \(P=\{2,3,4,5\}\subset\mathbb Z/7\mathbb Z\). For a \(0\)-\(1\) predicate \(C(x)\) on \(V_n\), the code condition is the first-order sentence
\[
\varphi_n(C):\quad
\forall x\,\forall y\left[
\bigl(C(x)\land C(y)\land x\ne y\bigr)
\ \longrightarrow\
\bigvee_{i=1}^{n}P(\pi_i(x)-\pi_i(y))\right],
\]
in the finite structure \((V_n,+,-,\pi_1,\ldots,\pi_n,P,C)\), where \(\pi_i\) are the coordinate maps. Then
\[
\alpha_n=\max\bigl\{|C|:(V_n,+,-,\pi_\bullet,P,C)\models\varphi_n(C)\bigr\},
\]
and \(\Theta(C_7)=\sup_n(\text{that maximum})^{1/n}\). Thus the problem asks for the exponential growth rate of the largest finite model satisfying a fixed-form existential-disjunction axiom. A compactness/type viewpoint asks whether any finite set of local pattern exclusions forces a sub-\(\theta\) asymptotic density.

### R8. Additive-combinatorial: box-free difference sets in \((\mathbb Z/7\mathbb Z)^n\).
Let \([-1,1]^n\) denote \(B_n\). The problem is
\[
\alpha_n=\max\bigl\{|C|:C\subseteq(\mathbb Z/7\mathbb Z)^n,\ (C-C)\cap\{-1,0,1\}^n=\{0\}\bigr\}.
\]
So \(C\) is a **box-free difference set**: its difference set avoids every nonzero element of the \(n\)-fold \(3\)-point interval box, not merely a Hamming ball. The capacity is the exponential growth rate of the largest such set. This is the additive-combinatorial face of the same box kernel, with Fourier uncertainty and sumset growth as natural tools.

### R9. Statistical mechanics: zero-temperature entropy per coordinate.
Let
\[
Z_n(\beta)=\sum_{\substack{C\subseteq V_n\\C\text{ independent}}}e^{\beta|C|}
\]
be the hard-core partition function of particles on \(G_n\), with activity \(e^\beta\). Since the maximum term dominates at zero temperature,
\[
\log\Theta(C_7)
 =\lim_{n\to\infty}\frac1n\,
   \lim_{\beta\to\infty}\frac1\beta\log Z_n(\beta).
\]
Here \(\alpha_n\) is the ground-state degeneracy, and \(\log\Theta\) is the ground-state entropy per coordinate (not per vertex: the graph has \(7^n\) vertices but only \(n\) coordinates). The model is a hard-core gas whose particles are words, excluded when they lie in a common \(L^\infty\) unit ball.

### R10. Operator/projection: exponential rank of diagonal annihilators.
Let \(\mathcal D_n\) be the set of diagonal \(0\)-\(1\) matrices indexed by \(V_n\), and let \(A_n=T^{\otimes n}-I\). A diagonal projection \(D_C\) supported on \(C\) satisfies
\[
D_C A_n D_C=0
\quad\Longleftrightarrow\quad
C\text{ is independent}.
\]
Consequently
\[
\alpha_n=\max\bigl\{\operatorname{Tr}D:D\in\mathcal D_n,\ D A_nD=0\bigr\},
\qquad
\Theta(C_7)=\sup_{n\ge1}\left(\max\{\operatorname{Tr}D:\ D\in\mathcal D_n,\ D A_nD=0\}\right)^{1/n}.
\]
This is an operator-algebraic restatement: a code is a maximal diagonal projection annihilating the tensor-product adjacency operator. It also invites relaxations from diagonal projections to subspaces, PSD kernels, and tensor norms.

---

## 2. Ten definitions, objects, and invariants

### D1. Escape hypergraph, witness number, and escape width.
**Definition.** For a nonempty code \(C\subseteq V_n\), let \(\mathcal E(C)\) be the hypergraph on vertex set \([n]\) whose (multi)edges are the escape sets \(E(x,y)\) for unordered distinct pairs \(x,y\in C\). Put
\[
\tau(C)=\min\{|S|:S\subseteq[n],\ S\cap E(x,y)\ne\varnothing\ \forall x\ne y\in C\},
\]
with \(\tau(C)=0\) if \(|C|\le1\), and define the **escape width**
\[
\operatorname{ew}(C)=\min_{\substack{x,y\in C\\x\ne y}}|E(x,y)|\qquad (|C|\ge2).
\]
**First properties.** A subset \(S\subseteq[n]\) hits every escape edge exactly when the coordinate projection \(\pi_S:C\to\mathbb Z_7^{|S|}\) is injective and its image is a code in \(C_7^{\boxtimes |S|}\). Hence \(\tau(C)\) is the smallest number of coordinates which already form an independent code of the same size; in particular \(|C|\le\alpha_{\tau(C)}\). Also \(\operatorname{ew}(C)\ge s\) implies that every projection onto \(n-s+1\) coordinates is injective and independent, so
\[
|C|\le \alpha_{n-s+1}\qquad(\operatorname{ew}(C)\ge s).
\tag{D1.1}
\]
**Small example.** Let \(A=\{0,2,4\}\subset\mathbb Z_7\), a one-coordinate code of size \(3\). For \(A^n\subseteq V_n\), a pair's escape set is precisely the set of coordinates in which the two words differ. Hence \(\tau(A^n)=n\) (all singleton edges occur), \(\operatorname{ew}(A^n)=1\), and \(\mathcal E(A^n)\) above is the full hypergraph generated by singleton edges.
**Question.** Can \(\tau(C)\) be strictly larger than \(\min\{k:\alpha_k\ge |C|\}\)? I1 will show that maximum codes always have the maximal possible value \(\tau(C)=n\); the finer question is how much larger than the size-forced lower bound \(\tau(C)\) can become for nonmaximum codes.

### D2. Proximity polynomial.
**Definition.** For a nonempty \(C\subseteq V_n\), let
\[
r(x,y)=\bigl|\{i\in[n]:x_i-y_i\in\{-1,0,1\}\}\bigr|=n-|E(x,y)|
\]
be the number of close coordinates, and define
\[
P_C(t)=\frac{1}{|C|^2}\sum_{x,y\in C}t^{\,r(x,y)}
     =\sum_{r=0}^n p_r(C)t^r.
\]
Thus \(p_r(C)\) is the probability that two independent uniform ordered codewords are close in exactly \(r\) coordinates.
**First properties.** \(P_C(1)=1\), all coefficients are nonnegative, and
\[
C\text{ is a code}\quad\Longleftrightarrow\quad [t^n]P_C(t)=\frac1{|C|}.
\tag{D2.1}
\]
Indeed the diagonal pairs contribute \(1/|C|\) to the top coefficient, and any off-diagonal pair with \(r=n\) is an adjacent pair. Also
\[
P_C'(1)=n-W(C)
\tag{D2.2}
\]
where \(W(C)\) is the witness load of D3. For \(n=1\), the three code sizes give
\[
|C|=1:\ P_C(t)=t,\qquad |C|=2:\ P_C(t)=\frac{t+1}{2},\qquad |C|=3:\ P_C(t)=\frac{t+2}{3}.
\]
For the product code \(A^n\), \(P_{A^n}(t)=((t+2)/3)^n\).
**Question.** Which polynomials of this form can occur? In particular, see I3 for a deliberately strong real-rootedness proposal.

### D3. Witness load vector and escape entropy.
**Definition.** Let \(X,Y\) be independent uniform codewords of nonempty \(C\subseteq V_n\), with equality allowed, and put
\[
p_i(C)=\Pr\bigl(i\in E(X,Y)\bigr),\qquad
W(C)=\sum_{i=1}^n p_i(C)=\mathbb E|E(X,Y)|.
\]
When \(W(C)>0\), the normalized **escape-entropy** is
\[
h_{\mathrm{esc}}(C)=-\sum_{i=1}^n \frac{p_i(C)}{W(C)}
   \log\frac{p_i(C)}{W(C)}.
\]
**First properties.** For \(|C|\ge2\),
\[
1-\frac1{|C|}\le W(C)\le n\left(1-\frac1{|C|}\right),
\qquad
P_C'(1)=n-W(C)
\tag{D3.1}
\]
by D2, and \(0\le h_{\mathrm{esc}}(C)\le\log n\). For a uniform product \(A^n\), every coordinate has \(p_i=2/3\), \(W(A^n)=2n/3\), and \(P'_{A^n}(1)=n/3\).
**Question (speculation).** Do maximum codes necessarily have linear witness redundancy, i.e. \(\inf_n W(C_n)/n>0\) for every choice of maximum codes \(C_n\)? The critical singleton edges of I1 involve only \(n\) pairs and do not themselves force this.

### D4. Robust escape numbers and the robust capacity curve.
**Definition.** For integers \(1\le s\le n\) and also \(s=0\), let
\[
A_n(s)=\max\{|C|:C\subseteq V_n\text{ is a code and }\operatorname{ew}(C)\ge s\},
\qquad A_n(0)=\alpha_n.
\]
For \(c\in[0,1]\), define the **robust capacity curve**
\[
\rho(c)=\limsup_{n\to\infty} A_n(\lfloor cn\rfloor)^{1/n}.
\]
**First properties.** \(A_n(1)=\alpha_n\), \(A_n(n)=3\) (for \(s=n\), every coordinate projection is an injective code in \(C_7\), so \(|C|\le3\), and the diagonal \(\{(a,\dots,a):a\in\{0,2,4\}\}\) attains \(3\)). By hitting every escape set with \(n-s+1\) coordinates,
\[
A_n(s)\le\alpha_{n-s+1}.
\tag{D4.1}
\]
Putting \(q=3\) and using the independent alphabet \(\{0,2,4\}\) gives a ternary Hamming-distance interpretation: \(A_n(\lfloor cn\rfloor)\) is at least the maximum size \(A_3(n,\lfloor cn\rfloor)\) of a ternary code of minimum distance at least \(\lfloor cn\rfloor\). The Gilbert bound therefore gives
\[
\rho(c)\ge 3^{\,1-H_3(c)}\quad(0\le c\le 2/3),\qquad
\rho(c)\le\Theta(C_7)^{\,1-c}\quad(0\le c\le1),
\tag{D4.2}
\]
where \(H_3(c)=-c\log_3(c/2)-(1-c)\log_3(1-c)\) is ternary entropy. In particular \(\rho(0)=\Theta\), \(\rho(1)=1\), and for fixed \(s\) the exact limit is \(\Theta\) (I2).
**Question.** What is the shape of \(\rho(c)\) on \((0,1)\)? Does it have a transition at \(c=2/3\), where the elementary ternary construction stops having positive rate? Does the upper bound have any equality points?

### D5. Closed-neighborhood multiplicity, its profile, and overlap energy.
**Definition.** Let \(N[z]=z+B_n\) be the closed graph neighborhood of \(z\in V_n\), and put
\[
m_C(z)=|C\cap N[z]|=|\{c\in C:c-z\in B_n\}|.
\]
Define the **multiplicity profile**
\[
\nu_C(k)=|\{z\in V_n:m_C(z)=k\}|\quad(k=0,1,\ldots),
\]
and the **overlap energy**
\[
\mathcal O(C)=\sum_{z\in V_n}\binom{m_C(z)}2
   =\sum_{\{c,c'\}\subset C}|N[c]\cap N[c']|.
\]
**First properties.** Since \(C\) is a code, \(m_C(c)=1\) for every \(c\in C\); hence \(\nu_C(1)\ge |C|\), and
\[
\sum_k\nu_C(k)=7^n,\qquad
\sum_k k\,\nu_C(k)=|C|\,3^n,\qquad
\sum_z m_C(z)^2=\frac1{7^n}\sum_{k\in V_n}|\Lambda_k|^2|\widehat{\mathbf 1_C}(k)|^2.
\tag{D5.1}
\]
Consequently, by Cauchy-Schwarz,
\[
\mathcal O(C)\ge \frac12\left(\frac{|C|^2 9^n}{7^n}-|C|3^n\right).
\tag{D5.2}
\]
For \(C=\{0,2,4\}\) in \(n=1\), the neighborhoods are \(N[0]=\{6,0,1\}\), \(N[2]=\{1,2,3\}\), \(N[4]=\{3,4,5\}\), so \(\nu_C(1)=5,\nu_C(2)=2,\nu_C(0)=0\), and \(\mathcal O(C)=2\).
**Question (speculation).** Does maximizing \(|C|\) force a universal large-\(n\) multiplicity profile (after scaling), and do capacity-maximizing codes asymptotically minimize the excess overlap \(\mathcal O(C)\) at their size? This is the “soft-packing” invariant of W1.

### D6. Difference fingerprint.
**Definition.** For nonempty \(C\subseteq V_n\), define its autocorrelation function
\[
r_C(d)=|C\cap(C+d)|=|\{x\in C:x+d\in C\}|\qquad(d\in V_n).
\]
**First properties.** \(r_C\) is symmetric, nonnegative and integer-valued,
\[
r_C(0)=|C|,\qquad \sum_{d\in V_n}r_C(d)=|C|^2,\qquad
\widehat r_C(k)=|\widehat{\mathbf 1_C}(k)|^2\ge0,
\tag{D6.1}
\]
and
\[
C\text{ is a code}\quad\Longleftrightarrow\quad
r_C(d)=0\ \text{ for all }d\in B_n^*.
\tag{D6.2}
\]
For \(C=\{0,2,4\}\subset\mathbb Z_7\), \(r_C(0)=3\), \(r_C(\pm2)=2\), \(r_C(\pm3)=1\), and \(r_C(\pm1)=0\).
**Question.** Which nonnegative integer symmetric functions with \(r(0)=m\), nonnegative Fourier transform, and the box gap (D6.2) come from actual sets? This is a phase-retrieval/combinatorial-autocorrelation problem; every extra necessary condition on \(r_C\) is an upper bound on \(|C|\).

### D7. Box spectral probability measure and its \(\Lambda\)-moments.
**Definition.** For nonempty \(C\subseteq V_n\), put
\[
\mu_C(k)=\frac{|\widehat{\mathbf 1_C}(k)|^2}{7^n|C|}\qquad(k\in V_n),
\qquad
M_r(C)=\sum_{k\in V_n}\mu_C(k)\Lambda_k^r\quad(r\ge1).
\]
**First properties.** \(\mu_C\) is a probability measure on the dual group and
\[
\mu_C(0)=\frac{|C|}{7^n},\qquad
\sum_k\mu_C(k)\Lambda_k=1\quad\text{if \(C\) is a code}.
\tag{D7.1}
\]
The second identity is just (R2.1) divided by \(|C|\). Moreover
\[
M_1(C)=1,\qquad
M_2(C)=\frac1{|C|}\sum_{z\in V_n}m_C(z)^2\ge
\frac{|C|\,9^n}{7^n}
\tag{D7.2}
\]
(the equality with the multiplicity second moment is Parseval), while \(M_r(C)\) can be signed for odd \(r\) because \(\Lambda_k\) can be negative. As a tiny example, for \(C=\{0\}\) in \(n=1\), \(\mu_C\) is uniform on the seven characters, \(M_1=1\), and \(M_2=\frac17\sum_r\lambda_r^2=3\).
**Question.** What is the smallest \(M_2\) among codes of size \(m\) in dimension \(n\), and can the first few \(\Lambda\)-moments together with \(\mu_C(0)=m/7^n\) yield a bound on \(m\) stronger than the mean identity? (Speculation: possibly not beyond \(\theta\), but the extremal moment problem is a concrete object.)

### D8. Umbrella weight polytope and umbrella profile.
**Definition.** Let
\[
\mathcal U(C_7)=\Bigl\{a=(a_0,\ldots,a_6)\in[0,1]^7:\ \exists\text{ unit vectors }u_0,\ldots,u_6,c
\text{ in a Euclidean space}
\]
\[
\qquad\qquad\qquad\qquad\quad\text{such that }a_i=|\langle u_i,c\rangle|^2
\text{ and }u_i\perp u_j\text{ whenever }i-j\in\{\pm2,\pm3\}\Bigr\}.
\]
For a nonempty code \(C\subseteq V_n\) and \(a\in\mathcal U(C_7)\), put
\[
L_C(a)=\sum_{x\in C}\prod_{j=1}^n a_{x_j},
\qquad
U(C)=\sup_{a\in\mathcal U(C_7)}L_C(a).
\]
**First properties.** If \(a\) comes from an umbrella \((u_i,c)\), then the tensor vectors \(u_x=\bigotimes_{j=1}^n u_{x_j}\) for \(x\in C\) are orthonormal, because two distinct code words have an escaping coordinate where the local vectors are orthogonal. Bessel's inequality with tensor handle \(c^{\otimes n}\) gives
\[
L_C(a)\le1\quad\text{for every }a\in\mathcal U(C_7),
\qquad U(C)\le1.
\tag{D8.1}
\]
By the definition of \(\theta\) as a minimax umbrella value, there is \(a\in\mathcal U(C_7)\) with \(a_i\ge1/\theta\) for every \(i\); for this \(a\),
\[
U(C)\ge L_C(a)\ge \frac{|C|}{\theta^n}.
\tag{D8.2}
\]
Combining, \(|C|/\theta^n\le U(C)\le1\), recovering the theta bound \(|C|\le\theta^n\). The polytope is not trivial: for \(C=\{0\}\) and \(n=1\), taking \(c=u_0=u_6=e_0\), \(u_1=u_2=e_1,u_3=e_2,u_4=e_3,u_5=e_4\) gives \(a=(1,0,0,0,0,0,1)\in\mathcal U(C_7)\), so \(U(\{0\})=1\). Thus a one-word code is umbrella-tight even though \(1<\theta\).
**Question.** Is the uniform weight vector \((1/\theta,\ldots,1/\theta)\) in \(\mathcal U(C_7)\) (see I4), and for which codes can the supremum \(U(C)=1\) be attained only by nonuniform weights? The functional \(L_C\) is a polynomial of degree \(n\) on a small convex set fixed by the seven-cycle.

### D9. Escape-killed PSD kernel rank.
**Definition.** Let \(\mathrm{ekr}_n\) be the minimum rank of a real symmetric positive semidefinite matrix \(K\), indexed by \(V_n\), satisfying
\[
K_{xx}=1\quad(x\in V_n),\qquad
K_{xy}=0\quad\text{whenever }x\ne y\text{ and }x-y\notin B_n.
\tag{D9.1}
\]
The second condition says \(K\) is zero on every pair that is allowed to coexist in a code. Consequently, if \(C\) is a code, the principal submatrix \(K[C,C]\) is the identity, so
\[
\alpha_n\le\mathrm{ekr}_n,\qquad
\Theta(C_7)\le\lim_{n\to\infty}\mathrm{ekr}_n^{1/n}
\tag{D9.2}
\]
(the limit exists because tensor products of feasible kernels are feasible and \(\mathrm{ekr}_{m+n}\le\mathrm{ekr}_m\mathrm{ekr}_n\)).
**Small example.** For \(n=7\) vertices (coordinates indexed by \(\mathbb Z_7\)), the circulant kernel with entries \(1\) on the diagonal, \(a\) on differences \(\pm1\), and \(0\) on differences \(\pm2,\pm3\) has Fourier eigenvalues \(1+2a\cos(2\pi r/7)\). At \(a=1/(-2\cos(6\pi/7))=0.554958\ldots\), the eigenvalues at \(r=\pm3\) vanish and all others are positive, so the kernel is PSD of rank \(5\); hence \(\mathrm{ekr}_1\le5\).
**Question.** Where does the exponential rate of \(\mathrm{ekr}_n\) lie relative to \(\Theta\) and \(\theta\)? If this PSD scheme could be made to give a rate strictly below \(\theta\), it would prove \(\Theta<\theta\); the small example only shows that a crude product kernel is far from tight.

### D10. SOS/Lasserre capacity ladder.
**Definition.** For a graph \(G\) with vertex variables \(z_x\), let \(\lambda_n^{(d)}\) be the infimum of \(t\in\mathbb R\) for which there exist polynomials \(q_j,r_x,h_{xy}\in\mathbb R[z_x:x\in V_n]\) such that all terms in the identity below have degree at most \(2d\), \(\deg q_j\le d\), \(\deg r_x,\deg h_{xy}\le2d-2\), and
\[
t-\sum_{x\in V_n}z_x
 =\sum_j q_j(z)^2
  +\sum_{x\in V_n}(z_x^2-z_x)r_x(z)
  +\sum_{\{x,y\}\in E(G_n)}z_xz_y\,h_{xy}(z).
\tag{D10.1}
\]
Define the **SOS capacity ladder**
\[
\Lambda^{(d)}=\limsup_{n\to\infty}\bigl(\lambda_n^{(d)}\bigr)^{1/n}
\qquad(d\ge1).
\]
**First properties.** Evaluating (D10.1) on a \(0\)-\(1\) incidence vector of a code kills the ideal terms and gives \(t-|C|=\sum_jq_j(\mathbf 1_C)^2\ge0\), so \(\lambda_n^{(d)}\ge\alpha_n\) and \(\Lambda^{(d)}\ge\Theta\). Also \(\lambda_n^{(d)}\) is nonincreasing in \(d\), and for fixed \(n\) it equals \(\alpha_n\) once \(d\) is large enough. Hence
\[
\inf_{d\ge1}\Lambda^{(d)}\ge\Theta.
\tag{D10.2}
\]
The usual eigenvalue and theta-type SDP bounds live at low SOS level. This gives an algorithmic chain of upper bounds whose limiting rate is a concrete measure of how hard the finite-dimensional certificate problem is.
**Question.** Is \(\inf_d\Lambda^{(d)}=\Theta\), or is there a permanent SOS gap? Does any finite \(d\) already improve on the theta value in the limit? (The first is a quantitative version of the logical/algorithmic question; the second is the practical certificate question.)

---

## 3. Five conjectures and identities with explicit quantifiers

### I1. Critical-coordinate identity (proved from D1).
**Identity.** For every \(n\ge1\), every maximum code \(C\subseteq V_n\) with \(|C|=\alpha_n\), and every coordinate \(i\in[n]\), there exist distinct \(x,y\in C\) such that
\[
E(x,y)=\{i\}.
\tag{I1.1}
\]
**Proof.** For any maximum code \(C\), \(|C|=\alpha_n\ge3\alpha_{n-1}>\alpha_{n-1}\) (multiplying a maximum \((n-1)\)-code by the one-coordinate code \(\{0,2,4\}\) is a code of size \(3\alpha_{n-1}\)). If \(S\subseteq[n]\) hits all escape sets, projection to \(S\) is an injective independent code, so \(|C|\le\alpha_{|S|}\le\alpha_{n-1}\) when \(|S|\le n-1\), a contradiction. Thus no \((n-1)\)-set hits all escape sets. Taking \(S=[n]\setminus\{i\}\), there is a pair \(x,y\) with \(E(x,y)\subseteq\{i\}\); since it is nonempty, \(E(x,y)=\{i\}\). ∎
The same argument gives the stronger statement: if \(|C|>\alpha_{n-1}\), then \(\tau(C)=n\). Thus every coordinate of every maximum code is the **unique** witness for at least one critical pair. This is a strong structural constraint: maximum codes are forced to have near-collisions on every coordinate.

### I2. Fixed-redundancy capacity identity (proved).
**Identity.** For every fixed integer \(s\ge1\),
\[
\lim_{n\to\infty} A_n(s)^{1/n}=\Theta(C_7).
\tag{I2.1}
\]
**Proof.** The upper bound follows from (D4.1): \(A_n(s)^{1/n}\le\alpha_{n-s+1}^{1/n}\to\Theta\). For the lower bound, fix \(m\), put \(q=\alpha_m\), and choose a maximum code \(C_0\subseteq V_m\). Take a \(q\)-ary code \(O\subseteq[q]^N\) of minimum Hamming distance at least \(s\) and size \(q^{N-o(N)}\) (greedy deletion gives \(q^N/\sum_{j<s}\binom Nj(q-1)^j\)). Replace every symbol of \(O\) by its corresponding word of \(C_0\). If two resulting words differ, they differ in at least \(s\) outer blocks; each differing block contributes at least one escape coordinate, and the blocks are disjoint, so the escape width is at least \(s\). Hence
\[
A_{mN}(s)\ge q^{N-o(N)},\qquad
\liminf_{n\to\infty}A_n(s)^{1/n}\ge q^{1/m}=\alpha_m^{1/m}.
\]
Letting \(m\to\infty\) gives the matching lower bound. ∎
Thus adding any fixed constant escape width does not change the exponential rate. It also implies \(\rho(c)\to\Theta\) as \(c\downarrow0\).

### I3. Real-rooted proximity conjecture (speculative).
**Conjecture.** For every \(n\ge1\) and every nonempty code \(C\subseteq V_n\),
\[
P_C(t)\text{ has only real zeros, all lying in }(-\infty,0].
\tag{I3.1}
\]
The cases \(n=1\) give \(t,(t+1)/2,(t+2)/3\), and products preserve real-rootedness, so every product code passes. The first serious test is a non-product \(10\)-code in dimension \(2\). If true, Newton's inequalities would make the coefficients \(p_r(C)\) log-concave and, together with the top coefficient \([t^n]P_C=1/|C|\), would impose powerful constraints on the size and distance distribution. I regard (I3.1) as a speculation, not a prediction.

### I4. Uniform-arm umbrella representation (symmetry conjecture).
**Conjecture.** There exist unit vectors \(u_0,\ldots,u_6,c\) in a real Euclidean space such that
\[
\langle u_i,c\rangle^2=\frac1{\theta}\quad\text{for all }i\in\mathbb Z_7,
\qquad
\langle u_i,u_j\rangle=0\quad\text{whenever }i-j\in\{\pm2,\pm3\}.
\tag{I4.1}
\]
Equivalently, the uniform vector \(a^\ast=(1/\theta,\ldots,1/\theta)\) belongs to \(\mathcal U(C_7)\). If this holds, then for every \(n\),
\[
\prod_{x\in C}\prod_{j=1}^n a^\ast_{x_j}=\theta^{-n}|C|\le1
\]
for every code \(C\), and the Bessel bound is simply the single point \(a^\ast\). The translation symmetry of \(C_7\) makes (I4.1) plausible; I did not construct the representation here. A proof or refutation would clarify whether the whole umbrella polytope is needed or only its uniform point.

### I5. Strict robust-curve conjecture (speculative).
**Conjecture.** For every \(c\in(0,1)\),
\[
1<\rho(c)<\Theta(C_7)^{\,1-c}.
\tag{I5.1}
\]
The lower bound is elementary for \(0<c<2/3\) from the ternary Gilbert bound (D4.2), but it is speculative for \(c\ge2/3\). The upper bound is (D4.2); strictness asserts that no linear-redundancy code family saturates the trivial projection bound \(A_n(\lfloor cn\rfloor)\le\alpha_{n-\lfloor cn\rfloor+1}\). At \(c\to1\), both sides tend to \(1\); the conjecture says that for every fixed \(c<1\) there are exponentially many robust codes, but never as many as the projection bound allows. This is a clean quantitative face of the tradeoff between size and redundancy.

---

## 4. Three wild analogies / translations from outside graph capacity

### W1. Soft-sphere packing and jamming: overlap energy instead of disjoint balls.
**Outside source.** In ordinary sphere packing, balls around centers must be disjoint. Here centers must have \(L^\infty\) distance at least \(2\), but their radius-one balls \(N[c]=c+B_n\) may overlap: if two centers differ by \(\pm2\) in some coordinate and by \(0,\pm1,\pm2\) in the others, the balls meet.

Formally, for centers \(c,c'\in V_n\), let \(n_j\) count coordinates in which \(c_i-c'_i\) has cyclic distance \(j\in\{0,1,2,3\}\). Then
\[
|N[c]\cap N[c']|=
\begin{cases}
0,&n_3>0,\\[2mm]
3^{n_0}2^{n_1}1^{n_2},&n_3=0.
\end{cases}
\tag{W1.1}
\]
Thus the overlap energy \(\mathcal O(C)\) of D5 is an exact interaction energy between code centers. The Cauchy bound (D5.2) is the analogue of a packing-volume inequality for soft balls, and the multiplicity profile \(\nu_C\) is the local coordination/overlap histogram of a jammed configuration.

**Testable translation.** For fixed \(n\) and code size \(|C|\), compute \(\nu_C\) and \(\mathcal O(C)\); ask whether capacity-maximizing codes minimize \(\mathcal O(C)\) among codes of their size, and whether the profile \(\nu_C(k)\) (suitably normalized) approaches a universal limit. This produces concrete finite tests using the overlap kernel (W1.1), independent of the \(\Theta\)-upper-bound machinery.

### W2. Gray-zone twenty questions: separating hash families with unresolved answers.
**Outside source.** A perfect hash family separates every pair of items by some test. In the usual model a test separates two items when their answers are simply unequal. Here each test takes values in \(\mathbb Z_7\), and answers whose circular difference is \(0\) or \(\pm1\) are treated as unresolved; only a difference in \(\{\pm2,\pm3\}\) counts as a decisive separation.

Formally, a family of tests \(h_1,\dots,h_n:S\to\mathbb Z_7\) is admissible when
\[
\forall x\ne y\in S\quad\exists i\in[n]:\quad
h_i(x)-h_i(y)\in\{\pm2,\pm3\}.
\tag{W2.1}
\]
Let \(M(n)=\max\{|S|:\exists h_1,\dots,h_n\text{ satisfying (W2.1)}\}\). Then \(M(n)=\alpha_n\), with no loss: given \(S\subseteq V_n\), take \(h_i(x)=x_i\), and conversely given tests, map \(x\mapsto(h_1(x),\dots,h_n(x))\). Thus
\[
\Theta(C_7)=\sup_{n\ge1}M(n)^{1/n}.
\tag{W2.2}
\]
Each test leaves an unresolved graph \(U_i\) on \(S\) (pairs with answer difference \(0,\pm1\)); admissibility says \(\bigcap_i U_i\) has no off-diagonal pair.

**Testable translation.** This is an ordinary nonadaptive test-design problem with a forbidden-answer graph. Random tests fail by the crude union bound because each pair is unresolved with probability \(3/7\); the analogy asks for an entropy-compression or local-lemma estimate exploiting dependencies, and for lower bounds on the number of tests needed to handle a given \(S\). It suggests viewing code capacity as a separation rate rather than a sphere-packing rate.

### W3. Quantum monogamy: orthogonal product-state packing.
**Outside source.** Quantum information studies sets of product states that are pairwise orthogonal, and monogamy constraints limit how many local orthogonality relations can coexist. The cycle perspective makes a precise translation.

Choose a real number \(a\in(0,0.554958\ldots)\), and let \(K_a\) be the \(7\times7\) circulant Gram matrix with
\[
(K_a)_{ij}=
\begin{cases}
1,&i=j,\\
a,&i-j\in\{\pm1\},\\
0,&i-j\in\{\pm2,\pm3\}.
\end{cases}
\tag{W3.1}
\]
Its eigenvalues are \(1+2a\cos(2\pi r/7)\); for \(0<a<1/(-2\cos(6\pi/7))\) they are all positive, so there are unit vectors \(u_0,\ldots,u_6\) in a Euclidean space with \(\langle u_i,u_j\rangle=(K_a)_{ij}\). For \(x\in V_n\), let \(u_x=u_{x_1}\otimes\cdots\otimes u_{x_n}\). Then
\[
\langle u_x,u_y\rangle=\prod_{i=1}^n (K_a)_{x_i,y_i}=0
\quad\Longleftrightarrow\quad
\exists i:\ x_i-y_i\in\{\pm2,\pm3\}
\quad\Longleftrightarrow\quad
x\ne y\text{ may coexist in a code}.
\tag{W3.2}
\]
Hence
\[
\alpha_n=\max\bigl\{|S|:S\subseteq\{u_x:x\in V_n\},\
\langle u,v\rangle=0\ \forall u\ne v\in S\bigr\}.
\tag{W3.3}
\]
So the Shannon capacity is exactly the exponential growth rate of the largest subset of an explicit product-state alphabet that is pairwise orthogonal. The umbrella/Bessel bound is the monogamy inequality for this set, and collapsing a product-state packing to an arbitrary subspace or to a PSD Gram matrix yields the relaxations of D8 and D9.

**Testable translation.** For small \(n\), compute Gram matrices and SDP/rank bounds for this product-state set; ask whether any entangled/non-product Gram relaxation strictly improves the product packing, and whether the local parameter \(a\) changes the asymptotic rate (it should not, as long as the zero pattern is fixed). This is a geometric-quantum language for the same extremal object.

---

## 5. Three “if I had a genie” requests

### G1. A separating dual certificate.
I would ask for **one explicit finite-level dual functional that separates \(\Theta(C_7)\) from \(\theta\)**: either a finite \(n\) and a human-checkable SOS/SDP/entropy inequality valid for every code in \(C_7^{\boxtimes n}\) whose value is at most \((\theta-\varepsilon)^n\), or a theorem proving that every such finite-level invariant is forced to be at least \(\theta^n\). A boundary value is not enough; I want a margin and a certificate. This is the single missing theorem that would decide the strict-equality question if it can be made to exist.

### G2. An exact capacity machine: a finite presentation of an optimal code family.
I would ask for a finite object—a finite-state grammar, a substitution rule, or a finite bond-dimension tensor network/transfer operator—that *generates* codes \(C_n\subseteq V_n\) with \(|C_n|=\exp(n\log\Theta(C_7)+o(n))\), together with a proof that its entropy is exactly \(\log\Theta\). I do not want only a table of \(\alpha_n\) for small \(n\); I want a compressed source of asymptotically optimal codes. If \(\Theta=\theta\), this machine would show how the local umbrella geometry is realized globally; if \(\Theta<\theta\), its extremal structures would expose the obstruction.

### G3. The complete umbrella fan, with its tensor maximisation rule.
I would ask for the extreme points and face lattice of the fixed-graph polytope \(\mathcal U(C_7)\) of D8, together with the exact rule for maximizing the tensorized Bessel functional
\[
a\longmapsto\sum_{x\in C}\prod_{j=1}^n a_{x_j}
\]
over products of those extreme points. This would say whether the uniform-arm point \(a^\ast\) of I4 is present, whether nonuniform weights can beat the uniform theta bound at finite \(n\), and whether the Bessel relaxation has a finite-dimensional dual witness against \(\Theta=\theta\). It is the smallest missing geometric object that could turn the local seven-cycle representation into a global capacity certificate.
