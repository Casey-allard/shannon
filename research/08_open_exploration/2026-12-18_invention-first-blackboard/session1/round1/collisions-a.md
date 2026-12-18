# Inventor A — Round 1 collisions and incubation

*Round-1 proposal note. Everything below is generated from the merged Round-0 board; conjectural readings are marked as such.*

**Convention check.** Whenever I use A1 below, I use its full A-D1 meaning
\[
E(x,y)=\{i\in[n]:x_i-y_i\in\{\pm2,\pm3\}\},
\]
not the shorthand \(x_i\ne y_i\) used in one BLACKBOARD summary line. This matters for the C5 separation collision.

---

## Collision 1 — Proximity–Fourier transvectant (A2 × C2, with A3/A7)

**Objects combined.** A2 (proximity polynomial \(P_S(t)\)), C2 (Fourier spectral measure \(p_S(k)\) and defect \(D(S)\)), with A7 (same \(p_S\)) and A3 (\(P'_S(1)=n-W(S)\)).

**Collision statement.** The *whole* proximity polynomial \(P_S(t)\) is an invertible, support-stratified linear transform of C2's spectral measure. Consequently the code condition — and not only the spectral defect — is visible as a single linear Fourier condition.

Let \(\lambda_r=1+2\cos(2\pi r/7)\), so \(m(k)=\prod_{i=1}^n\lambda_{k_i}\) in C2's notation. For \(u=t-1\), define
\[
W_j(S)=\sum_{\substack{k\in G_n\\s(k)=j}}p_S(k)\prod_{i:k_i\ne0}\lambda_{k_i},
\qquad s(k)=|\{i:k_i\ne0\}|.
\tag{1.1}
\]
Then, for every nonempty \(S\subseteq G_n\),
\[
P_S(1+u)
 =\frac1{|S|}\sum_{k\in G_n}p_S(k)\,
   (7+3u)^{\,n-s(k)}u^{s(k)}
   \prod_{i:k_i\ne0}\lambda_{k_i}
 =\frac1{|S|}\sum_{j=0}^{n}W_j(S)(7+3u)^{n-j}u^j.
\tag{1.2}
\]

**Immediate derivation.** For one coordinate, let \(g_t(d)=t\) if \(d\in B_1\) and \(1\) otherwise. Its Fourier eigenvalues are
\[
\gamma_r(t)=7\mathbf 1_{r=0}+(t-1)\lambda_r.
\]
Tensorizing over the \(n\) coordinates gives the Fourier eigenvalues of \(d\mapsto t^{\,r(0,d)}\); Parseval and \(p_S(k)=|\widehat{1_S}(k)|^2/(7^n|S|)\) give (1.2). Two coefficients are immediate:
\[
P_S(1)=1,\qquad
[t^n]P_S(t)=\frac{1+D(S)}{|S|}.
\tag{1.3}
\]
The second identity follows both from (1.2) (the \(u^n\) coefficient uses \(\lambda_0=3\) and all support sizes) and from C2's direct count:
\[
[t^n]P_S(t)=\frac{|S|+2e(S)}{|S|^2}=\frac{1+2e(S)/|S|}{|S|}
=\frac{1+D(S)}{|S|}.
\]
Thus A2's D2.1 condition is exactly \(D(S)=0\), and C2's defect measures the excess of the top coefficient over \(1/|S|\).

Moreover, (1.2) is triangular in the \(W_j(S)\): starting with \(W_0(S)=|S|/7^n\), each successive derivative of \(P_S\) at \(t=1\) determines the next \(W_j(S)\). Hence \(P_S(t)\leftrightarrow(W_0(S),\dots,W_n(S))\) is a linear bijection. A useful first instance is
\[
P'_S(1)=\frac{3n}{7}+\frac{7^{n-1}}{|S|}\,W_1(S),
\tag{1.4}
\]
so \(W_1(S)\) is precisely the part of A3's witness load not accounted for by the uniform baseline. As a check, C2's example \(S=\{0,1,3\}\subset\mathbb Z_7\) has \(P_S(t)=(5t+4)/9\), top coefficient \(5/9=(1+2/3)/3\), and \(D(S)=2/3\). For the ten-point code in dimension \(2\), the pair counts below give
\[
P_C(t)=\frac{10t^2+64t+26}{100}=\frac{5t^2+32t+13}{50},
\tag{1.5}
\]
so \([t^2]P_C=1/10\), \(D(C)=0\), and \(P'_C(1)=21/25=0.84\).

**What it is good for.** It turns A2's distance enumerator and C2's spectral data into two dual coordinate systems. C2's single defect is only the weighted top coefficient
\[
D(S)=\sum_{j=0}^{n}3^{\,n-j}W_j(S)-1;
\]
the other \(n\) proximity coefficients retain the support stratification that \(D\) forgets. Since \(P_S\) has nonnegative coefficients and \(P_S(1)=1\), the image of physical sets is a simplex-like region in \(W\)-coordinates cut by the single affine Fourier code condition \(\sum_j3^{n-j}W_j(S)=1\). This is a natural place to look for additional linear inequalities among the \(W_j(S)\).

**Proposed next calculation.** Compute the \(W_j(S)\) vector for the explicit ten-point \(n=2\) code and for the product code \(A_0^2\); check its signs and compare with the limited information in \(D(S)\). Then invert (1.2) recursively and test whether nonnegativity of the coefficients of \(P_S\) yields constraints on \(W_1,\dots,W_{n-1}\) not implied by \(W_0\) and \(D(S)\).

**Candidate new quantity/question.** The **spectral support-strata vector** \(\mathbf W(S)=(W_0(S),\dots,W_n(S))\) is a candidate new invariant: it is a signed spectral-coordinate version of the proximity polynomial. Question: which vectors \(\mathbf W\) are realized by \(0\)-\(1\) sets, and does the code condition \(D(S)=0\) force a special distribution over support sizes \(s(k)\) beyond the signed weighted average \(\sum_j3^{n-j}W_j=1\)?

---

## Collision 2 — Uniform umbrella proved, and the nonuniform gain (A8 × B10, with A-I4, A9)

**Objects combined.** A8 (umbrella weight polytope \(\mathcal U(C_7)\), profile \(U(C)\)), B10 (explicit 5-dimensional orthonormal representation, handle \(h\), Bessel defect \(\delta(C)\)), A-I4, and (as a bonus identification) A9/W3's rank-five kernel.

**Collision statement.** B10's explicit local representation is a point of A8 with exactly uniform arm weights \(1/\theta\); this proves A-I4. Comparing the two profiles splits B10's Bessel defect into a true umbrella slack plus a nonuniform-umbrella gain.

B10 gives unit vectors \(u_0,\dots,u_6,h\in\mathbb R^5\) with
\[
|\langle u_i,h\rangle|^2=a^2=\frac1\theta\quad(i\in\mathbb Z_7),
\qquad
\langle u_i,u_j\rangle=0\quad(i-j\in\{\pm2,\pm3\}).
\tag{2.1}
\]
Therefore
\[
a^\ast=\left(\frac1\theta,\dots,\frac1\theta\right)\in\mathcal U(C_7),
\tag{2.2}
\]
so A-I4 is no longer open once B10 is on the board. For \(n\ge1\), B10's tensor representation gives \(|C|/\theta^n\le1\), and its handle-leak projector has squared norm \(|C|/\theta^n\).

**Immediate derivation.** Define, for a code \(C\subseteq G_n\),
\[
R(C)=1-U(C),\qquad
\delta(C)=1-\frac{|C|}{\theta^n},\qquad
\Delta(C)=U(C)-\frac{|C|}{\theta^n}.
\tag{2.3}
\]
Then A8's profile satisfies \(U(C)\ge L_C(a^\ast)=|C|/\theta^n\), so
\[
R(C)\ge0,\qquad \Delta(C)\ge0,\qquad
\delta(C)=R(C)+\Delta(C),
\tag{2.4}
\]
equivalently \(0\le R(C)\le\delta(C)\). Thus B10's Bessel defect is exactly the slack left by the **uniform** umbrella point; it is not the full A8 answer. The difference \(\Delta(C)\) measures how much a nonuniform arm vector can improve on the uniform one.

The difference is nonzero in general. From A8's one-word example \(C=\{0\}\), \(n=1\), the vector \(a=(1,0,0,0,0,0,1)\) lies in \(\mathcal U(C_7)\) and gives \(L_C(a)=1\), so
\[
U(\{0\})=1,\quad R(\{0\})=0,\quad
\delta(\{0\})=1-\frac1\theta\approx0.6986,\quad
\Delta(\{0\})=1-\frac1\theta.
\tag{2.5}
\]
So for that small code all of B10's Bessel defect is recoverable by a nonuniform umbrella. For a maximum code, whether \(\Delta(C)=0\) is a new finite question.

A bonus identification: B10's local Gram matrix has diagonal \(1\), adjacent inner product \(\approx0.554958\), and zeros on escape differences. That is the same five-dimensional boundary Gram matrix appearing in A-D9's escape-killed PSD kernel (and in W3's product-state dictionary). Hence A8's local uniform point, B10's 5D vectors, A9's rank-five kernel, and W3's local rays are one and the same object.

**What it is good for.** It immediately upgrades A-I4 from conjecture to construction; ties A8's maximization over all local umbrellas to B10's explicit, computable 5D handle leak; and exposes a genuine two-part decomposition \(\delta=R+\Delta\). For maximum codes, B10's \(\delta_n=1-\alpha_n/\theta^n\) is currently an explicit sequence; A8's \(U\) asks whether nonuniform umbrellas can see more. This is both a structural theorem and a small finite optimization problem.

**Proposed next calculation.** For the explicit ten-point code \(C_{10}\subset G_2\), maximize the quadratic polynomial
\[
L_{C_{10}}(a)=\sum_{(x_1,x_2)\in C_{10}}a_{x_1}a_{x_2}
\]
over all \(a\in\mathcal U(C_7)\) (equivalently, over local Gram representations with handle weights \(a_i\)), and compare its value with \(10/\theta^2\approx0.908520\). Is it equal, or is \(\Delta(C_{10})>0\)? A local Gram-matrix parameterization using B10's 5D vectors is already a concrete starting point.

**Candidate new quantity/question.** The **nonuniform-umbrella gain** \(\Delta(C)=U(C)-|C|/\theta^n\), and the decomposition \(\delta(C)=R(C)+\Delta(C)\), are candidate new invariants. Question: are maximum codes (or all sufficiently large codes) uniform-arm extremizers, i.e. \(\Delta(C)=0\), so that B10's handle leak already computes A8's full profile? If not, the nonuniform gain is a finite-level defect invisible to B10.

---

## Collision 3 — Critical coordinates are private edges of a separation cover (A1 × C5, with A-I1 and B5)

**Objects combined.** A1 (escape hypergraph, witness number), A-I1 (critical-coordinate identity), C5 (fractional separation number / single-coordinate separation graphs), B5 (separation dimension).

**Collision statement.** A-I1 says that in every maximum code every coordinate has a **private edge** in the separation cover of the complete graph by coordinate separation graphs. Thus the cover is irredundant in the strongest pair-specific sense; C5's fractional separation cover hides exactly this integral private-witness structure.

For a code \(C\subseteq G_n\) and coordinate \(i\), let \(\Sigma_i(C)\) be the graph on vertex set \(C\) with edge \(xy\) iff \(i\in E(x,y)\). Then
\[
\bigcup_{i=1}^n\Sigma_i(C)=K_{|C|}
\tag{3.1}
\]
is exactly the code condition, and C5's single-coordinate separation graphs are precisely these \(\Sigma_i\). Define the **private-edge counts**
\[
q_i(C)=\left|\Sigma_i(C)\setminus\bigcup_{j\ne i}\Sigma_j(C)\right|,
\qquad
Q(C)=\sum_{i=1}^nq_i(C).
\tag{3.2}
\]
Equivalently,
\[
q_i(C)=\#\bigl\{\{x,y\}\subset C:E(x,y)=\{i\}\bigr\},
\tag{3.3}
\]
so a private edge is a pair whose only decisive coordinate is \(i\).

**Immediate derivation.** A-I1 states that for every maximum \(C\) and every \(i\) there is a pair with \(E(x,y)=\{i\}\); hence
\[
q_i(C)\ge1\quad(i=1,\dots,n),\qquad Q(C)\ge n.
\tag{3.4}
\]
In fact \(Q(C)=\#\{\{x,y\}\subset C:|E(x,y)|=1\}\), the number of width-one escape pairs. For the explicit ten-point code in dimension \(2\) (from Inventor B's note), the escape-set multiplicities are
\[
\#\{E=\{1\}\}=16,\qquad
\#\{E=\{2\}\}=16,\qquad
\#\{E=\{1,2\}\}=13,
\]
so
\[
(q_1,q_2)=(16,16),\qquad Q(C)=32\quad\text{out of }\binom{10}{2}=45.
\tag{3.5}
\]
For comparison, the product code \(A_0^2\) has \((q_1,q_2)=(9,9)\) and \(Q=18=18/36=1/2\) of all pairs. For \(n=1\), \(C=A_0\) has \(Q=3=\binom32\), all pairs private.

**What it is good for.** It gives a quantitative certificate that every coordinate of a maximum code is indispensable: removing coordinate \(i\) turns each private pair into an adjacent pair (or a collision) in the projection. It links A-I1 to C5/B5's separation-language and to the gap between integer separation cost \(c(m)\) and fractional cost \(c^*(m)\): the discrete witnesses cannot be fractionally shared, because each one is covered by exactly one coordinate. It also refines A1's witness number \(\tau(C)=n\) to a whole private-witness vector.

**Proposed next calculation.** Compute the private-edge vector \((q_i(C))\) for other small maximum codes (once a \(33\)-code or further extremal examples are available), and test whether the private fraction
\[
\operatorname{pf}(C)=\frac{Q(C)}{\binom{|C|}{2}}
\tag{3.6}
\]
is bounded away from \(0\) along maximum codes. A second calculation is to add the private-edge requirements \(q_i\ge1\) to a fractional cover LP in C5 and compare the resulting dual lower bound with its unconstrained value \(3/2\).

**Candidate new quantity/question.** The **private-edge profile** \((q_i(C))\) and private fraction \(\operatorname{pf}(C)\) are candidate new invariants. Question (speculative): does every sequence of maximum codes have \(\operatorname{pf}(C_n)\ge c>0\), or can private pairs become a vanishing fraction while still covering every coordinate at least once? The \(n=2\) value \(32/45\approx0.711\) is only a first data point.

---

## Top choice for Round 2

I nominate **Collision 2 (A8 × B10): the uniform umbrella, its nonuniform gain, and the rank-five local object**.

**Why it is fertile.** It already turns A-I4 into an immediate proved construction, identifies B10's local five-dimensional representation with the rank-five kernel of A9 and the product-state dictionary of W3, and produces the new exact decomposition
\[
\delta(C)=R(C)+\Delta(C),\qquad
R=1-U(C),\quad \Delta=U(C)-|C|/\theta^n.
\]
It yields a concrete small computation at \(n=2\) (maximize the ten-point code's quadratic \(L_C\) over \(\mathcal U(C_7)\)) with a binary structural outcome: uniform-arm extremality (\(\Delta=0\)) or genuine nonuniform gain (\(\Delta>0\)). Either outcome tells us whether B10's handle leak is the full A8 profile for extremal codes, and it connects my umbrella polytope directly to B's explicit 5D vectors rather than leaving them as separate bookkeeping objects.
