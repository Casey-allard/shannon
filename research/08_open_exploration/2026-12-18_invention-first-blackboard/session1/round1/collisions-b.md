# Inventor B — Round 1: collisions and incubation

All object labels refer to `BLACKBOARD.md`. Statements marked **immediate** are derived here; counts such as \(e(S)\) and \(D(S)\) are as in C2.

## Collision 1 — B10 × A8 × C1: the uniform umbrella point and two deficits

**Objects combined.** B10 (explicit \(5\)-dimensional representation, \(\delta(C)=1-|C|/\theta^n\), handle-leak projector), A8 (umbrella polytope \(\mathcal U(C_7)\) and profile \(U(C)\)), C1 (cube-packing efficiency \(\delta_n^{\rm pk}=2^n\alpha_n/7^n\)).

**Precise collision statement.** The handle weights in B10's explicit representation are exactly \(1/\theta\) in every coordinate. Hence the uniform vector lies in A8's polytope, and A8's profile is sandwiched by B10's handle weight. Moreover C1's packing deficit is exactly B10's normalized deficit with the known exponential factor removed.

**What follows immediately.**

1. B10's vectors \(u_x,h\) satisfy \(|\langle u_x,h\rangle|^2=1/\theta\) for every \(x\in\mathbb Z_7\). Therefore
   \[
   a^*=(1/\theta,\ldots,1/\theta)\in\mathcal U(C_7),
   \]
   which proves A-I4.
2. For every nonempty code \(C\subseteq G_n\),
   \[
   L_C(a^*)=\sum_{c\in C}\prod_{j=1}^n a^*_{c_j}
   =\frac{|C|}{\theta^n}=1-\delta(C).
   \]
   Since A8's definition gives \(U(C)=\sup_{a\in\mathcal U}L_C(a)\), while Bessel gives \(U(C)\le1\),
   \[
   1-\delta(C)\le U(C)\le1.
   \]
3. Put \(\rho_\theta=2\theta/7\approx0.947905\). Since \(7/(2\theta)=\rho_\theta^{-1}\), the two normalized defects satisfy the exact identity
   \[
   \delta_n^{\rm B}=1-\rho_\theta^{-n}\delta_n^{\rm pk},
   \qquad\text{equivalently}\qquad
   \frac{\alpha_n}{\theta^n}=\rho_\theta^{-n}\delta_n^{\rm pk},
   \]
   where \(\delta_n^{\rm B}=1-\alpha_n/\theta^n\). In particular \(\Theta=\theta\) iff \(\lim_n(\delta_n^{\rm pk})^{1/n}=\rho_\theta\), and B-3.2 is the statement \(\limsup_n\rho_\theta^{-n}\delta_n^{\rm pk}>0\).

**Small examples.** For \(n=1\) and \(C=\{0,2,4\}\), the uniform-point value is \(3/\theta\approx0.904250\), so \(\delta_1\approx0.095750\). For \(n=2\) and a ten-point code it is \(10/\theta^2\approx0.908520\). For the one-word code \(C=\{0\}\subset G_1\), the uniform-point value is \(1/\theta\approx0.301417\), whereas A8 records \(U(\{0\})=1\); the nonuniform umbrella gain is \(1-1/\theta\approx0.698583\).

**What it is good for.** It removes the need to optimize A8 at the uniform point, identifies the two Round-0 deficit sequences exactly, and isolates the remaining freedom in nonuniform handle weights. It also reduces the question “is this code umbrella-tight?” to a finite degree-\(n\) polynomial optimization on the fixed seven-cycle polytope.

**Proposed next calculation.** Compute \(U(C)\) for the explicit ten-point code in \(G_2\) by maximizing \(L_C(a)\) over \(\mathcal U(C_7)\) (or by a PSD/extreme-point bound), and compare with \(1-\delta_2\approx0.908520\) and with the trivial upper bound \(1\). Do the same for the one-coordinate code \(\{0,2,4\}\). The first test asks whether nonuniform weights can attain \(U(C)=1\) at a maximum \(n=2\) code.

**Candidate new quantity/question.** Define the **nonuniform umbrella premium**
\[
v_U(C)=U(C)-\frac{|C|}{\theta^n}\in[0,\delta(C)].
\]
Question: Is \(v_U(C)=0\) or can it be positive for maximum codes in dimensions \(n\ge2\)? Does \(U(C)=1\) force every maximizing weight to be nonuniform?

## Collision 2 — A2 × A3 × C5 (with a C2 codicil): witness load is a separation density

**Objects combined.** A2 (proximity polynomial \(P_C\)), A3 (coordinate witness probabilities \(p_i(C)\), load \(W(C)\)), C5 (one-coordinate separation bound / fractional separation), and C2 (Fourier defect \(D(C)\) as a codicil).

**Precise collision statement.** The A3 probability \(p_i(C)\) is exactly the pair-separation density of the \(i\)-th coordinate map. C5's single-coordinate bound therefore caps every \(p_i(C)\) at \(2/3\). A2's derivative converts this local cap into a global lower bound on the number of close coordinates. Independently, C2's defect is the deviation of A2's top coefficient from \(1/|C|\).

**What follows immediately.** Let \(M=|C|\) and \(n_a^{(i)}=|\{x\in C:x_i=a\}|\). The number of ordered pairs counted by \(p_i(C)\) is
\[
M^2p_i(C)
 =\sum_{\substack{a,b\in\mathbb Z_7\\ |a-b|_7\ge2}}n_a^{(i)}n_b^{(i)}
 =2|\operatorname{Sep}(\varphi_i)|
 \le\frac{2M^2}{3},
\]
where the last inequality is exactly C5's bound for the single coordinate map \(\varphi_i:C\to\mathbb Z_7\). Hence
\[
p_i(C)\le\frac23,\qquad
W(C)=\sum_{i=1}^n p_i(C)\le\frac{2n}{3}.
\]
By A2's derivative formula \(P_C'(1)=n-W(C)\),
\[
\boxed{\ P_C'(1)\ge\frac n3\ }.
\]
Equivalently, two independent uniform codewords are close in at least \(n/3\) coordinates on average.

For the C2 codicil, let \(e(S)\) be the number of unordered adjacent pairs in \(S\). The ordered pairs with \(r(x,y)=n\) are the \(|S|\) diagonal pairs and the \(2e(S)\) orientations of adjacent pairs. Hence, for every nonempty \(S\subseteq G_n\),
\[
[t^n]P_S(t)=\frac{|S|+2e(S)}{|S|^2}
=\frac{1+D(S)}{|S|}.
\]
In particular \(C\) is a code exactly when \([t^n]P_C=1/|C|\), recovering the A2 code criterion directly from C2's defect.

**Small examples.** For \(n=1\) and \(C=\{0,2,4\}\), every coordinate has \(p_i=2/3\) and \(P_C'(1)=1/3\), attaining the new bound. For the ten-point code given in B's Round-0 note §1.2, each coordinate has symbol counts \(\{2,2,2,1,1,1,1\}\), giving \(p_1=p_2=0.58\), \(W=1.16\), and \(P_C'(1)=2-1.16=0.84\ge2/3\).

**What it is good for.** It gives a universal finite-\(n\) inequality strengthening A3's elementary upper bound \(W(C)\le n(1-1/|C|)\) whenever \(|C|>3\). It constrains the possible polynomials \(P_C\), hence feeds A-I3 and any coefficient-based bound. Equality \(p_i=2/3\) has a rigidity meaning: the equality case of the clique bound forces the \(i\)-th marginal to be uniform on three pairwise-far symbols, i.e. one of the seven maximal independent triples.

**Proposed next calculation.** Compute \(p_i(C)\) and the slack below for all maximum codes at \(n=2\) and (from a maximum \(33\)-code if available) \(n=3\). Check whether maximum codes minimize or can approach zero slack; combine the derivative bound with any test of A-I3.

**Candidate new quantity/question.** Define the nonnegative **separation slack**
\[
\Sigma(C)=\frac{2n}{3}-W(C)=P_C'(1)-\frac n3\ge0.
\]
For the \(n=2\) ten-point code, \(\Sigma\approx0.1733\). Question: Does \(\Sigma(C)=0\) force every coordinate marginal to be uniform on a maximal independent triple, and how does positive separation slack correlate with enhanced code size?

## Collision 3 — B4 × C9 × A1/A-I1: maximum fibres must have a long-range close collision

**Objects combined.** B4 (block-compatibility graph \(\mathsf X_n\), exact weighted-homomorphism identity), C9 (one-coordinate fibre-profile polytope \(P_n\) and adjacent-fibre inequality), A1/A-I1 (escape hypergraph and critical-coordinate identity).

**Precise collision statement.** In the one-coordinate slicing underlying C9, B4 says that a maximum code is a maximum-weight \(7\)-cycle labelling by independent subsets \(C^{(j)}\subseteq G_{n-1}\) with adjacent labels cross-independent. A-I1 imposes an additional condition that the size vector in C9 cannot see: at least one pair of nonadjacent last-coordinate labels must contain a close pair.

**What follows immediately.** Let \(C\subseteq G_n\) be maximum, \(n\ge2\), and put
\[
C^{(j)}=\{u\in G_{n-1}:(u,j)\in C\},\qquad j\in\mathbb Z_7.
\]
Then \(C^{(j)}\perp_{n-1}C^{(j+1)}\) for every adjacent pair of last-coordinate values, and C9 records only \(v_j=|C^{(j)}|\). By A-I1 applied to the last coordinate, there are distinct \(x=(u,j)\), \(y=(v,k)\) in \(C\) with \(E(x,y)=\{n\}\). Thus \(u-v\in D_{n-1}\) and \(|j-k|_7\ge2\). Therefore
\[
\exists j,k\in\mathbb Z_7:\quad |j-k|_7\ge2
\quad\text{and}\quad
(C^{(j)}-C^{(k)})\cap D_{n-1}\ne\varnothing.
\tag{LC}
\]
So at least one nonadjacent pair of fibres is *not* cross-independent. If \(u=v\), the two fibres even overlap. Applying A-I1 to an inner coordinate \(i<n\) similarly gives a pair whose escape set is \(\{i\}\); its last-coordinate values are equal or adjacent, so the pair lies either within one fibre or across an adjacent B4-compatible pair of fibres.

**Small example.** For the ten-point code in B's Round-0 note §1.2, the last-coordinate fibres \(C^{(0)}\) and \(C^{(2)}\) both contain the prefixes \(0\) and \(2\). Thus \(C^{(0)}\cap C^{(2)}\ne\varnothing\), witnessed by \((0,0),(0,2)\in C\). For that code, the singleton-escape counts are \(m_1(C)=m_2(C)=16\), where
\[
m_i(C)=\#\bigl\{\{x,y\}\subset C:E(x,y)=\{i\}\bigr\}.
\]
A-I1 is precisely \(m_i(C)\ge1\) for every coordinate of every maximum code.

**What it is good for.** It cuts the size-only C9 relaxation: maximizing vectors/sets must leave the subfamily in which nonadjacent fibres are also cross-independent. It yields a pruning rule for maximum-weight homomorphisms into \(\mathsf X_{n-1}\), and explains why maximum codes must use a nonedge of the outer \(C_7\) in the quotient. It also turns A-I1 into a concrete cross-fibre incidences statement.

**Proposed next calculation.** Compute the fibre sets, the vector \((m_1,\ldots,m_n)\), and the long-range close collisions for maximum \(n=2,3\) codes; then impose (LC) as a linear or integer constraint on C9 profiles. Check whether (LC) forces a lower bound on \(\sum_j|C^{(j)}|\) beyond the adjacent inequalities \(v_j+v_{j+1}\le\alpha_{n-1}\).

**Candidate new quantity/question.** Define the **singleton-escape load vector**
\[
\mathbf m(C)=(m_1(C),\ldots,m_n(C)).
\]
A-I1 says \(\mathbf m(C)\in\mathbb Z_{>0}^{\,n}\) for every maximum code. Question: Which positive integer vectors occur, and does large total singleton load force large nonadjacent-fibre intersection or concentration in the triple-box profile B9?

## Nomination for Round 2

I nominate **Collision 1 (B10 × A8 × C1)** for Round-2 development. It is the most fertile because it already proves the listed A-I4 by an explicit representation, turns the two independent-looking quantitative deficits into a single exact identity, and leaves a concrete finite-dimensional optimization \(U(C)\) with a new bounded quantity \(v_U(C)\). A small computation at \(n=2\)—maximizing A8's degree-two polynomial over \(\mathcal U(C_7)\)—could reveal whether nonuniform umbrella weights saturate Bessel for a maximum code or whether a genuine umbrella premium exists. That outcome would directly inform both the theta ceiling and any future certificate stronger than Bessel.
