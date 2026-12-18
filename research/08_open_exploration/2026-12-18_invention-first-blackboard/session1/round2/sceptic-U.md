# Inventor A — Round 2 sceptic note for Lead U (umbrella / Bessel defect)

*Sceptic report on the Round-1 umbrella/Bessel collision (A8 × B10 × C1, `collisions-b.md`) and the Lead-U questions in `LEADS.md`. This lists concrete tests, counterexamples, and missing derivations; it makes no novelty judgment.*

## 1. Decisive test: A8's umbrella profile is identically saturated

**Claim (counterexample to the hope that \(U(C)<1\) is a meaningful obstruction).**
For every nonempty code \(C\subseteq G_n\),
\[
U(C)=1.
\tag{S1}
\]
In particular this holds for the \(n=1\) triple, for every maximum \(n=2\) 10-code, and even for a one-word code. Hence the nonuniform umbrella premium of Lead U is
\[
v_U(C)=U(C)-\frac{|C|}{\theta^n}
      =1-\frac{|C|}{\theta^n}
      =\delta(C)
\tag{S2}
\]
for every nonempty \(C\).

**Proof.** First, the weight vector
\[
a_{\rm anchor}=(1,0,0,0,0,0,1)
\tag{S3}
\]
belongs to \(\mathcal U(C_7)\). Take the five-dimensional standard basis \(e_0,\dots,e_4\), set
\[
u_0=u_6=e_0,\quad
u_1=u_2=e_1,\quad
u_3=e_2,\quad u_4=e_3,\quad u_5=e_4,
\quad c=e_0.
\tag{S4}
\]
All \(u_i,c\) are unit vectors. A direct check of the nonadjacent pairs (differences \(\pm2,\pm3\)) shows that the only equal-vector pairs are adjacent \(0,6\) and \(1,2\), so the required orthogonality holds. Moreover
\[
|\langle u_i,c\rangle|^2=(1,0,0,0,0,0,1)=a_{\rm anchor}.
\tag{S5}
\]

Next, \(U\) is invariant under independent cyclic shifts of the two coordinate alphabets: shifting coordinate \(j\) by \(s_j\) just permutes the seven weights \(a_i\) and does not change the orthogonality relation (which depends on differences). Given any nonempty code \(C\), choose a word \(x^\ast\in C\) and translate each coordinate by \(-x^\ast_j\); the translated code \(C'\) contains \(0^n\), and \(U(C')=U(C)\).

Finally compute \(L_{C'}(a_{\rm anchor})\). The word \(0^n\) contributes \(a_0^n=1\). Every other word \(x\in C'\) is nonadjacent to \(0^n\), so it has some coordinate \(x_i\in\{\pm2,\pm3\}\). Since \(a_{\rm anchor}\) is supported only on \(\{0,-1\}=\{0,6\}\), the product \(\prod_j a_{x_j}\) is \(0\) for every such \(x\). Therefore
\[
L_{C'}(a_{\rm anchor})=1.
\tag{S6}
\]
A8's Bessel inequality gives \(L_{C'}(a)\le1\) for every \(a\in\mathcal U(C_7)\), so \(U(C')=1\), proving (S1). ∎

This proof uses only the A8 definition, an explicit local umbrella, and translation invariance. It immediately settles the Lead-U questions as follows:

1. **Is \(U(C)=1\) for a maximum \(n=2\) code?** Yes, for every nonempty code; no optimization is needed. For the code containing \((0,0)\), use (S3) directly (or the B-list of Inventor B). For the alternative ten-point list containing \((6,6)\), translate or use the analogous anchor.
2. **Is the uniform vector a maximizer or extreme point?** It is **not a maximizer** for any finite nonempty code with \(|C|<\theta^n\), because
   \[
   L_C(a^\ast)=\frac{|C|}{\theta^n}<1=U(C).
   \tag{S7}
   \]
   A singleton already shows this: \(U(\{0\})=1\) while \(L_{\{0\}}(a^\ast)=1/\theta\approx0.301\). The phrase “extreme point” is not even defined until convexity of \(\mathcal U\) is established (see §2).
3. **Consequence for \(\delta(C)\) or \(\Theta=\theta\)?** From \(U\) alone: none. Since (S1) holds for every nonempty code, \(U(C)=1\) cannot distinguish maximum codes, nor can \(U(C)<1\) occur for a nonempty code. The only non-trivial finite quantity left is the **fixed uniform-arm value**
   \[
   L_C(a^\ast)=1-\delta(C)=\frac{|C|}{\theta^n},
   \]
   which is just B10's handle weight, not a supremum over umbrellas. Any asymptotic conclusion must use the fixed uniform point and a bound on \(|C|/\theta^n\); it cannot be phrased as a special property of A8's \(U\).

In particular, if one varies the handle \(c\) while keeping the B10 local vectors fixed, the anchor computation still gives \(L=1\) after translating the code to contain \(0^n\): choose \(c=u_0\), for which \(|\langle u_i,u_0\rangle|^2=(1,\alpha^2,0,0,0,0,\alpha^2)\) with \(\alpha\approx0.554958\). The only non-trivial functional in this circle is obtained by fixing both the symmetric local representation and the symmetric handle \(h\), as B10 does.

---

## 2. Missing derivations and definitional checks

### 2.1 \(\mathcal U(C_7)\) is not proved to be a polytope (convexity is open from the definition)

A8 calls \(\mathcal U(C_7)\) a polytope of handle weights, but its definition gives
\[
a_i=|\langle u_i,c\rangle|^2,\qquad
u_i\perp u_j\quad(i-j\in\{\pm2,\pm3\}),
\]
with a **common** handle \(c\). The set of feasible Gram matrices is a spectrahedron, but the vector \(a=(a_i)\) is the coordinatewise square of the handle correlations, so the image need not be convex. For an exact formulation, note that by flipping signs of the \(u_i\) one may take \(q_i:=\sqrt{a_i}\ge0\). Then
\[
a\in\mathcal U(C_7)
\quad\Longleftrightarrow\quad
\exists\,M\in\mathbb R^{8\times8}:\
M\succeq0,\quad
M_{ii}=M_{88}=1,\quad
M_{i8}=q_i,\quad
M_{ij}=0\ \text{if }|i-j|_7\ge2,
\tag{S8}
\]
where \(i,j\in\{0,\dots,6\}\) and \(8\) is the handle index. (Adjacent-pair entries \(M_{ij}\) for \(|i-j|_7=1\) are free.) Thus \(\mathcal U\) is the image of a spectrahedron under the nonlinear map from the last column \(q\) to \(q^{\circ2}\).

I tested the simplest convexity probe: the midpoint of the feasible uniform weight \(a^\ast=(1/\theta,\dots,1/\theta)\) and \(a_{\rm anchor}\) is
\[
\bar a=\left(\frac{1+1/\theta}{2},\frac1{2\theta},\dots,\frac1{2\theta},\frac{1+1/\theta}{2}\right).
\]
Feasibility via an SDP completion with constraints (S8) returned a positive semidefinite Gram matrix (Clarabel minimum eigenvalue \(\approx4\times10^{-4}\), SCS \(\approx2\times10^{-4}\)); so this midpoint **is feasible** and this simple convexity counterexample attempt fails. It does not prove convexity. Until convexity is proved, “extreme point,” “face,” and linear maximization over \(\mathcal U\) should be avoided; call it a feasible weight set or its convex hull.

### 2.2 Sup versus maximum

The feasible set can be realized in the compact set of \(8\times8\) PSD Gram matrices with diagonal ones and zero constraints; its image under continuous squaring is compact. Hence A8's supremum is attained and is a maximum. For nonempty codes the anchor attains \(U=1\), so no approximation issue remains in (S1).

### 2.3 The B10–A9–W3 identification is consistent, but must not be conflated with \(\mathcal U\)

B10's local Gram matrix has diagonal \(1\), adjacent inner product \(\approx0.554958\), and zeros on escape differences; it is rank five (the calculator's exact cyclotomic check gives the same value and verifies the orthogonality). This is consistent with the degree-5 vectors and with the rank-five boundary kernel noted in A-D9/W3. It gives one particular feasible local Gram matrix and the uniform feasible weight \(a^\ast\). It does **not** imply that \(a^\ast\) maximizes \(L_C\); (S1) says it does not for any finite code with \(|C|<\theta^n\).

### 2.4 The C1 deficit identity is an algebraic rescaling, not a new link to \(\mathcal U\)

The identity
\[
\delta_n^{\rm B}=1-\rho_\theta^{-n}\delta_n^{\rm pk},
\qquad
\rho_\theta=\frac{2\theta}{7},\quad
\delta_n^{\rm pk}=\frac{2^n\alpha_n}{7^n}
\tag{S9}
\]
is correct and follows immediately from \((2\theta/7)^{-n}(2^n\alpha_n/7^n)=\alpha_n/\theta^n\). It is a useful normalization identity, but it contains no statement about nonuniform weights. In particular, replacing \(U(C_n)\) by 1 in any purported inequality must not be used to infer \(\Theta=\theta\): the singleton example has \(U=1\) and root \(1\), not \(\theta\).

---

## 3. Concrete tests / counterexample attempts for the Lead-U calculator

1. **Anchor sanity test for every code.** Translate any nonempty code to contain \(0^n\), form \(L_C(a_{\rm anchor})\) with (S3), and verify it equals \(1\). Any numerical umbrella optimizer that reports a maximum value below \(1-O(10^{-6})\) for a nonempty code is missing a feasible weight or has an implementation error. If it reports \(>1+O(10^{-6})\), the Bessel inequality or the orthogonality constraints are violated.
2. **Uniform versus anchor.** For the ten-point \(n=2\) code, compute both \(L_C(a^\ast)=10/\theta^2\approx0.9085197\) and \(L_C(a_{\rm anchor})=1\) (if the list contains \((0,0)\); otherwise translate). This is an explicit demonstration that the uniform handle is not a global maximizer and that the entire Bessel defect is nonuniform gain.
3. **Do not infer a dichotomy from \(U(C)<1\) versus \(U(C)=1\).** For nonempty codes only the second case occurs. If the intended quantity is the uniform-arm weight, rename it \(L_C(a^\ast)\) or \(\Omega(C)=|C|/\theta^n\), and state that it is not a supremum.
4. **Check any claim of uniform local extremality separately.** Even though \(a^\ast\) is not global, it could be a local maximum of \(L_C\) on the feasible weight set. Testing this requires a feasible tangent cone at \(a^\ast\), which requires resolving the nonconvex projection (S8); a numerical unconstrained perturbation of \(q\) can leave \(\mathcal U\). Do not use “uniform is an extreme point” without a convexity theorem.
5. **Candidate extreme weights.** The explicit anchors \(a_{\rm anchor}\), the boundary weight \(a=(1,0,\dots,0)\) (single handle \(c=u_0\)), and the support-on-independent-triple weight \((1/3,0,1/3,0,1/3,0,0)\) all pass numerical SDP feasibility tests (some to \(10^{-15}\)). They show the feasible set contains very nonuniform supported points; an exact rational/algebraic certificate for each is still needed before calling them exact extreme points.
6. **Convexity test beyond one midpoint.** To settle the “polytope” label, test random pairs of feasible Gram matrices or search for two feasible weight vectors with an infeasible midpoint; alternatively prove the image is convex using the PSD completion structure. The single natural midpoint I tried did not produce a counterexample.

## 4. Bottom line for Lead U

The umbrella/weight optimization A8 is a saturated object: its profile is \(U(C)=1\) for every nonempty code, so the nonuniform premium equals B10's defect \(\delta(C)\) identically. The genuinely informative invariant in this circle is the **fixed symmetric-arm Bessel weight** \(L_C(a^\ast)=|C|/\theta^n=1-\delta(C)\), together with B10's handle-leak projector and C1's normalized packing efficiency. Any Lead-U conclusion about \(\Theta\) should be formulated in terms of that fixed quantity; A8's supremum by itself provides no obstruction.
