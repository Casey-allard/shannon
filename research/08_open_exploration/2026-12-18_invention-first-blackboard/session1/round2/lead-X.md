# Inventor A — Round 2 Lead X: Critical-edge census and exact slicing constraints

*Round-2 development note. All counts below are finite exact computations from the definitions; no prior-art or web search was used. The independent calculator message confirms the principal \(n=2\) count.*

## 0. Definitions and the two exact structures

For a code \(C\subseteq G_n\), retain the escape set
\[
E(x,y)=\{i\in[n]:x_i-y_i\in\{\pm2,\pm3\}\}
\]
and define the **critical-edge (singleton-escape) counts**
\[
q_i(C)=\#\bigl\{\{x,y\}\subset C:E(x,y)=\{i\}\bigr\},\qquad
Q(C)=\sum_{i=1}^n q_i(C),\qquad
\operatorname{pf}(C)=\frac{Q(C)}{\binom{|C|}{2}}.
\tag{0.1}
\]
A-I1 is exactly \(q_i(C)\ge1\) for every coordinate of every maximum code. I will call a pair counted by \(q_i\) a *critical pair for coordinate \(i\)*.

The second structure is the one-coordinate slicing of B4/C9. For \(j\in\mathbb Z_7\) put
\[
C^{(j)}=\{u\in G_{n-1}:(u,j)\in C\},\qquad v_j=|C^{(j)}|.
\tag{0.2}
\]
Each \(C^{(j)}\) is a code in \(G_{n-1}\), and adjacent fibres satisfy \(C^{(j)}\perp_{n-1}C^{(j+1)}\), i.e. every cross difference avoids \(B_{n-1}\). Hence
\[
v_j+v_{j+1}\le\alpha_{n-1}.
\tag{0.3}
\]
Define the nonnegative integer **fibre-pair slack**
\[
w_j=\alpha_{n-1}-v_j-v_{j+1}\ge0,
\tag{0.4}
\]
where indices are modulo \(7\).

---

## 1. The exact \(n=2\) census

### 1.1 C9 alone forces the row and column size profiles

Let \(C\subseteq G_2\) be maximum, so \(|C|=\alpha_2=10\). Write
\[
R_r=\{c\in\mathbb Z_7:(r,c)\in C\},\qquad v_r=|R_r|.
\tag{1.1}
\]
For each \(r\), \(R_r\) is an independent subset of \(C_7\). For adjacent rows \(r,r+1\), every element of \(R_r\) must be at cyclic distance at least \(2\) from every element of \(R_{r+1}\); hence \(R_r\cup R_{r+1}\) is an independent set of \(C_7\) and
\[
v_r+v_{r+1}\le\alpha_1=3.
\tag{1.2}
\]
Since \(\sum_r v_r=10\), the slacks \(w_r=3-v_r-v_{r+1}\) satisfy
\[
w_r\in\mathbb Z_{\ge0},\qquad \sum_{r=0}^{6}w_r=7\cdot3-2\cdot10=1.
\tag{1.3}
\]
Thus exactly one \(w_s\) equals \(1\) and the other six are \(0\). The linear system \(v_r+v_{r+1}=3-w_r\) on an odd cycle has the unique solution
\[
v_r=\frac{3-w_r+w_{r+1}-w_{r+2}+w_{r+3}-w_{r+4}+w_{r+5}-w_{r+6}}2.
\tag{1.4}
\]
For one unit slack this is a cyclic rotation of
\[
(1,1,2,1,2,1,2).
\tag{1.5}
\]
Equivalently,
\[
v_r=1+\mathbf 1_{r\in T}\quad\text{for a maximum independent triple }T\subset C_7.
\tag{1.6}
\]
Here \(T\) is the set of the three rows which contain two code points. Applying the same argument to columns shows that the column counts \(v^{\rm col}_c=|C\cap\{c\text{ column}\}|\) are likewise a cyclic rotation of (1.5).

This is a genuine small-dimension rigidity: it uses only C9's adjacent-fibre inequalities and the known value \(\alpha_1=3\). It does not use A-I1.

### 1.2 The critical-edge counts follow from the profiles

The coordinate-\(2\) critical pairs are exactly the pairs with row difference \(0\) or \(\pm1\) and column difference in \(\{\pm2,\pm3\}\). Count them by rows:
- within a row \(R_r\), every pair has escaping column difference, contributing \(\binom{v_r}{2}\);
- between adjacent rows \(r,r+1\), every cross pair has escaping column difference by compatibility, contributing \(v_rv_{r+1}\).

Therefore
\[
q_2(C)=\sum_{r=0}^{6}\binom{v_r}{2}+\sum_{r=0}^{6}v_rv_{r+1}.
\tag{1.7}
\]
For a profile \(v_r=1+\mathbf 1_{r\in T}\) with \(T\) a maximum independent triple, adjacent members of \(T\) are impossible (their rows would both be double; \(v_r+v_{r+1}\) would be \(4>3\)), so
\[
\sum_r\binom{v_r}{2}=|T|=3,\qquad
\sum_r v_rv_{r+1}=\sum_r(1+\mathbf1_{r\in T})(1+\mathbf1_{r+1\in T})
=7+2|T|=13.
\tag{1.8}
\]
Consequently \(q_2(C)=16\). The column-profile argument gives \(q_1(C)=16\) as well. Hence
\[
q(C)=(16,16),\qquad Q(C)=32,\qquad
N_1(C)=32,\quad N_2(C)=13,
\tag{1.9}
\]
where \(N_s(C)=\#\{\{x,y\}\subset C:|E(x,y)|=s\}\). Also \(\binom{10}{2}=45=32+13\). Thus **\(q=(16,16)\) is universal for maximum \(n=2\) codes**, and it already follows from C9's size inequalities; A-I1 is automatic here (\(q_i=16\ge1\)).

### 1.3 Exact enumeration in B4's \(\mathsf X_1\), and orbit structure

To test B4's exact slicing at the smallest nontrivial case, I enumerated cyclic sequences
\[
(R_0,\dots,R_6),\qquad R_r\subseteq\mathbb Z_7\text{ independent in }C_7,\quad
R_r\perp_1R_{r+1},\quad \sum_r|R_r|=10,
\tag{1.10}
\]
using all 29 independent subsets of \(C_7\) as states. This is precisely the weighted-homomorphism problem \(G_1=C_7\to\mathsf X_1\) of B4, written in the row-fibre language. The exact results are:

- **980** labeled maximum codes \(C\subseteq G_2\). (Equivalently, the coefficient of \(x^{10}\) in the cyclic transfer trace for the 29-state compatibility graph is 980.)
- **200** of them contain \((0,0)\); since translations act freely on codes of size \(10\) and the torus has 49 points, \(200\cdot49/10=980\). This matches the calculator's independent bitset DFS.
- Exactly **7** labeled row-size sequences occur, each with multiplicity \(140\); they are the seven cyclic rotations of \((1,1,2,1,2,1,2)\). The same holds for columns.
- Under the \(392\)-element symmetry group generated by independent dihedral symmetries \(D_{14}\times D_{14}\) in the two coordinates together with coordinate swap, the \(980\) codes form **three orbits**, of sizes \(392,392,196\). Representative row-fibre descriptions (writing \(R_r\) as the set of columns in row \(r\)) are:

\[
\begin{array}{c|c|c}
\text{representative }(R_0,\dots,R_6)&\text{orbit size}\\ \hline
(\{0\},\{2\},\{0,4\},\{2\},\{4,6\},\{1\},\{3,5\})&392\\
(\{0\},\{2\},\{4,6\},\{1\},\{3,5\},\{0\},\{3,5\})&392\\
(\{0\},\{2\},\{4,6\},\{1\},\{3,6\},\{1\},\{3,5\})&196
\end{array}
\tag{1.11}
\]
Direct pair checks on all 980 give \((16,16)\) for every one, agreeing with the profile proof.

### 1.4 What survives of A-I1 plus C9/B4 at \(n=2\)

At \(n=2\), **C9 already forces the entire size profile and the entire escape-set census**. B4 then restricts the actual row sets to the finite 980-code list with three symmetry types. A-I1 adds no further restriction at this dimension: once (1.9) holds, all \(q_i=16>0\) automatically. The critical-pair contents are numerous and structured, but no profile is ruled out by A-I1 beyond what (1.3) did.

An explicit warning against over-reading \(q=(16,16)\): the product code \(A_0^2\) has \(q=(9,9)\), \(Q=18\), \(\operatorname{pf}=1/2\), so the maximum codes are more privately witnessed than the product at \(n=2\). But this is a finite-\(n\) comparison, not yet an asymptotic statement.

---

## 2. General fibre-slack identities and what happens at \(n=3\)

For any maximum \(C\subseteq G_n\), summing (0.4) over \(j\) gives
\[
\sum_{j=0}^{6}w_j=7\alpha_{n-1}-2\alpha_n.
\tag{2.1}
\]
Define \(S_n:=7\alpha_{n-1}-2\alpha_n\). With the supplied values,
\[
S_1=7\cdot1-2\cdot3=1,\qquad
S_2=7\cdot3-2\cdot10=1,\qquad
S_3=7\cdot10-2\cdot33=4.
\tag{2.2}
\]
In general the cyclic linear system has the unique solution
\[
v_j=\frac{\alpha_{n-1}-w_j+w_{j+1}-w_{j+2}+w_{j+3}-w_{j+4}+w_{j+5}-w_{j+6}}2.
\tag{2.3}
\]
Thus a fibre-size profile is equivalent to a nonnegative integer slack vector \(w\) with sum \(S_n\), subject to the parity/nonnegativity conditions in (2.3).

### 2.1 \(n=3\): C9 is no longer rigid

For \(n=3\), \(\alpha_2=10\), so \(S_3=4\). Every weak composition \(w_0+\cdots+w_6=4\) into seven nonnegative integers yields, via (2.3), an integer vector \(v_j\) with \(3\le v_j\le7\) and \(\sum_jv_j=33\). Therefore C9 permits exactly
\[
\binom{4+7-1}{7-1}=\binom{10}{6}=210
\tag{2.4}
\]
labeled fibre-size profiles at \(n=3\). This is in sharp contrast with the unique (up to rotation) profile at \(n=2\). No \(n=3\) profile is excluded by C9 alone.

A-I1 for the last coordinate only says that some nonadjacent pair of fibres has a close pair; it gives no inequality on the sizes \(v_j\). A-I1 for an inner coordinate merely says that some pair whose last coordinates are equal or adjacent escapes only in that inner coordinate. Thus, at the level of size profiles, **A-I1 does not prune any of the 210 vectors**. It may restrict contents, not sizes.

### 2.2 Tight-fibre propagation: the best general structural schema

The useful bridge from the \(n=2\) census to \(n=3\) is the following immediate lemma.

**Tight-fibre lemma.** Let \(C\subseteq G_n\) be a code, sliced as in (0.2). If \(w_j=0\), then
\[
v_j+v_{j+1}=\alpha_{n-1}
\]
and
\[
D_j:=C^{(j)}\cup C^{(j+1)}
\tag{2.5}
\]
is a maximum code in \(G_{n-1}\).

*Proof.* Each \(C^{(j)}\) is a code in \(G_{n-1}\); \(C^{(j)}\perp C^{(j+1)}\) says that no cross pair is adjacent or equal. Hence their union is a code. Its size is \(v_j+v_{j+1}=\alpha_{n-1}\). ∎

At \(n=3\), \(S_3=4\) implies at most four \(w_j\) can be positive, so at least **three** of the seven adjacent pairs are tight. Each such pair produces a maximum \(n=2\) code \(D_j\) from the known 980-code list. Thus any prospective \(n=3\) maximum code with a given slack profile must be a cyclic gluing of overlapping maximum \(n=2\) codes along its fibres. This is the sharpened B4/C9 constraint that can actually be tested. It does not by itself rule out a profile, but it turns the 210-profile family into a finite overlap-compatibility problem using the census.

For completeness, the critical count for the last coordinate can be written in fibre language as
\[
q_n(C)=\sum_{\substack{\{j,k\}\subset\mathbb Z_7\\|j-k|_7\ge2}}
\#\{(u,v)\in C^{(j)}\times C^{(k)}:u-v\in B_{n-1}\}.
\tag{2.6}
\]
This is the exact quantitative version of B's long-range close collision (LC): A-I1 says at least one term in this sum is positive. At \(n=2\), the prefix \(n-1\) is one-dimensional, and (1.7) evaluates (2.6) purely from \(v_j\). At \(n\ge3\), the sum depends on the internal geometry of the fibres, so size vectors alone no longer determine it.

---

## 3. Is there an exponential-rate quantity in the census?

The natural census-rate candidates are
\[
Q_{\max}(n)=\max_{C\subseteq G_n,\ |C|=\alpha_n}Q(C),\qquad
Q_{\min}(n)=\min_{C\subseteq G_n,\ |C|=\alpha_n}Q(C)
\tag{3.1}
\]
and the **private fraction** \(\operatorname{pf}(C)=Q(C)/\binom{|C|}{2}\). One may ask for
\[
\Lambda_Q^+=\limsup_{n\to\infty}Q_{\max}(n)^{1/n},\qquad
\Lambda_Q^-=\liminf_{n\to\infty}Q_{\min}(n)^{1/n},
\tag{3.2}
\]
or, for a chosen sequence of maximum codes, the exponential decay rate of \(\operatorname{pf}(C_n)\):
\[
\gamma_{\rm priv}=-\liminf_{n\to\infty}\frac1n\log\operatorname{pf}(C_n)\in[0,\infty].
\tag{3.3}
\]

What is immediate is only very coarse:
\[
n\le Q(C)\le\binom{\alpha_n}{2}
\qquad(C\text{ maximum}),
\tag{3.4}
\]
where the lower bound is A-I1 (\(q_i\ge1\)) and the upper bound is the total number of pairs. Hence
\[
1\le\Lambda_Q^-\le\Lambda_Q^+\le\Theta(C_7)^2,
\tag{3.5}
\]
and triviality of \(n^{1/n}\to1\) gives no exponential lower bound. For the product family \(A_0^n\), one has
\[
Q(A_0^n)=n\,3^n,\qquad
\operatorname{pf}(A_0^n)=\frac{n3^n}{\binom{3^n}{2}}\sim\frac{2n}{3^n},
\qquad
Q(A_0^n)^{1/n}\longrightarrow3,
\tag{3.6}
\]
so even product codes have an exponentially decaying private fraction: \(\operatorname{pf}\) needs not stay bounded below. At \(n=1,2\):
\[
\begin{array}{c|c|c|c|c}
C& |C|&q&Q&\operatorname{pf}\\ \hline
A_0\text{ (max, }n=1)&3&(3)&3&1\\
A_0^2\text{ (max, }n=2)&9&(9,9)&18&1/2\\
\text{any max code, }n=2&10&(16,16)&32&32/45\approx0.711
\end{array}
\tag{3.7}
\]

Thus the \(n=2\) census has a strong finite signal, but no exponential lower bound beyond \(Q\ge n\) follows from A-I1, C9, or the present B4 size constraints. The 210-profile family at \(n=3\) is too large for size-only rigidity to force a positive private fraction. The honest status is that \(\Lambda_Q^\pm\) are **candidate** rate invariants, not yet quantities with a proved nontrivial limit or lower bound.

---

## 4. Best theorem schemas and next computation

### 4.1 Theorem schemas

**Theorem A (n=2 C9 rigidity; proved above).**
For every maximum code \(C\subseteq G_2\):
1. its row and column size vectors are cyclic rotations of \((1,1,2,1,2,1,2)\);
2. \(q_1(C)=q_2(C)=16\), \(Q(C)=32\), and the escape-set census is \(N_1=32,N_2=13\);
3. the exact B4/X1 enumeration gives 980 labeled codes, 20 translation orbits, and three full-symmetry orbits of sizes \(392,392,196\).

**Schema B (tight-fibre propagation; conditional on existence of a maximum \(n\)-code).**
Let \(C\subseteq G_n\) be maximum, with fibre sizes \(v_j\) and slack vector \(w\). Then (2.1)–(2.3) hold, and every zero \(w_j=0\) produces a maximum \((n-1)\)-code \(D_j=C^{(j)}\cup C^{(j+1)}\). At \(n=3\), \(\sum_jw_j=4\), so at least three adjacent pairs are tight and \(C\) must glue known \(n=2\) maximum codes along them. This is the precise way A-I1/C9/B4 can constrain structure beyond the size-vector inequality.

**Schema C (private-fraction alternative; open).**
Either there is a constant \(c>0\) such that \(\operatorname{pf}(C_n)\ge c\) for some/all sequences of maximum codes, in which case \(Q(C_n)^{1/n}\ge(c\binom{\alpha_n}{2})^{1/n}\to\Theta^2\); or \(\operatorname{pf}(C_n)\) decays exponentially, giving a genuinely new census rate (3.3). The \(n=2\) data and product asymptotics show both behaviours are possible in principle; neither is proved for maximum codes.

### 4.2 Next finite computation

The sharpest next computation is at \(n=3\), using the exact \(n=2\) census rather than just sizes:

1. For each of the 210 slack profiles \(w\) with sum 4, solve (2.3) for \(v\).
2. At each tight edge \(j\) (\(w_j=0\)), list the 980 maximum \(n=2\) codes \(D_j\) and the partitions into \(C^{(j)},C^{(j+1)}\) of sizes \(v_j,v_{j+1}\) that are cross-independent. (The union is automatically maximum; checking compatibility is direct.)
3. Propagate around the 7-cycle requiring the shared fibres \(C^{(j)}\) to agree. If every profile fails, C9/tight-gluing yields a \(n=3\) obstruction; if some survive, the surviving profiles are the candidates for actual maximum 33-codes.

This computation is finite and uses only the exact \(\mathsf X_2\)-data already generated by the 980-code census. It avoids an unguided search for a 33-code and directly tests whether strict structure at \(n=2\) propagates to \(n=3\).

### 4.3 Honest obstructions

- At \(n=2\), C9 alone does all the work; A-I1 is not an independent pruning constraint there. My Round-1 hope that critical pairs might rule out profiles is not borne out at \(n=2\).
- At \(n=3\), the C9 slack rises from 1 to 4 and the rigidity disappears: 210 labeled profiles survive size constraints. A-I1 does not bound fibre sizes.
- The private-edge census has no proved exponential lower bound; \(Q\ge n\) is the only general lower bound from A-I1, and the product family shows that \(\operatorname{pf}\) can decay exponentially.
- The exact census is only computed at \(n=2\). No explicit maximum 33-code was available in this round, so no direct \(q\)-vector at \(n=3\) was measured. The tight-fibre gluing computation above is the concrete bridge left for the next pass.
