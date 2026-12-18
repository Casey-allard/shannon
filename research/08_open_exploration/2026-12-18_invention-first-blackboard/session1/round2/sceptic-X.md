# Sceptic for Lead X — critical-edge census and slicing constraints

*Cross-sceptic note for Lead X (Inventor A's lead). I read A's Round-1 collision 3
(private edges), B's Round-1 slicing collision, the Round-1 C collision 2, and the
Round-2 Lead-X brief. This note lists concrete checks, counterexample attempts and
missing derivations; it makes no novelty verdict.*

## 1. Checks that support the Lead-X statements

### 1.1 The private-edge identity is exact

For
\[
q_i(S)=\#\bigl\{\{x,y\}\subset S:E(x,y)=\{i\}\bigr\},
\]
the equivalence with the private-edge definition of A's collision 3 is exact: a pair
is counted in \(\Sigma_i\) and in no \(\Sigma_j\), \(j\ne i\), iff its escape set is
exactly \(\{i\}\). A-I1 indeed gives
\[
q_i(C)\ge1\quad(i=1,\dots,n),\qquad Q(C)\ge n
\]
for every maximum code. No correction is needed to that implication.

### 1.2 Full \(n=2\) census confirms \(q=(16,16)\) universally

I exhaustively enumerated \(G_2\) codes as 7-cycles of the 29 independent subsets of
\(C_7\), with consecutive row-states cross-compatible (the \(m=1\) instance of B4).
There are
\[
1,796,859
\]
codes in total, and \(980\) of size \(10\). Every one of the \(980\) maximum codes has
\[
(q_1,q_2)=(16,16),\qquad Q=32,
\]
and also the same proximity polynomial \((13+32t+5t^2)/50\). Thus Lead-X question 1
has a positive finite answer: no \(n=2\) counterexample to universality of the census
exists. The two explicit ten-point lists on the board both have \((16,16)\) as well.
The product code \(A_0^2\) has \((q_1,q_2)=(9,9)\), confirming A's comparison values.

### 1.3 An explicit maximum \(33\)-code tests the \(n=3\) extension

The 33-point code listed in `lead-P.md` Appendix A is a valid code (independent
pairwise check: zero forbidden pairs) and is maximum because \(\alpha_3=33\). Its
singleton-escape counts are
\[
(q_1,q_2,q_3)=(73,70,81),\qquad Q=224,
\]
so A-I1 holds, but the census is not balanced. Its private fraction is
\[
\operatorname{pf}(C)=\frac{224}{\binom{33}{2}}=\frac{224}{528}
=\frac{14}{33}\approx0.4242.
\]
Thus the neat \(q=(16,16)\) equality at \(n=2\) does not extend as an equality pattern
to \(n=3\). This is not a counterexample to Lead X; it is a concrete datum for the
next structural question.

## 2. Concrete counterexample attempts and missing derivations

### 2.1 Target-coordinate critical pairs need not stay in one fibre

A-I1 applied to the last coordinate gives a pair
\(x=(u,j),y=(v,k)\) with \(E(x,y)=\{n\}\). Then all first \(n-1\) coordinates are
close, so \(u-v\in B_{n-1}\) (including the possibility \(u=v\)); they need not be
equal. Consequently, in the B4 slicing \(\varphi(u)=A_u\subseteq\mathbb Z_7\),
\[
q_n(S)=
\sum_{u\in G_{n-1}}\binom{|A_u|}{2}
+\sum_{\{u,v\}\in E(G_{n-1})}|A_u|\,|A_v|. \tag{SX.1}
\]
The second term contains pairs with **distinct adjacent source words**. Any formula
that counts only pairs \(j,k\) inside the same state \(A_u\) misses these.

Concrete undercount: for the explicit ten-point code in \(G_2\), written as seven row
states
\[
A_0=\{2,4\},\ A_1=\{0\},\ A_2=\{3,5\},\ A_3=\{1\},\
A_4=\{3,5\},\ A_5=\{1\},\ A_6=\{6\},
\]
one has
\[
\sum_u\binom{|A_u|}{2}=3,
\]
but the actual target-coordinate census is \(q_2=16\). The missing \(13\) pairs come
from adjacent source rows; indeed
\[
\sum_{\{u,v\}\in E(C_7)}|A_u||A_v|=13.
\]
So Lead X's statement that a maximum code's fibres must have a “long-range close
collision” must be read as
\[
(C^{(j)}-C^{(k)})\cap B_{n-1}\ne\varnothing
\quad(j\ne k,\ |j-k|_7\ge2),
\]
including \(0\) and adjacent source words. It does **not** imply nonempty overlap
\(C^{(j)}\cap C^{(k)}\ne\varnothing\) in general: A-I1 only gives
\(u-v\in B_{n-1}\), and \(u=v\) is not forced. The weaker overlap statement happens
to hold for the displayed ten-point code, but that is extra information not supplied
by A-I1 alone.

### 2.2 Source-coordinate critical pairs require close target values

For \(i<n\), an \(E=\{i\}\)-pair has source words differing only in coordinate \(i\)
(at cyclic distance \(2\) or \(3\)), but its last-coordinate values only need be
**close**: difference \(0\) or \(\pm1\). Thus
\[
q_i(S)=\sum_{u\in G_{n-1}}\Bigl(
C_{\le1}(A_u,A_{u+2e_i})+
C_{\le1}(A_u,A_{u+3e_i})
\Bigr), \tag{SX.2}
\]
where \(C_{\le1}(A,B)=\#\{(j,k)\in A\times B:|j-k|_7\le1\}\).
Replacing \(C_{\le1}\) by \(|A\cap B|\) counts only equal target values and
undercounts. With the ten-point code, direct pair count gives \(q_1=16\), while the
formula using only intersections at source displacements \(2e_1,3e_1\) gives \(3\).
This is another place where the naive “fibres overlap in the same target value”
reading would produce a false constraint.

### 2.3 The C9 size profile alone cannot enforce \(q_i\ge1\)

The C9 profile records only the column sizes
\[
v_j(S)=|S^{(j)}|,\qquad S^{(j)}=\{u:(u,j)\in S\},
\]
for a cut. It does not record which source prefixes occur in two fibres. A minimal
pair of examples with the same last-coordinate profile is:

- \(S_1=\{(6,4),(6,6)\}\) in \(G_2\): same row, target gap \(2\), so
  \(E=\{2\}\), hence \(q_2(S_1)=1\);
- \(S_2=\{(4,4),(6,6)\}\): row gap \(2\), target gap \(2\), so
  \(E=\{1,2\}\), hence \(q_2(S_2)=0\).

Both are codes, and both have last-coordinate profile
\[
(0,0,0,0,1,0,1)
\]
(one point in column \(4\), one in column \(6\)). Therefore no inequality depending
only on the seven numbers \((v_0,\dots,v_6)\) can impose \(q_2\ge1\). To cut the C9
profile relaxation by A-I1, one must add off-diagonal/fibre-incidence variables, for
example
\[
I_{jk}=|S^{(j)}\cap S^{(k)}|,
\qquad
J_{jk}=\#\{(u,v)\in S^{(j)}\times S^{(k)}:u-v\in B_{n-1}\setminus\{0\}\},
\]
and use
\[
q_n=\sum_{\substack{j<k\\|j-k|_7\ge2}}(I_{jk}+J_{jk}).
\]
This is exactly the refinement noted in my Round-1 C collision 2. Without those
variables, a “profile constraint” from the long-range collision condition is not
expressible.

### 2.4 \(q_i\ge1\) gives no positive private-fraction lower bound

A-I1 provides only \(Q(C)\ge n\), so the resulting bound on the private fraction is
\[
\operatorname{pf}(C)=\frac{Q(C)}{\binom{|C|}{2}}
\ge\frac{n}{\binom{|C|}{2}},
\]
which decays exponentially when \(|C|\) grows exponentially. It cannot by itself
prove a positive density of private edges.

It is also not stable under products. For the product code \(A_0^n\),
\[
q_i(A_0^n)=3^n,\qquad Q=n3^n,\qquad
\operatorname{pf}(A_0^n)=\frac{2n}{3^n-1}\longrightarrow0.
\]
Even the product of the known maximum ten-point \(G_2\) code with
\(A_0^{n-2}\) (a valid code of size \(10\cdot3^{n-2}>3^n\), though not claimed
maximum for \(n>2\)) has
\[
Q=3^{n-2}\bigl(32+10(n-2)\bigr),
\]
and hence
\[
\operatorname{pf}\sim
\frac{10n+12}{50\cdot3^{n-2}}\longrightarrow0.
\]
So the natural product constructions built from the known maximum blocks have
vanishing private fraction. This does **not** refute a positive-fraction property for
true maximum codes, but it shows that A-I1 and product closure give no route to it.
A genuinely non-product structural argument would be needed.

### 2.5 \(q_i\ge1\) applies only to maximum codes

A-I1 is stated for maximum codes (more generally, codes with \(|C|>\alpha_{n-1}\)).
When adding \(q_i\ge1\) as a pruning cut to an exact search, it can be imposed only on
candidates whose claimed objective is the known maximum. An arbitrary code or a
submaximum candidate need not satisfy it (the same-profile \(S_2\) above has
q=(0,1) and is a legitimate two-point code). This matters for the interpretation of
“C9/B4 constraints rule out profiles”: a profile can be infeasible for maximum codes
without violating any general code constraint.

### 2.6 The long-range collision is existential, not a profile inequality

B's collision 3 and the Lead-X brief correctly observe that a maximum code's
one-coordinate fibres must contain some nonadjacent pair of outer labels \(j,k\) with
a close source pair. However, this is an existential incidence assertion; it does not
by itself bound \(v_j+v_k\) or any function of the seven sizes. In particular the
same-profile pair \(S_1,S_2\) shows that profile vectors cannot decide whether the
condition holds. Any claim that (LC) “cuts the size-only C9 relaxation” needs an
explicit extended formulation with incidence variables and proof that the resulting
relaxation is stronger than C9 alone. I did not find such an inequality; it is the
main missing derivation on the slicing side.

## 3. Suggested next tests for Lead X

1. **Recompute \(q\) two ways.** For the ten-point and \(33\)-point codes, compute
   \(q_i\) by direct pair enumeration and by (SX.1)–(SX.2), including the
   adjacent-source and close-target terms. This guards against the undercounts above.
2. **Test profile insufficiency.** Add the explicit pair \(S_1,S_2\) with the same
   profile to any proposed profile-only constraint; any constraint meant to encode
   A-I1 should reject \(S_2\) only for maximum-size reasons, not claim that the shared
   profile alone encodes \(q_2\ge1\).
3. **Census variation at \(n=3\).** Generate several maximum \(33\)-codes (for example
   by random tie-breaking in the exact independent-set program) and compute
   \((q_1,q_2,q_3)\) and \(\operatorname{pf}\). Determine whether \((73,70,81)\) is
   typical, whether balanced triples occur, and whether \(q_i=1\) is possible for a
   maximum code. A positive-fraction claim should be tested against these data.
4. **Test product decay separately from maximumity.** The formula for
   \(10\cdot3^{n-2}\) product codes gives a sequence of valid codes whose private
   fraction tends to \(0\). Check whether any sequence of maximum codes can retain a
   nonvanishing fraction; otherwise the private-fraction question should be stated
   only for maximum codes and treated as speculative.
5. **Extended slicing constraint.** Add \(I_{jk},J_{jk}\) variables and the exact
   formula for \(q_i\) to the B4/C9 formulation, then check whether \(q_i\ge1\)
   eliminates any maximum-weight homomorphisms that size-profile constraints alone
   admit. This is the most direct test of whether Lead X yields a genuinely stronger
   finite relaxation.

## 4. Bottom line of the scepticism

The core identity \(q_i(C)\ge1\) is sound, the \(n=2\) universality \(q=(16,16)\) is
confirmed exhaustively, and the explicit \(n=3\) maximum code gives a first
non-universal census vector. The main gaps are not in A-I1 itself but in the slicing
translation: (i) critical pairs allow adjacent source words and close target values,
not only equality; (ii) C9 sizes alone cannot see the relevant incidences; and
(iii) neither A-I1 nor natural product families supply a positive lower bound on
private fraction. These are concrete points to develop or correct in Round 2.
