# PO-1 contribution — `pod1-limits`: exact-spectrum/theta-body attack

**Task:** Round 2, PO-1 (`P2-W04-CLOSEDWALK-FCC` global tensor closure). Tree `c5f2cc0dd3e255de`.
**Verdict:** **REFUTED (not a spectral point).** The closed-walk weighted corner fails the Vrana co-homomorphism monotonicity axiom already on the small gate graphs, independently of any tensor-closure question.

## The frozen object
For a finite graph \(G\): \(N=I+A_G\), \(c_j(v,G)=((N)^j)_{vv}\),
\[
 w_v(G)=c_4(v,G)^3 c_5(v,G)^{-2.23},\qquad
 C(G)=D_{w(G)}\operatorname{QSTAB}(G)^\circ\cap\operatorname{STAB}(G)^\circ,
 \qquad \varphi(G)=1/\max_{b\in C(G)}\min_v b_v.
\]
(Round-1 candidate `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/`.)

## What is proved / exact refutation
Vrana's graph-spectrum co-homomorphism order: \(G\le H\) iff there is a graph
homomorphism \(\bar G\to\bar H\). Any spectral point is monotone for this order,
and \(\varphi(\overline K_m)=m\).

Exact backtracking (`script.py`) verifies the following co-homomorphisms
(maps on the complement graphs are written in `output.json`):
- \(P_3\le \overline K_2\),  map on \(\bar{P_3}\to K_2\): \(0\mapsto0,\;2\mapsto1,\;1\mapsto0\).
- \(C_4\le \overline K_2\), map on \(\overline{C_4}=2K_2\to K_2\).
- \(P_6\le \overline K_3\) and \(P_6\le C_7\).

Any spectral point must therefore satisfy
\[
\varphi(P_3)\le\varphi(\overline K_2)=2,\qquad
\varphi(C_4)\le 2,\qquad
\varphi(P_6)\le 3,\qquad
\varphi(P_6)\le \varphi(C_7).
\]
Our independent LP recomputation from the definition (maximal cliques /
maximal independent sets; reproduces the frozen Round-1 values to
\(8.9\times10^{-16}\)) gives
\[
\varphi(P_3)=2.4369773604518072,\qquad
\varphi(C_4)=2.068510089292281,\qquad
\varphi(P_6)=3.373720863910995,\qquad
\varphi(C_7)=3.278602262107158.
\]
Hence **six monotonicity violations**: \(P_3\to \overline K_2\),
\(P_3\to C_4\), \(P_3\to\overline C_7\), \(C_4\to\overline K_2\),
\(P_6\to\overline K_3\), \(P_6\to C_7\).

### Exact algebraic certificates for the two cleanest violations
The LP optimum is available in closed form for these two graphs:

- **\(P_3\)**: \(c_4=(9,17,9)\), \(c_5=(21,41,21)\), so the endpoint weight is
  \(w_{\rm end}=9^3\cdot21^{-2.23}\). The symmetry bound
  \(\min(b_0,b_2)\le w_{\rm end}(\alpha_{01}+\alpha_{12})/2\le w_{\rm end}/2\)
  is attained by \(\alpha_{01}=\alpha_{12}=1/2\), \(b_0=b_2=b_1=w_{\rm end}/2\).
  Thus
  \[
  \varphi(P_3)=\frac{2}{w_{\rm end}}=\frac{2\cdot 21^{223/100}}{9^3}
  =\frac{2\cdot21^{2.23}}{729}=2.436977360451807\ldots>2.
  \]
  Exact integer test: \(21^{223}>729^{100}=3^{600}\) (true).
- **\(C_4\)**: \(c_4=21\), \(c_5=61\) (all vertices), \(w=21^3\cdot61^{-2.23}\);
  vertex-transitive regular with \(\bar\chi_f(C_4)=2\), so
  \(\varphi(C_4)=\bar\chi_f/w=2/w=2\cdot61^{2.23}/21^3=2.068510089292281\ldots>2\).
  Exact integer test: \(61^{223}>21^{300}\) (true).

Both comparisons are certified with arbitrary-precision Python integers
(no floating-point inequality is used for the verdict).

## Direct tensor-closure counterexample on \(C_7\boxtimes C_7\) (additional, independent of monotonicity)
Let \(w=19^3\cdot 51^{-2.23}=1.0675280867\ldots\),
\(d=2(w-1)=0.13505617345\ldots\), \(a=1-2d=5-4w=0.7298876531\ldots\), and
\[
 b=(a,a,d,d,d,d,d),\qquad c=(d,d,d,d,d,a,a)\in\mathbb R^7.
\]
**Membership \(b,c\in C(C_7)\).** For \(b\), put
\(\alpha_{01}=6/w-5>0\) on edge \(01\) and \(\beta=1-1/w>0\) on each of
the other six edges. Then \(\sum_e\alpha_e=1\) and, writing
\(y_v=\sum_{e\ni v}\alpha_e\), one has
\(w(\alpha_{01}+\beta)=5-4w=a\) on vertices \(0,1\), and
\(w(2\beta)=2(w-1)=d\) on the other five; hence \(b=w\odot y\in D_w
QSTAB(C_7)^\circ\). Any independent set of \(C_7\) contains at most one of
the adjacent pair \(\{0,1\}\); its \(b\)-weight is at most \(a+2d=1\)
(or \(3d<1\) if it contains neither), so \(b\in STAB(C_7)^\circ\) and
\(b\in C(C_7)\). The vector \(c\) is a rotation of \(b\) by \(+5\bmod 7\)
(high pair \(\{5,6\}\)), hence also \(c\in C(C_7)\).

**Closure failure.** Let
\[J_{10}=\{(0,0),(0,3),(3,2),(1,5),(4,6),(5,1),(3,4),(5,3),(2,0),(6,5)\}\).
The script verifies by exact adjacency matrices that \(J_{10}\) is an
independent set of the 10-code in \(C_7\boxtimes C_7\). Over \(J_{10}\),
\[
 \sum_{(u,v)\in J_{10}} b_u c_v = a^2+4ad+5d^2=(a+2d)^2+d^2=1+d^2
 =1.018240169987\ldots>1.
\]
Therefore \(b\otimes c\notin STAB(C_7\boxtimes C_7)^\circ\). Since
\(D_w QSTAB^\circ\) is tensor-closed and
\(b\otimes c\in D_{w(C_7\boxtimes C_7)}QSTAB(C_7\boxtimes C_7)^\circ\),
this proves
\[
 C(C_7)\otimes C(C_7)\not\subseteq C(C_7\boxtimes C_7).
\]
Exact input inequalities: \(w>1\iff 6859^{100}>51^{223}\) (true);
\(w<6/5\iff 5^{100}51^{223}<6^{100}6859^{100}\) (true);
\(w<5/4\iff 4^{100}6859^{100}<5^{100}51^{223}\) (true). Thus \(d>0\),
\(\alpha_{01},\beta>0\), and the identity \(\sum b_uc_v=1+d^2>1\) is
symbolic, not a floating-point inequality.

So PO-1 is refuted twice over: the object is not a Vrana spectral point
(co-hom monotonicity fails), and its defining corner is not tensor-closed
(explicit \(G=H=C_7\) counterexample).

**Independent corroboration (p1f-w2, same subteam).** p1f-w2 independently
recomputed all 14 values (max diff 1.8e-15 vs the frozen output), gave an exact
rational-bracket certificate for \(\varphi(C_4)=2\cdot61^{223/100}/21^3>2\),
and found a second explicit tensor-closure counterexample on \(C_9\boxtimes C_9\):
\(b=(2w_0/9)\mathbf 1_9\in C(C_9)\) with \(w_0=19^3/51^{2.23}\) and an
18-element independent set \(J\) with
\(\sum_J b\otimes b=(8/9)w_0^2=1.012992191952939659\ldots>1\)
(exact certificate \(8^{50}6859^{100}>9^{50}51^{223}\)). Artifacts in
`runs/round2/po1_closedwalk_fcc/contrib/p1f-w2/`.

## Consequence for PO-1
The missing global tensor closure \(C(G)\otimes C(H)\subseteq C(G\boxtimes H)\)
is moot: the object is already not a Vrana spectral point because the
co-homomorphism axiom fails on the gate graphs themselves, and moreover the
explicit C7 x C7 witness above directly violates C(G)⊗C(H)⊆C(G⊠H). This is a
proof-level refutation (computer-assisted exact arithmetic), not a finite-gate
diagnostic. Note the Round-1 gate v6 did not test monotonicity on
\(P_3\le\overline K_2\), \(C_4\le\overline K_2\), \(P_6\le\overline K_3\),
\(P_6\le C_7\); the 14-key numeric pass was therefore insufficient.

## What is numerical / what is not claimed
- LP values are floating point; the refutation is certified by the exact
  integer tests above and by the exact homomorphism maps (verified by
  backtracking + direct edge check).
- No claim of a new Θ(C₇) bound; no claim about the tensor-closure inclusion
  itself beyond its being moot for this candidate.

## Files
- `script.py` — independent LP, closed-walk weights, co-hom backtracking,
  exact integer certificates; prints JSON.
- `output.json` — exact captured output (`err.log` empty).
- `submission.json`, `README.md`.

Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json`.
