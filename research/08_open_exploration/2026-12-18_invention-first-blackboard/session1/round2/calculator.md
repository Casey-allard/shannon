# Calculator — Round 2 report (Lead U umbrella values + n=2 maximum-code census)

Scope: read `round2/LEADS.md` and the Round-0 notes as needed; no archive/web/prior-art
search. Computations are direct, from the definitions below. Two reproducible scripts were
added in this directory: `calculator_U.py` and `calculator_census.py`.

## 0. Definitions used

Indices are \(0,\ldots,6\) (mod \(7\)).  From A-D8:
\[
\mathcal U(C_7)=\{a\in[0,1]^7:\ \exists\text{ unit }u_0,\ldots,u_6,c
\text{ with }a_i=|\langle u_i,c\rangle|^2,\
u_i\perp u_j\ \text{ if }i-j\in\{\pm2,\pm3\}\}.
\]
For a code \(C\subseteq(\mathbb Z/7)^n\),
\[
L_C(a)=\sum_{x\in C}\prod_{j=1}^n a_{x_j},\qquad U(C)=\sup_{a\in\mathcal U(C_7)}L_C(a).
\]
The Bessel upper bound from A-D8 is
\[
L_C(a)\le 1\quad(a\in\mathcal U(C_7)),\qquad\text{hence }U(C)\le1,
\]
because the tensors \(u_x=\bigotimes_j u_{x_j}\) for \(x\in C\) are orthonormal and
\(L_C(a)=\sum_{x\in C}|\langle u_x,c^{\otimes n}\rangle|^2\).

An equivalent exact Gram-matrix form (useful for numerics): \(a\in\mathcal U(C_7)\) iff
\(a_i\ge0\) and there is a real symmetric \(M\) with \(M_{ii}=1\), \(M_{ij}=0\) whenever
\(i-j\in\{\pm2,\pm3\}\), and
\[
\begin{pmatrix}M&\sqrt a\\ \sqrt a^{\,T}&1\end{pmatrix}\succeq0
\quad\Longleftrightarrow\quad M-\sqrt a\sqrt a^{\,T}\succeq0 .
\]
Here \(M_{ij}=\langle u_i,u_j\rangle\) and \(\sqrt a_i=\langle u_i,c\rangle\) after
signing \(u_i\).

Numerically,
\[
\theta=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}
=3.317667207394095392733\ldots,\qquad
\theta^{-1}=0.301416609167820340406\ldots .
\]
The uniform point is \(a^\ast=(\theta^{-1},\ldots,\theta^{-1})\in\mathcal U(C_7)\) (A-I4).

## 1. Ten-point n=2 code (inventor-c §4.1): \(U(C)=1\) exactly, nonuniform maximizer

Let \(C\) be
\[
\{(0,2),(0,4),(1,0),(2,3),(2,5),(3,1),(4,3),(4,5),(5,1),(6,6)\}.
\]
For every \(p\in[0,1]\), in \(\mathbb R^5\) with orthonormal basis \(e_1,\ldots,e_5\), put
\[
c=\sqrt p\,e_1+\sqrt{1-p}\,e_2,\qquad
(u_0,\ldots,u_6)=(e_3,e_4,e_1,e_1,e_2,e_2,e_5).
\]
All seven \(u_i\) and \(c\) are unit.  Forbidden pairs \(i-j\in\{\pm2,\pm3\}\) are
orthogonal (direct check; the same pair pattern as in Round 1), and
\[
a^{(p)}_i=|\langle u_i,c\rangle|^2=(0,0,p,p,1-p,1-p,0).
\]
Thus \(a^{(p)}\in\mathcal U(C_7)\).  On the code,
\[
L_C(a^{(p)})
=a_2a_3+a_2a_5+a_4a_3+a_4a_5
=p^2+p(1-p)+(1-p)p+(1-p)^2=1.
\]
Explicitly for \(p=\tfrac12\), \(a=(0,0,\tfrac12,\tfrac12,\tfrac12,\tfrac12,0)\)
and exact rational arithmetic gives \(L_C=1\).  Float64 check:
\(\max_i|\|u_i\|-1|=1.11\times10^{-16}\), maximum forbidden inner product \(0\),
\(\max_i|a_i-a_i^{\rm expected}|=1.11\times10^{-16}\), \(L_C=0.9999999999999996\).
Since Bessel gives \(L_C\le1\) for each \(a\), this proves
\[
\boxed{U(C)=1\quad\text{exactly}.}
\]
The maximizer is **not uniform**: the uniform value is
\[
L_C(a^\ast)=\frac{10}{\theta^2}
=0.908519722822265568812\ldots<1,
\]
and the nonuniform premium is
\[
1-\frac{10}{\theta^2}
=0.091480277177734431188\ldots
=\delta_2
\]
(the Bessel defect from B-2.10).  In particular the full Bessel defect is recovered by
nonuniform umbrella weights for this code.

### Numerical exploration (corroboration only; the conclusion above is exact)

- **Fixed explicit 5D representation, varying handle \(c\in S^4\).**  200,000 uniform random
  handles gave best \(L=0.9999537454391640\).  50 L-BFGS-B starts gave best
  \(L=1.0000000000000004\) (roundoff), at
  \(a\approx(0,0,0.142942733,0.142942733,0.857057267,0.857057267,0)\), i.e. \(p\approx1/7\);
  this is another point of the exact continuous family above.
- **Full Gram variables \((r_0,\ldots,r_6,y_0,\ldots,y_6)\)** with
  \(M_{ii}=1\), \(M_{i,i+1}=r_i\), \(Q=M-yy^T\succeq0\), objective
  \(L(y^2)\).  An SLSQP run from the scaled-uniform interior point
  \(r_i=2+T-T^2=0.554958132\ldots\), \(y_i=0.9/\theta^{1/2}\) (\(L=0.59608\) initially)
  reached \(L=1.0000792069\) with \(\lambda_{\min}(Q)=-7.69\times10^{-5}\); a CVXPY SDP
  feasibility check for that \(y\) gave max slack \(-6.07\times10^{-5}\).  Hence it is an
  **infeasible boundary overshoot**, not a valid value.  A log-det-barrier parameterization
  from random interior starts and sparse random-feasible sampling did not reach the
  maximizer (best values \(0.2865\) and \(0.8484\), respectively); they are not used for the
  result.
- Therefore the number \(1\) is **exact**, not merely numerical.  Multi-start numerics
  located two points (\(p=1/2\) and \(p\approx1/7\)) of the exact family.

## 2. n=1 triple `{0,2,4}` and one-word code `{0}`

**Triple.**  In \(\mathbb R^7\) with orthonormal basis \(e_0,\ldots,e_6\), take
\(u_i=e_i\) and \(c=(e_0+e_2+e_4)/\sqrt3\).  All orthogonality constraints hold (indeed
all \(u_i\) are mutually orthogonal), and
\[
a=(\tfrac13,0,\tfrac13,0,\tfrac13,0,0)\in\mathcal U(C_7).
\]
Then \(L_C(a)=a_0+a_2+a_4=1\).  Bessel gives \(U(C)\le1\), so
\(\boxed{U(C)=1}\) exactly.  Float residuals: unit norms \(0\), forbidden inner products
\(0\), \(L=1.0000000000000002\).  The uniform value is
\[
\frac{3}{\theta}=0.904249827503461021219\ldots<1,\qquad
1-\frac{3}{\theta}=0.095750172496538978781\ldots=\delta_1.
\]

**One-word code `{0}`.**  With \(u_i=e_i\) and \(c=e_0\),
\[
a=(1,0,0,0,0,0,0)\in\mathcal U(C_7),\qquad L_{\{0\}}(a)=a_0=1.
\]
Again Bessel gives \(\boxed{U(\{0\})=1}\) exactly.  Float residuals are \(0\).
The uniform value is \(1/\theta=0.301416609167820340406\ldots\), premium
\(1-1/\theta=0.698583390832179659594\ldots\).

Thus for all three examples \(U(C)=1\) and the uniform vector is **not** a maximizer;
the nonuniform premium equals the full Bessel defect \(1-|C|/\theta^n\).  (For a general
code the exact identity is
\[
\delta(C)=1-\frac{|C|}{\theta^n}
=\underbrace{\left(U(C)-\frac{|C|}{\theta^n}\right)}_{v_U(C)}
+\underbrace{(1-U(C))}_{\ge0};
\]
all three examples here have \(v_U(C)=\delta(C)\).)

Candidate boundary points seen in these computations: the coordinate vectors \(e_i\), the
uniform distribution on a clique (e.g. \((1/3,0,1/3,0,1/3,0,0)\)), and the C10 simplex
\(a^{(p)}=(0,0,p,p,1-p,1-p,0)\).  No extremality claim is made for \(a^\ast\) or for these
points; the only conclusion used above is strict non-maximality of \(a^\ast\) for \(L_C\).

## 3. Exact census of maximum n=2 codes: \(q=(16,16)\) is universal

Using bitset DFS on \(G_2=C_7^{\boxtimes2}\) with coordinates `(a,b)` and the rule that
distinct points are incompatible iff both cyclic coordinate distances are \(\le1\):

- Every maximum code can be translated to contain \((0,0)\).  Fixing \((0,0)\), there are
  exactly **200** 10-point codes containing it.  An independent run with need \(11\) finds
  **0** 11-point codes containing the origin, confirming \(\alpha_2=10\) independently.
- Translating these 200 codes gives exactly **980** distinct maximum 10-codes and
  **20 translation orbits** (no orbit has a nontrivial translation stabilizer; every orbit
  has 49 members, and each member has 10 translates containing the origin).
- For each of the 980 codes (and separately each of the 200 origin-containing ones), compute
  \(q=(q_1,q_2)\), where \(q_i=\#\{\{x,y\}:E(x,y)=\{i\}\}\).  The result is
  \[
  q=(16,16)\qquad\text{for all }980\text{ codes}.
  \]
  Distribution: `Counter({(16,16): 980})`.  Also every pair count is consistent with
  Round 1: \(16+16+13=45\) unordered pairs, with 13 pairs having \(E=\{1,2\}\).
- The inventor-b §1.2 list is the first code returned by the origin-containing enumeration
  (and also has \(q=(16,16)\)).

Thus \(q=(16,16)\) is **universal among all maximum n=2 codes** (exact exhaustive
enumeration, not sampling).  No statement for \(n\ge3\) is made here.

## 4. Reproducibility

From this directory
(`.../session1/round2/`):
```bash
python3 calculator_U.py
python3 calculator_census.py
```

`calculator_U.py` prints the exact-rational C10 check, all unit/orthogonality residuals,
the \(p\)-family check, triple and one-word checks, uniform comparisons, and the fixed-5D
handle-search numerics.  `calculator_census.py` prints 200 origin codes, 0 eleven-codes,
980 translated codes, 20 orbits, and the q-distribution.  Both scripts run in under a
second except the optional 200,000-handle search in `calculator_U.py`.
