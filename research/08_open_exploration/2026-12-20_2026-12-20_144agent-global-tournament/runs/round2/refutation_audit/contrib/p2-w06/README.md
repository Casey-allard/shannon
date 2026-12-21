# p2-w06 — independent audit reproduction: MS-QUAD violates co-homomorphism monotonicity

**Verdict:** verified exactly. For the frozen PO-2 object
$$\varphi(G)=\frac1{q(G)},\qquad q(G)=\min_{x\in\Delta}x^\top\!\left(I+\tfrac47A_G\right)x,$$
we reproduce
$$\varphi(P_6)=\frac{201}{61}=3.2950819672\ldots\;>\;3=\varphi(\overline K_3),$$
while there is an explicit homomorphism $\overline{P_6}\to K_3=\overline{\overline K_3}$, so
Vrana co-homomorphism monotonicity would require $\varphi(P_6)\le\varphi(\overline K_3)$.
The only inputs are the frozen definition; no other agent files were read or used.

## 1. Exact value at $P_6$

Vertices $1,\dots,6$ along the path; $M=I+\frac47A_{P_6}$. Claim $q(P_6)=61/201$
and $x^*=(49,21,21,49,0,61)/201$ attains it. Put $q=61/201$,
$H=M-q\,\mathbf1\mathbf1^\top$. Write $H=S+N$ with
$$N=\frac{13}{147}\bigl(e_2e_5^\top+e_5e_2^\top\bigr)\geq 0\ \text{entrywise}$$
(0-indexed entries $(1,4),(4,1)$; in 1-based vertices $2,5$), and $S=H-N$.
Exact rational computation (`script.py`) shows all 63 principal minors of the
symmetric rational matrix $S$ are $\ge0$, hence $S\succeq0$. Therefore for every
$x\ge0$,
$$x^\top H x=x^\top Sx+\frac{26}{147}x_2x_5\ge0,
\qquad
x^\top Mx\ge q\Bigl(\sum_i x_i\Bigr)^2.$$
On $\Delta$ ($\sum x=1$) this gives $x^\top Mx\ge61/201$, with equality at $x^*$:
$x^{*\top}Mx^*=61/201$ exactly. Hence $q(P_6)=61/201$ and $\varphi(P_6)=201/61$.

## 2. Exact value at $\overline K_3$

$A=0$, so $x^\top Mx=\sum_i x_i^2\ge(\sum x_i)^2/3=1/3$ on $\Delta$, equality at
$u=(1/3,1/3,1/3)$. Thus $q(\overline K_3)=1/3$ and $\varphi(\overline K_3)=3$.

Hence $\varphi(P_6)-\varphi(\overline K_3)=201/61-3=18/61>0$.

## 3. Explicit homomorphism $\overline{P_6}\to K_3$

Edges of $\overline{P_6}$ are exactly pairs $(i,j)$ with $|i-j|\ge2$. Define
$$f(1)=f(2)=1,\qquad f(3)=f(4)=2,\qquad f(5)=f(6)=3.$$
Every same-colour pair is one of $\{1,2\},\{3,4\},\{5,6\}$, all at distance $1$,
so no edge of $\overline{P_6}$ is monochromatic. `script.py` checks all
$\binom62-5=10$ edges of $\overline{P_6}$: $f(i)\ne f(j)$. Since
$K_3=\overline{\overline K_3}$, this is a homomorphism $\overline{P_6}\to
\overline{\overline K_3}$, i.e. $P_6\le_{\mathrm{cohom}}\overline K_3$.

## 4. Conclusion

Co-homomorphism contravariance (Vrana P4; graph values) requires
$P_6\le_{\mathrm{cohom}}G\Rightarrow\varphi(P_6)\le\varphi(G)$. The pair
$G=\overline K_3$ violates it by $18/61$. Therefore the MS-QUAD candidate is
refuted independently of any gate test.

**Artifacts:** `script.py` (self-contained, pure-Python `fractions.Fraction`
exact arithmetic), `output.json` (captured stdout), `submission.json`, this file.
Reproduce with:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```
**Status:** `refuted` (computer-assisted exact rational arithmetic).
