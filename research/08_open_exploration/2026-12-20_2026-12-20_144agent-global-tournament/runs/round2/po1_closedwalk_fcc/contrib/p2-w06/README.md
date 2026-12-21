# p2-w06 — Round 2 PO-1: exact counterexample to tensor closure of `P2-W04-CLOSEDWALK-FCC`

**Verdict (proof-level, computer-assisted exact arithmetic):**
$$C(C_7)\otimes C(C_7)\;\not\subseteq\;C(C_7\boxtimes C_7).$$
The global tensor-closure claim for `P2-W04-CLOSEDWALK-FCC` is **false**. The frozen
Round-1 object is not modified; this contribution only refutes its missing closure
requirement.

## Object (frozen Round 1)

$N(G)=I+A_G$, $c_j(v,G)=((N(G))^j)_{vv}$, $w_v(G)=c_4(v,G)^3c_5(v,G)^{-2.23}$,
$QSTAB(G)=\{x\ge0:\sum_{v\in C}x_v\le1\ \forall$ cliques $C\}$,
$C(G)=D_{w(G)}QSTAB(G)^\circ\cap STAB(G)^\circ$, with
$STAB(G)^\circ=\{b\ge0:\sum_{v\in I}b_v\le1\ \forall$ independent $I\}$.

## Structural reduction (why only STAB° can fail)

1. **QSTAB° is tensor-closed.** Cliques of $G\boxtimes H$ are exactly products
   $C\times D$ of cliques $C\subseteq V(G)$, $D\subseteq V(H)$; hence
   $\mathbf 1_{C\times D}=\mathbf 1_C\otimes\mathbf 1_D$. Since
   $QSTAB(G)^\circ=\operatorname{down}\operatorname{conv}\{\mathbf 1_C:C\text{ clique}\}$,
   the tensor product of two such convex/downward combinations lies in
   $QSTAB(G\boxtimes H)^\circ$.
2. **$D_w$ is tensor-multiplicative.** $N(G\boxtimes H)=N(G)\otimes N(H)$ gives
   $c_j((u,v),G\boxtimes H)=c_j(u,G)c_j(v,H)$, so
   $w_{(u,v)}(G\boxtimes H)=w_u(G)w_v(H)$.
   Therefore $D_{w(G\boxtimes H)}QSTAB(G\boxtimes H)^\circ$ contains
   $(D_{w(G)}QSTAB(G)^\circ)\otimes(D_{w(H)}QSTAB(H)^\circ)$ automatically.
3. **Only the STAB° intersection is unprotected.** Indeed `STAB°` alone is not
   tensor-closed: for $C_5$, $b=0.5\cdot\mathbf1\in STAB(C_5)^\circ$ but
   $b\otimes b\notin STAB(C_5^{\boxtimes2})^\circ$ since $\alpha(C_5^{\boxtimes2})=5$
   gives sum $5(0.5)^2=1.25>1$. For the closed-walk weights, the counterexample is
   realized already on $C_7$.

## Exact rational counterexample

For $C_7$: $c_4(v)=19$, $c_5(v)=51$ for every vertex, so
$w=19^3\cdot51^{-223/100}=1.0675280867\ldots$. The exact integer inequality
$$(400\cdot19^3)^{100}>427^{100}\cdot51^{223}$$
certifies $w>427/400=1.0675$ with no floating point.

Define the rational vector
$$b=\left(\frac{27}{200},\frac{27}{200},\frac{27}{200},\frac{27}{200},\frac{27}{200},\frac{73}{100},\frac{73}{100}\right).$$

* **$b\in STAB(C_7)^\circ$.** Exact enumeration of all independent sets of $C_7$
  gives $\max_I\sum_{v\in I}b_v=1$, attained at $\{0,2,5\}$ (and the other
  independent triples containing vertex 5 or 6); all pair sums are $\le0.865$.
* **$b\in D_w QSTAB(C_7)^\circ$.** Since $C_7$ is triangle-free,
  $QSTAB(C_7)=\{x\ge0:x_i+x_{i+1}\le1\}=FRAC(C_7)$. Exact rational enumeration
  of its 30 vertices gives
  $\max_{x\in QSTAB(C_7)}b\cdot x=427/400=1.0675<w$. Hence
  $(b/w)\cdot x<1$ for all $x\in QSTAB(C_7)$, i.e. $b/w\in QSTAB(C_7)^\circ$.
* Therefore **$b\in C(C_7)$**.

Now consider the row-major index set
$$I=\{3,6,8,17,21,26,30,39,41,43\}
=\{(0,3),(0,6),(1,1),(2,3),(3,0),(3,5),(4,2),(5,4),(5,6),(6,1)\}\subset\mathbb Z_7^2.$$
Exact pairwise check in $C_7\boxtimes C_7$ (strong-product adjacency:
$\Delta i\in\{0,\pm1\}$ and $\Delta j\in\{0,\pm1\}$, not both $0$) shows $I$ is an
independent set of size 10. Its $b\otimes b$ weight is
$$\sum_{(u,v)\in I}b_u b_v=\frac{40729}{40000}=1.018225>1.$$
Thus $b\otimes b\notin STAB(C_7\boxtimes C_7)^\circ$, hence
$b\otimes b\notin C(C_7\boxtimes C_7)$, proving the closure failure. The violation is
strict and rational (excess $729/40000$); it involves no rounding.

## Files and reproduction

* `script.py` — self-contained exact rational/integer verification (pure Python,
  `fractions.Fraction`); writes the JSON to stdout.
* `output.json` — captured exact output.
* `search_closure.py` — numeric LP extreme-point search that located the witness
  (uses numpy/scipy; not needed for the proof).
* `submission.json` — structured claim.

```
cd runs/round2/po1_closedwalk_fcc/contrib/p2-w06
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

**Status:** `refuted` (computer-assisted exact rational arithmetic). No Round-1 files
were modified; no commits, no agent spawning, no writes outside this contribution dir.
