# Exact next-update cost of the 367-word product

Use the uniform law on the [367-word witness](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json)
and take $6r$ independent copies, $r\ge1$. Permute the $30r$ physical
letters into $n=10r$ ordered triples. For the [next-update charge](FRESH_MEMORY.md)
the exact minimum over all permutations is
$$
 \min D=r(6T-5L-L_0),\qquad
 \frac{\min D}{n}=1.3400772178\ldots\ \text{nats per triple}.
$$
The entropy per triple is $3\log(367)/5=3.5432171088\ldots$.
Even choosing the permutation from $o(n)$ nats of advice can save
only $o(n)$ in mean charge.

## Exact comparisons

Index a copy by $V=\{0,1,2,3,4\}$ and write
$C(J)=\sum_{j\in J}H(X_j)-H(X_J)$ for total correlation. Set
$$
\begin{aligned}
 T &= C(V),\\
 L &= \max_{i\ne j}\big[C(V\setminus\{i\})+C(\{i,j\})\big],\\
 L_0 &= \max_{p,q\text{ disjoint pairs}}\big[C(p)+C(q)\big],\\
 b &= \max_{2\le |J|\le3} C(J)/(|J|-1).
\end{aligned}
$$
The [checker](../checks/fresh_memory.py) verifies separation and
the maxima $L=C(0134)+C(02)$ and $L_0=C(13)+C(02)$, using digit
strings for sets. It verifies $L>L_0$ and $L+L_0>8b$.
For projection multiplicities $c_x>0$ the exact factor
$\exp(367H)=367^{367}/\prod_x c_x^{c_x}$ is rational. The checker
compares the squared factors for the candidates defining b and
uses logarithms only for display.

## The window bound

Let $W_i$ be triple i together with the next origin, omitting the
terminal dummy. Each origin except the first occurs twice, and all
other letters occur once. Expanding the entropy identity for D gives
$$
 D=\operatorname{TC}(X)-\sum_i\operatorname{TC}(X_{W_i})
   =6rT-\sum_{c,i} C(J_{ci}),
$$
where $J_{ci}$ is the set of coordinates of copy c in window i.
The last equality uses independence between copies.

For a fixed copy the nonempty intersections form a forest under
overlap. Only successive windows can meet, in one origin. In each
connected component the first intersection contributes all its
letters and each subsequent one adds its size minus one. Hence
$\sum_i (|J_{ci}|-1)_+\le4$.

Write k for the number of origins of this copy. If $k=0$, each
intersection uses at most two tail positions and the pairs are
disjoint, so the saving is at most $L_0$. If a window contains
four letters of this copy, it uses two origins and consumes three
of the four units in the forest bound. At most one more pair can
contribute. It must contain the missing letter and a shared
endpoint of the four-letter window, so the saving is at most L.
In every remaining case the saving is at most $4b$.

Thus for every k the saving is bounded by
$L_0+k(L-L_0)/2$. For positive k the smallest such allowance is
$(L+L_0)/2>4b$, and a four-letter window requires $k\ge2$.
Summing over the copies uses exactly $10r$ origins and gives the
upper bound $r(5L+L_0)$ on savings.

## Attainment

Repeat this order on disjoint groups of six copies. Each row gives
two successive triples with origins in the first position of each.

| First triple | Second triple |
| --- | --- |
| A1 A3 A4 | A0 A2 B2 |
| B0 B3 B4 | B1 F1 F3 |
| C1 C3 C4 | C0 C2 D2 |
| D0 D3 D4 | D1 F0 F2 |
| E1 E3 E4 | E0 E2 F4 |

Each of A through E contributes 0134 in its first window and 02
in a neighboring window. F contributes 13 and 02. At a group
boundary the next origin belongs to a fresh independent copy.

## Advice-dependent orders

Let Q denote the product law and let Z be arbitrary advice with
$I(X;Z)=o(n)$ under Q. In cell z use the conditional law $P_z$
and any permutation determined by z. Put
$K_z=D_{\rm KL}(P_z\Vert Q)$ in the original coordinates. Then
$\mathbb E K_Z=I(X;Z)$. The following estimate holds separately
for each chosen order. Take as local projections S the windows
and the individual origins. By the chain rule in a fixed order
of the copies,
$$
 \sum_S D_{\rm KL}((P_z)_S\Vert Q_S)\le16 K_z.
$$
Indeed, for each copy meeting S its projected conditional
divergence is at most the expected divergence for that whole
copy given all earlier copies. This follows by averaging over
the omitted earlier coordinates and applying data processing
to the current copy, since its reference law is independent
of the past. Each copy meets at most ten windows and five
individual origin projections, giving even the factor 15.

There are $2n$ local terms. Pinsker and Cauchy–Schwarz give
mean total variation at most $\sqrt{16\mathbb E K_Z/(4n)}=o(1)$
over cells and terms. Each alphabet has size at most $7^4$.
Coupling and concavity of binary entropy therefore bound the
sum of mean absolute entropy changes by $o(n)$. The global
entropy in each cell is $6r\log367-K_z$ by uniformity.
In the identity
$$
 D=\sum_i H(X_{W_i})-\sum_{i=2}^n H(s_i)-H(X)
$$
the mean change from using the conditional laws in place of Q
is consequently $o(n)$. Applying the permutation bound in each
cell yields $\mathbb E D(P_Z)\ge r(6T-5L-L_0)-o(n)$.
The fixed order attains the limiting minimum without advice.
This calculation concerns products of the specified witness.
