# B130 · Two neighboring pair outputs preserve theta

[Balanced covers](ANNEAL.md) · [Packing argument](../G61.md#review) · [Moment criterion](MIXING.md#fourier-criterion) · [Wick verifier](../checks/paths.py)

The single-output test B120 leaves open whether two adjacent outputs sharing a board can force a loss. Here we keep the middle input common to both constraints. We also test the assumption that the frequency law witnessing tightness can be assembled from independent factors on the disjoint scalar ports.

## Both paths

Order three inputs from left to right. The attached outputs in the two cases are the following matrices acting on six scalar coordinates.

```text
root                         terminal
3 1  3  1  0 0               3 -1  1  3  0 0
0 0  3 -1  3 1               0  0  3 -1  1 3
```

These exhaust two adjacent width-two rows in B129 when the incidence graph has no short cycle. They are the root cycle and the two kinds of terminal cycle with the same 45 wiring. Row and board negations remove signs along a tree. Reflect the second coordinate at the left root endpoint to change 36 to 31. Reversal on the root path exchanges endpoints and reflects the second coordinate on the middle board.

**Result.** For each attached graph on $49^3$ inputs,
$$
\vartheta=t^3T^2,\qquad T=\vartheta(C_7),\qquad t=T^3/7.
$$
Thus packing these paths, even with arbitrary signs, gives no strict ratio in the block argument. This does not decide a path with more edges or a tree containing a triple output.

For $J=\{0,\pm1\}$, $S=\{0,\pm1,\pm2\}$, $A=\{(r,s):s,r+s,r-s\in S\}$, use
$$E=D^3\cap H^{-1}J^2,\qquad W=A^3+H^\top S^2.$$
The contribution to zero is unique by direct counting. Use difference representatives in $E$ and frequency representatives in $\{0\}\cup W^c$, modulo negation and, for roots, reversal. The moment matrix $M$ averages $\cos(2\pi d\cdot f/7)$ over the orbit of $f$. A nonnegative solution of $Mz=e_0$ gives equality by the criterion in MIXING. Indeed its characteristic function is one at zero and zero at the other conflicting differences. Pairing with the product kernel forces frequency mass $t^3T^2/49^3$ at zero because no other supported frequency meets $W$.

| Case | Rows | Available columns | Used | Minimum proposed mass | Correction upper bound |
|---|---:|---:|---:|---:|---:|
| Root | 590 | 11080 | 3443 | $>6.13\cdot10^{-7}$ | $<7.58\cdot10^{-11}$ |
| Terminal | 1120 | 19957 | 6448 | $>6.81\cdot10^{-8}$ | $<7.98\cdot10^{-11}$ |

The verifier proposes columns by deleting negative weights from a least-norm solve. For the retained matrix let $Y/s$ be the rounded right inverse, $s=2^{51}$. Approximate $M$ by $N/(o u)$ where $o=2$ for roots and 1 otherwise, $u=10^{14}$. Each entry of $N$ has error at most $2o$ in these units by cubic brackets. Put $b=sou$ and
$$ e=(\#\text{rows})\max |NY-bI|+2o\sum_{ij}|Y_{ij}| . $$
Then $\|MY/s-I\|_\infty\le e/b<1$. The exact solution $(Y/s)(MY/s)^{-1}e_0$ differs from the first column of $Y/s$ by at most $\|Y/s\|_\infty e/(b-e)$ in max norm. All positivity tests use integers. The verifier splits both integer matrices into signed radix-$2^{18}$ digits. Each digit dot product has sum of absolute terms below $2^{53}$, so binary64 products and sums are exact. The signed Horner reconstruction checks the carry before each shift to avoid overflow. Different proposals can be used if they pass the inequalities.

## Correlations are necessary on the root path

[Exact finite tests](../checks/edge_factors.py)

On $n$ boards use invertible scalar coordinates $(L,R)=(3x+y,3x-y)$. Output $i$ is $R_i+L_{i+1}$. Suppose the translation-invariant primal witness, normalized to one at zero, has characteristic function
$$h(L_1)\prod_{i<n} F_i(R_i,L_{i+1})\,g(R_n)$$
for independent probability laws on these frequency groups. It must vanish on every nonzero conflicting difference. Its mass at frequency zero is **at most** $3^{-(n+1)}$.

Let $A_i$ be the reachable magnitudes of $L_i$ before testing board $i$. Earlier boards must lie in $D$, earlier outputs in $J$, and all factors through $F_{i-1}$ (including $h$) must be nonzero. Both signs are reachable by inversion. Zero is always reachable. Magnitude two is impossible since $(L,R)=(\pm2,0)$ is allowed and appending zeros gives a forbidden witness value. Thus states in order are $0,01,03,013$ where digits list magnitudes. Direct enumeration gives exactly $B_i=A_i\cup\{2\}$ as possible outgoing magnitudes of $R_i$.

The left factor must vanish outside $A_1$ in magnitude, the right on nonzero magnitudes of $B_n$. For a transition $A_i\to A_{i+1}$ the edge factor must vanish when
$$
 |r|\in B_i,\quad r+l\in J,\quad
 (|l|\notin A_{i+1}\ \text{or}\ (l=0,\ r\ne0)).
$$
The second alternative again appends zeros. For any factor with a set of $q$ points whose pairwise nonzero differences are forced zeros, its origin mass is at most $1/q$. Indeed the expectation of the squared modulus of the sum of the corresponding characters is $q$, with the origin contributing $q^2$ times that mass.

The checker constructs such sets with sizes $(7,3,3,2)$ on the left, $(2,3,3,7)$ on the right, and the following transition sizes in state order.
$$
\begin{pmatrix}4&2&3&2\\6&3&5&3\\6&3&3&2\\14&6&6&4\end{pmatrix}.
$$
Use weights $w=(1,3/2,3/2,9/4)$. The mass bounds are at most $2w(A_1)/9$, $1/(2w(A_n))$, and $w(A_{i+1})/(3w(A_i))$ respectively. Multiplying proves the claim. For $n\ge2$ this is strictly below the desired
$$
(t/49)(tT/49)^{n-1},
$$
since $T>63/19$ gives $27T^7>343^2$ and $3T^4>343$. Convex mixtures of individually feasible products obey the same bound. Correlated witnesses are essential even for the short tight examples. We have no upper bound of this form for unrestricted witnesses.
