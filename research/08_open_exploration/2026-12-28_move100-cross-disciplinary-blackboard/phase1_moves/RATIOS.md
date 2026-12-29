# Complement powers test external capacity ratios

B170 rules out an almost affine construction on parallel lanes. Change the question to the optimal cost of compensating for some lanes, allowing arbitrary nonlinear codes. Let $X,Y$ be nonempty graphs, $Y$ vertex-transitive, $N=|Y|$ and $Z_b=\overline{Y^b}$, taking the complement after the strong power. Define
$$
 q(X,Y)=\inf_{W\ne\varnothing}\frac{\Theta(XW)}{\Theta(YW)}.
$$
This uses capacities in both places. The [relative fractional independence number](https://www.sciencedirect.com/science/article/pii/S0012365X26003596) uses independence numbers.

**Theorem.** With $W_b=X^{b-1} Z_b$,
$$
 q(X,Y)=\lim_b\frac{\Theta(X^b Z_b)^{1/b}}{N}
 =\lim_b\frac{\Theta(XW_b)}{\Theta(YW_b)}
 =\inf_{f\in\mathcal L}\frac{f(X)}{f(Y)},
$$
where $\mathcal L$ consists of the successively minimizing points of [Transfer](TRANSFER.md#a-spectral-point-with-exact-regularized-complement-values).

### Direct proof

The diagonal and theta give $\Theta(Y^b Z_b)=N^b$. Telescoping $b$ replacements of $Y$ by $X$ therefore gives $\Theta(X^b Z_b)\ge N^b q(X,Y)^b$. Conversely, for every fixed $W$ the [translated join](TRANSFER.md#a-spectral-point-with-exact-regularized-complement-values) gives
$$
 \alpha(Y^b W^b)\Theta(X^b Z_b)\le N^b\Theta(XW)^b.
$$
Indeed join copies of the first code along $Y^b$ to an arbitrary code on repeated $X^b Z_b$ blocks. Take roots and then the infimum over $W$ to prove the first limit.

For $0\le i\le b$ put $C_i=\Theta(X^i Y^{b-i} Z_b)$. Then $C_i^2\ge C_{i-1} C_{i+1}$ by supermultiplicativity and the power law. Thus $C_{i+1}/C_i$ decreases weakly, with every ratio at least $q$. The mean log excess over $\log q$ tends to zero by the first limit. Consequently for every fixed $0<\epsilon<1$,
$$
 C_{i+1}/C_i\longrightarrow q(X,Y)
 \quad\text{uniformly for } \epsilon b\le i<b.
$$
Indeed the excess at $i$ is bounded by the total excess divided by $i+1$. In particular $i=b-1$ gives the asserted external graph. Independent review suggested this increment argument for the heptagon application. The initially considered opposite endpoint $i=0$ is unjustified. A single exceptional first increment is consistent with concavity and vanishing mean excess.

For the spectral formula choose $f$ minimizing $XW$ first. Then $\Theta(XW)/\Theta(YW)\ge f(X)/f(Y)$. Conversely at any selected $f$, take graphs $W$ with $\Theta(YW)/f(W)\to f(Y)$ as in Transfer and use $\Theta(XW)\le f(X)f(W)$. This last argument works without transitivity.

### How many matched pairs must be supplied?

Set $G=C_7$, $H=\overline G$, $A=GH$ and now $Y=A$, $N=49$. Put
$$
 D=\sup_W\frac{\Theta(AW)}{\Theta(W)}=\sup_{f\in\mathcal L} f(A)=1/q(K_1,A).
$$
The diagonal gives $D\ge7$. Use $X=K_1$ in the theorem. For every $0\le t\le b$,
$$
 \Theta(A^{b-t}Z_b)=49^b D^{-t}\exp(o(b)),
$$
uniformly, since the partial log excess is bounded by the total. More precisely, adding one $A$ to $A^j Z_b$ multiplies capacity by $D+o(1)$ uniformly for $0\le j\le(1-\epsilon)b$, by the increment estimate with $i=b-j-1$ and $\epsilon/2$ for large $b$.

There is also an exact construction with $b-t$ paid pairs:
$$
 \Theta(A^{b-t} Z_b)\ge49^{b-t}\Theta(Z_t),
$$
with $Z_0=K_1$. In every row use the diagonal on the paid slots and any code in the remaining $Z_t$ slots across rows. If the external paid letters are confusable throughout, their copies create no strict adjacency in the disjunctive graph. Distinct residual words therefore separate. For identical residual words any changed paid letter separates in the disjunctive graph unless already separated externally. This achieves the exponential formula for proportional $t$.

The reviewer supplied the exact one-shot comparison $\alpha(A^{b-t}Z_b)=49^{b-t}6^t$. Use the same construction with a clique of $A^t$. For the reverse restrict external labels to a uniformly translated maximum clique of size $6^{b-t}$, leaving at most $6^b$ occurrences by projection to $Z_b$. Average the restriction. The same argument works for general transitive $Y$ with $N,\omega(Y)$ in place of $49,6$.

Thus reaching the theta rate $49^b/7^t$ up to subexponential loss for even one fixed positive unpaid fraction requires $D=7$. Conversely $D=7$ forces $\Theta(Z_b)=7^b$ at every length by telescoping and theta. If $D>7$, the explicit $Z_b$ expose an asymptotic one-pair capacity gain even though $\alpha(A Z_b)\le7\Theta(Z_b)$ by the [one-pair delay](TRANSFER.md#delaying-the-second-component). A one-shot inequality cannot be iterated as a capacity inequality without another argument.

### Scope

The original conversion only requires $s=\min_{f(G)=c} f(A)=7$, with $c=\Theta(G)$. We have $7\le s\le D$ since one can select $G$ then $A$. Thus a universal gain alone would not settle the restricted question. For the pentagon the known square gives $s=5$ directly, without an assumption on $D$. The ratio proof uses neither a product formula for arbitrary capacities nor theta equality for any individual factor. It allows keyed nonlinear codes and graphs with a Haemers gap.

### The required endpoint

Instead set $Y=G$, $X=G^2$, $B_b=\overline{G^b}$ and
$$
 L_b(k)=\Theta(G^{b+k}B_b)/(7^b c^k).
$$
Here $q(G^2,G)=c$ by supermultiplicativity and the power law. For all nonnegative $b,k$ we have
$$
 1\le L_b(k)\le\min\{(R_G/c)^k,c^b/\alpha(G^b)\}.
$$
The first upper bound uses a spectral point with values $R_G,7/R_G$ on $G,H$ from [G82](../G82.md#mixed-capacity-and-the-diagonal), since $H^b$ is a spanning subgraph of $B_b$. The second uses the fractional clique cover of $B_b$, or restrict the $B_b$ labels in each repetition to a random translate of a largest clique and project. Monotonicity in $k$ follows from supermultiplicativity. Monotonicity in $b$ follows from the paid diagonal construction with $Y=G$, keeping the additional external $G^k$ words unchanged. In a row with confusable external letters, the paid coordinates never block a residual separation. If the external letters already separate, they still do so.

Thus $R_G=c$ iff $L_b(1)=1$ for **any one** $b\ge1$, equivalently for all of them. Indeed $L_1(1)=1$ is precisely [Transfer's common-minimum test](TRANSFER.md#one-fixed-graph-detects-a-rate-change). The missing upper estimate is at the **first** increment, whereas the theorem computes increments with $k\ge\epsilon b$. More quantitatively, for $k\ge1$ concavity gives
$$
 0\le\log L_b(k)-\log L_b(k-1)\le
 \frac{b\log c-\log\alpha(G^b)}{k}.
$$
A strict first increment would persist at every width even as the bulk increments converge to zero. At one shot $\alpha(G^{b+1}B_b)\le 7^b c$ by [Diagonal](DIAGONAL.md), so a genuine excess must use joint coding over repetitions.
