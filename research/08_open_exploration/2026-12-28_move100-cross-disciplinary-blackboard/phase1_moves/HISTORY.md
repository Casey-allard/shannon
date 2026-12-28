# Four conditional pair draws reach the discrete benchmark at positive separation

[PINNING](PINNING.md) draws all five words independently given one window. [B94](CEILING.md) shows why its Jensen estimate loses in the exponent. We keep the five-word target law unchanged and factor only the **next pair** given the words already retained. At each step we change the observation and the posterior. This uses the pair construction of [PAYMENT](PAYMENT.md) with a different conditional reference at every step. It needs no role detector assumption.

## Result

Use the kernel $K$, weight $W$, count $Z$ and discrete partition root $L_*(R)$ of [CLOSURE](CLOSURE.md) for the five-clique. Let $Z_\rho$ count only tuples with at least $\rho n$ twos (cyclic distance two) on **each** of the ten pairs. For any sequence of separated codes of limiting rate $R\ge3.25$,
$$
 \boxed{\displaystyle
 \liminf Z_\rho^{1/n}\ \ge\ L_*(R)
 \quad\text{if}\quad
 0<\rho<\frac{(0.7910-\log(7/R))^2}{2\log^2 2}.} \tag{1}
$$
In particular $\rho=0.00058$ works throughout this range, and $\rho=0.00204$ works at hypothetical theta rate. At that rate the right side exceeds $0.0089423476$. [The checks](../checks/history.py) certify the radii. At the former target $\rho=0.01$, the universal [pinned estimate](PINNING.md) remains in force. The smaller radius is an explicit limitation. Even the full discrete benchmark at 1% would remain below the [typical translated tree](SPLITS.md) value. Nothing here decides capacity.

Write $\pi=W/\sum W$ on ordered letter tuples and $P=\pi^{\otimes n}$ on five words. For $M=|C|$ set $a_n=\log7-(\log M)/n$. It suffices to prove that five memberships and all ten separations have $P$-probability at least $e^{-5na_n-o(n)}$. Multiplication by $(\sum W)^n/M$ gives (1).

## Conditional reference

At any site let $h$ be the ordered history of $j$ letters, $0\le j\le3$. Use the marginal of $\pi$ on this history and the next two letters, summing out unused letters. On every possible history write
$$
 p_h(x,y)=P(x,y\mid h)=\sum_f L_{xf} L_{yf},\quad
 c_f=\sum_x L_{xf},\quad m_h(f)=c_f^2,\quad
 v_{hf}(x)=L_{xf}/c_f.
$$
The factor is nonnegative. Use the observation channel $V_h(f\mid x)=c_f L_{xf}/p_h(x)$ with $p_h(x)=\sum_y p_h(x,y)$. Thus the reference draws $f$ from $m_h$, then $x,y$ independently from $v_{hf}$. The posterior of $f$ given $h,x,y$ is $b_h(f\mid x,y)=L_{xf}L_{yf}/p_h(x,y)$.

* At the empty history take $a,b$ to be the probabilities of distances one and two in the pair. Put $y=(1+\sqrt{1-2a})/2$ and choose $x\le z$ with $x+z=1-y,\ xz=b/2$. Use all shifts and reflections of the vector $(x,y,z)$ on three consecutive letters, divided by $\sqrt{14}$ as columns. Indeed two independent draws have distance probabilities $2y(1-y),2xz$, and symmetry determines the pair.
* Otherwise translate the first letter to zero and use offsets in $[-2,2]$. Reflect to the lexicographically smaller history, retaining the original orientation in a tie. Use all letters within two of every fixed letter. These form an interval. The pair matrix on it is banded with bandwidth two. Take its ordinary Cholesky factor and the one obtained in reverse order with rows restored. Concatenate and divide by $\sqrt 2$. All needed pivots and entries within the lower band are strictly positive by the finite check.

Every component is supported on at most three consecutive letters. The construction is a product across sites for a fixed history of words $H$.

## Actual draws

Start with $Q_1$ uniform on the code. Given $Q_{j+1}$ call its first $j$ words $H$ and its last word $X$. Write $q_H$ for the conditional law of $X$ and $p_H$ for the corresponding reference. Generate $F$ from $X$ using the product channel $V_H$. Disclose $U=X_S$ on a deterministic set $S=S(H)$ of at most $\lceil\sqrt n\rceil$ positions selected below. Draw $Y$ afresh from the actual posterior of $X$ given $H,F,U$. Keep $H,X,Y$ as $Q_{j+2}$, forgetting the frame and pins. In particular

* $H,X$ and $H,Y$ both have law $Q_{j+1}$. Even $F$ given $H,Y$ has the original product channel law.
* Conditional on $H,F,U$, the two active words are iid. Every sampled tuple lies in the reference support and all sampled words belong to the code.
* For each $H$ choose pins as in [PINNING](PINNING.md). Greedily reveal the site maximizing $\sum_i I(X_i;X_k\mid F,U,H=h)$ at fixed history of words $h$. This sum is the drop of total single-site conditional entropy. Among the first $\lceil\sqrt n\rceil$ stages some stage has $\sum_{i,k}I(X_i;X_k\mid F,U,H=h)=O(n^{3/2})$. Use that stage. The pin surprise $-\log Q(U\mid H,F)$ is $o(n)$ with high probability by counting the possible pins.

In particular a sum over sites of any fixed bounded function of $(h_i,X_i,Y_i,F_i)$ changes by $o(n)$ in probability upon interchanging $X,Y$. Indeed its difference has zero conditional mean. Given the context the joint two-word divergence between a pair of sites and the product of their marginals is twice the single-word mutual information. Pinsker and averaging bound the expected conditional variance of the normalized sum by $o(1)$. This also gives concentration of the fraction of twos around its conditional mean.

## Exact likelihood accounting

Put $\ell_H(x)=\log(q_H(x)/p_H(x))$, now for words. Under the augmented draw define
$$
 A=\frac{Q(F\mid H)}{m_H(F)},\qquad
 B=\frac{Q(F\mid H,X,Y)}{b_H(F\mid X,Y)} .
$$
Both denominators use products over sites. With $HX$ denoting the extended history, Bayes' rule gives exactly on the sampled support
$$
 \ell_{HX}(Y)=\ell_H(Y)-\log A-\log B-\log Q(U\mid H,F). \tag{2}
$$
Indeed in the actual law of $(F,X,Y)$ given $H$ the numerator is $q_H(X)V_H(F\mid X)q_H(Y)V_H(F\mid Y)$ on equal pin values and the denominator is $Q(F\mid H)Q(U\mid H,F)$. In the reference omit the pins and use $p_H,m_H$. Cancel the first word's ratio and condition on the pair. In particular both $\log A,\log B$ are at least $-o(n)$ with high probability, by Markov on their reciprocals. Inducting from $\ell_\emptyset=na_n$ gives each new conditional likelihood at most $na_n+o(n)$ with high probability. Thus the joint log likelihood of $Q_5$ relative to $P$ is at most $5na_n+o(n)$ with high probability.

## Backward tests for the posterior entropy

For each target stage $d=1,2,3,4$ we give a separate deterministic certificate for the **same draws**. Lower-case arguments below refer to one site. At each node $h$ with $|h|<d$ choose real $r_h(f)$ with
$$
 \sum_f m_h(f)e^{r_h(f)}\le1 .
$$
At depth $d-1$ put $g_h(x,f)=-\log v_{hf}(x)$ on support. At shallower nodes require
$$
 \sum_f b_h(f\mid x,y)\exp[(g_h(x,f)+g_h(y,f))/2]
 \le \exp[(a_{hx}(y)+a_{hy}(x))/2] \tag{3}
$$
for each supported pair, where the recursively computed score at every node is
$$
 a_h(x)=\mathbb E_{f\sim V_h(\cdot\mid x)}[r_h(f)+g_h(x,f)].
$$
These scores are unrelated to $a_n$ above. The verified lower bounds on $\min_x a_\emptyset(x)$ in order are $0.8995,\ 0.8334,\ 0.8060,\ 0.7910$.

To see why they suffice, $\log A$ is at least the sum of the $r$ tests minus $o(n)$ in probability. Under the actual law conditional on $H$, the expectation of $\exp(\sum r)/A$ is at most one. Likewise by (3), conditional on $H,X,Y$, $\log B$ is at least the sum of the symmetrized differences $g-a_{\rm child}$ minus $o(n)$ in probability. The empirical swap estimate lets us replace those differences by $g_h(y,f)-a_{hx}(y)$. Applying the product channel concentration given $H,Y$ to $r+g$ in (2) now gives
$$
 \ell_{HX}(Y)-\sum_i a_{h_i x_i}(y_i)
 \le \ell_H(Y)-\sum_i a_{h_i}(y_i)+o(n).
$$
The right side has the previous-stage law. Induct over the fixed number of steps. At the target stage the posterior surprise is exactly
$$
 -\log Q(X\mid H,F,U)=
 \sum_i -\log v_{h_i f_i}(x_i)-\ell_H(X)+\log A+\log Q(U\mid H,F).
$$
Use the $r$ test again and conditional concentration given $H,X$. The posterior surprise is at least $n(\min_x a_\emptyset(x)-a_n)-o(n)$ with high probability. This implies the same lower bound for entropy in typical contexts up to $o(n)$, since the conditional probability of the good event tends to one in probability and surprise is nonnegative.

## All pairs

Given a context, each posterior word lives in a product of triples. By the disjoint sign cylinders in [PINNING](PINNING.md), posterior entropy $H_0$ yields expected fraction of twos at least $(H_0/n)^2/(2\log^2 2)$ on the new pair. The pinned variance estimate therefore gives the desired separation with probability tending to one. Earlier pairs retain their laws, and pairs between older words and the new word have the same laws as their counterparts with the previous active word. A finite union bound gives all ten separations. Restrict $Q_5$ to this event and the high-probability likelihood bound, then change measure to $P$. This proves (1).

## Certificate

[history_dual.txt](../checks/history_dual.txt) gives stage, canonical history (star for empty), then $r$ in column order and, at internal nodes only, $g$ in row-major order skipping zero entries. Divide integers by 100000. The empty-history columns start with right shifts by $0,\ldots,6$ of the vector beginning at zero, followed by the row reversal. Stage one uses zero $r$. The search maximized the minimum root score under the exponential inequalities using a numerical conic solver. Its status and rounding are immaterial to the proof.

[history.py](../checks/history.py) normalizes each $r$ by subtracting its log moment. Working up from the leaves it subtracts a nonnegative upper bound for the worst log violation of (3) from every $g$ at that node. It verifies the corrected root scores using decimal interval arithmetic. The only algebraic input $u$ is bracketed at the unique root of $u^3-2u^2-u+1$ in $[1/2,1]$. All operations including square roots and natural logs and exponentials are widened outwards. The verifier needs no optimizer.

## Why change the observation?

A tempting alternative disintegrates $\pi$ over a single shared consecutive triple, retaining exchangeability of the five letters conditional on that triple. It then requires that after fixing three letters, the last pair have a PSD matrix inside the triple. This is strictly less to ask of the conditional law than an iid mixture, yet impossible here.

Average the proposed allocation over heptagon rotations and reflections, retaining the triple index. PSD is preserved on the **unnormalized** conditional pair matrices. Write $b=K(0)$ and index a triple by $0,1,2$. For a tuple $s$ supported there let $R(s)$ be its weight $W(s)/b^{10}$ times the share assigned to this triple. By symmetry there are only three parameters.

* When both endpoints occur, the triple is unique so its share is one.
* When only one letter occurs, the share is $x_0$ if at an endpoint and $1-2x_0$ if at the center.
* For just two adjacent letters, let $j$ be the number at the endpoint. The share is $x_j$ for $j=1,2$ and $1-x_{5-j}$ for $j=3,4$, since switching to the other covering triple exchanges endpoint and center.

For $h=000,001,011,111$ let $A_h=(R(hij))_{i,j=0}^2$. With the following rows $w_h$ in that order,
$$
 10^6 w_h =
 \begin{pmatrix}
 11716&-156203&915285\\
 57482&-108267&349844\\
 -118&141&-299\\
 -10747&8285&-10747
 \end{pmatrix}_{h,\cdot},
$$
the sum $\sum_h w_h^\top A_h w_h$ is less than $-0.000912$ at every corner of $[0,1/2]\times[0,1]^2$ by [interval replay](../checks/history.py). By affinity the same holds throughout. This excludes simultaneous PSD. The obstruction does not cover ordered, nonexchangeable conditional allocations or a history-dependent sequence of frames.
