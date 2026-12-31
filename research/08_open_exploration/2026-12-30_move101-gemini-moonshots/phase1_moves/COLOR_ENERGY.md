# Exact path colors and scalar Lovász energy

The [triangular construction](TRIANGULAR_COLORS.md) reduces
capacity to separate packing in each class of an optimal path
coloring. A tempting relaxation retains an exact coloring but
relaxes each maximum independent set to $0\le x\le\mathbf1_S$
on its class S, satisfying
$$
 x^\top K^{\otimes r}x\le\sum x,
$$
and pins all isolated vertices of the induced cycle power to
weight one. These include all words in S avoiding both endpoints
in every position, since any conflict in S must use a wrap edge.
In particular the relaxed vector meets every product of interior
even-odd pairs with mass exactly one.

For every odd q at least five a single ordered parity coloring
makes this relaxation attain at least $c(q)T^r$ in **every**
class. This holds even requiring the inequality after every
restriction to a subset of coordinates of x (that is, after
zeroing any set of word entries). This concerns one scalar
quadratic inequality and its restrictions. The full theta
program on the induced graph has additional constraints.

## 1. Setup and Upper Bound
Let $q = 2b+1 \ge 5$, $E = \{0,2,\dots,q-1\}$ ($|E|=b+1$), $O = \{1,3,\dots,q-2\}$ ($|O|=b$), and $K = I + \frac{1}{2\cos(\pi/q)} A(C_q)$.
- Since the minimum eigenvalue of $A(C_q)$ is $-2\cos(\pi/q)$, $K \succeq 0$ with diagonal $1$ and nonnegative off-diagonal entries.
- $K\mathbf{1} = \bigl(1 + \frac{1}{\cos(\pi/q)}\bigr)\mathbf{1} = \frac{q}{T}\mathbf{1}$, where $T = \vartheta(C_q) = \frac{q\cos(\pi/q)}{1+\cos(\pi/q)}$.
- For any $x \ge 0$ with $x^T K^{\otimes r} x \le \sum x$, Cauchy–Schwarz in the $K^{\otimes r}$-seminorm gives
  $$\frac{(\sum x)^2}{T^r} = \frac{(\mathbf{1}^T K^{\otimes r} x)^2}{\mathbf{1}^T K^{\otimes r} \mathbf{1}} \le x^T K^{\otimes r} x \le \sum x \implies \sum x \le T^r.$$

---

## 2. Ordered-Tree Parity Coloring
Build a partition of $\{0,\dots,q-1\}^d$ into $2^d$ classes inductively for $d = 0,1,\dots,r$.
- At $d=0$, $S_\emptyset = \{\emptyset\}$ ($N_0 = 1$).
- Given a parent class $S$ at length $d$ of size $N = |S|$, choose a **balanced** sign function $\sigma_S : S \to \{-1,+1\}$ with $\bigl|\sum_{u\in S}\sigma_S(u)\bigr| \le 1$ ($N_+, N_- \in \{\lfloor N/2\rfloor, \lceil N/2\rceil\}$).
- Split $S \times \{0,\dots,q-1\}$ into two children $S^+, S^-$ by switching the appended letter's parity via $\sigma_S$.
  $$(u,a) \in S^+ \iff \bigl(\sigma_S(u)=+1 \wedge a\in E\bigr) \vee \bigl(\sigma_S(u)=-1 \wedge a\in O\bigr), \qquad S^- = (S\times\{0,\dots,q-1\}) \setminus S^+.$$

**Properness.** Two distinct $P_q^r$-adjacent words agree up to their first differing coordinate $d+1$, where their letters are $P_q$-adjacent and hence of opposite parity. Sharing the same prefix $u$ and sign $\sigma_S(u)$, they split into $S^+$ and $S^-$.

**Class sizes.** Since $|E|=\frac{q+1}{2}$, $|O|=\frac{q-1}{2}$, and $|N_+ - N_-| \le 1$,
$$|S^\pm| = \frac{q}{2}N \pm \frac{N_+ - N_-}{2} \in \left\{\left\lfloor \frac{qN}{2}\right\rfloor, \left\lceil \frac{qN}{2}\right\rceil\right\}.$$
By induction, $\bigl|\frac{|S|}{(q/2)^d} - 1\bigr| \le \sum_{j=1}^d \frac{1}{2(q/2)^j} < \frac{1}{q-2}$, so uniformly across all $2^d$ classes at depth $d$.
$$c_1 \left(\frac{q}{2}\right)^d \le |S| \le C_1 \left(\frac{q}{2}\right)^d, \qquad c_1 = \frac{q-3}{q-2},\; C_1 = \frac{q-1}{q-2}.$$

---

## 3. Lovász-Energy Recursion
Write $\|v\|_K = \sqrt{v^T K^{\otimes d} v}$ and $E(S) = \|\mathbf{1}_S\|_K^2$. Let $\mathbf{1} = \mathbf{1}_E + \mathbf{1}_O$, $\Delta = \mathbf{1}_E - \mathbf{1}_O$, and $w_\sigma = \sum_{u\in S} \sigma(u) e_u$. Then
$$\mathbf{1}_{S^\pm} = \mathbf{1}_S \otimes \frac{\mathbf{1}}{2} \;\pm\; w_\sigma \otimes \frac{\Delta}{2}.$$

Draw $\sigma : S \to \{-1,+1\}$ uniformly among balanced assignments. For any distinct $u \neq v \in S$,
$$\mathbb{E}[\sigma(u)\sigma(v)] = \begin{cases} -\frac{1}{N-1} & (N \text{ even}), \\ -\frac{1}{N} & (N \text{ odd}), \end{cases}$$
which is strictly negative. Since $K^{\otimes d}$ has diagonal $1$ and nonnegative off-diagonal entries,
$$\mathbb{E}\bigl[\|w_\sigma\|_K^2\bigr] = \sum_{u\in S} 1 + \sum_{u\neq v\in S} (K^{\otimes d})_{u,v}\,\mathbb{E}[\sigma(u)\sigma(v)] \le N.$$
Hence there exists a single balanced $\sigma_S$ with $\|w_{\sigma_S}\|_K \le \sqrt{N}$. By the triangle inequality, this choice works **simultaneously for both children**.
$$\sqrt{E(S^\pm)} \le \frac{\|\mathbf{1}\|_K}{2}\sqrt{E(S)} + \frac{\|\Delta\|_K}{2}\sqrt{N} = \frac{q}{2\sqrt{T}}\sqrt{E(S)} + \frac{\|\Delta\|_K}{2}\sqrt{N},$$
using $\|\mathbf{1}\|_K^2 = \mathbf{1}^T K \mathbf{1} = q^2/T$ and $\|\Delta\|_K^2 = q - \frac{q-2}{\cos(\pi/q)} \le q$.

Let $M_d = \max_{S \text{ at depth } d}\sqrt{E(S)}$, $\alpha = \frac{q}{2\sqrt{T}}$, $\beta = \sqrt{\frac{q}{2}}$, and $C_2 = \frac{\|\Delta\|_K}{2}\sqrt{C_1}$. Then $M_0 = 1$ and $M_{d+1} \le \alpha M_d + C_2 \beta^d$. Because
$$\frac{2T}{q} = \frac{2\cos(\pi/q)}{1+\cos(\pi/q)} < 1 \quad (q \ge 5),$$
we have $\gamma := \beta/\alpha = \sqrt{2T/q} < 1$. Dividing by $\alpha^{d+1}$ and summing the geometric series gives
$$\frac{M_r}{\alpha^r} \le 1 + \frac{C_2}{\alpha(1-\gamma)} =: C_3 \implies E(S) \le C_3^2 \left(\frac{q^2}{4T}\right)^r \quad \text{for every color class } S.$$

## 4. Every restriction at once

At least half the N words of S have row sum in the principal
submatrix at most $2E(S)/N$. Give those words weight
$N/(2E(S))$ and all others zero. Since $E(S)\ge N$, we may
raise isolated words to one. All are among the retained rows
and have no cross terms with other words of S. Now every
positive-weight row satisfies $(K^{\otimes r}x)_v\le1$.
Nonnegativity preserves this after arbitrary deletions, so
multiplying by the remaining entries and summing yields every
required inequality. Total weight is at least
$$
 \frac{N^2}{4E(S)}\ge\frac{c_1^2}{4C_3^2}T^r.
$$

Even a sublinear bound on how far back the parity decisions
look cannot force an exponential gap in this test. Repeat
independent blocks of length $\lfloor\sqrt r\rfloor$ and one
possibly shorter block. Product colors and product weights
preserve the row bound, and a word is isolated in its product
class exactly when each component is isolated. The constant
factor per block is subexponential overall. This argument
allows a different decision at each prefix within a block.
It does not require use of the same decoder on successive blocks.

## 5. Even a single repeated decoder can pass

In the more restrictive triangular architecture the exact
decoder in the embedding proof depends on the input code.
If testing **all** maps f of that architecture, even a common
map at every interior transition can fool this relaxation.

Assign each m-letter word independently a uniform m-bit label
$f(x)$. For any row v and label i the sum
$$
 \sum_{x:f(x)=i} (K^{\otimes m})_{vx}
$$
has mean $\mu=(q/(2T))^m$ and is a sum of independent variables
in $[0,1]$. The probability of exceeding $2\mu$ is at most
$\exp(-(2\log2-1)\mu)$, using $2^z\le1+z$ on that interval
and Markov's inequality. A union bound over $(2q)^m$ choices
works for large m. Each label also has at least
$(q/2)^m/2$ words simultaneously, by the binomial lower-tail
bound and a union over $2^m$ labels. Fix such a map.

Follow the triangular construction for k blocks with prescribed
colors. Allow all first words with weight $(T/q)^m$ apiece.
At each interior block take **all** words of the required
label, with weight $1/(2\mu)$ apiece. Take the deterministic
terminal word with weight one. Path weights are products. Their
sum is at least $T^m(T^m/4)^{k-2}$. Against any external row,
sum the weighted kernel from the last block back. At the
terminal block the contribution is at most one. At each earlier
block the same upper bound follows by the label estimate or
the constant first-block row sum. Thus every supported row
passes. Raising isolated vertices of the whole color class to
one preserves the bound on supported rows, since those vertices
have no cross terms with the class. This also covers isolated
words omitted from the original support. With $m,k\to\infty$
the rate tends to T. A shorter tail can use one word of each
specified tail parity before raising isolated entries.

The labels here need not decode any separated set of large
translates. Requiring actual decoder structure is a different
premise. Arbitrary maps, however, suffice for the exact
reduction with integral sets.

In fact one may prescribe the shift decoder on the binary
translates of **any** separated base A first, provided unused
entries are free. These translates occupy a fraction at most
$(2T/q)^m=o(1)$. Randomly label only the unused words, and
use only these for the weighted interior transitions. The
kernel sums have no larger mean, and label counts on the unused
set have mean $(1-o(1))(q/2)^m$, so the same bounds hold.
This leaves open tests requiring fixed default values outside
the translates or integral continuation choices.
