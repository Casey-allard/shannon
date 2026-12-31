# A uniform loss of information under the Lovász walk

The common differences in [slice frames](SLICE_FRAME.md) have
to be tested on the same word distribution. We get a quantitative
comparison for **every** distribution, even with conflicting words.
In the notation of [adaptive gain](ADAPTIVE_GAIN.md), after a
second step the soft gain is at most 9/10 of its initial value.
Each further step obeys the same estimate. This strengthens the
comparison by PSD order. It is a relative estimate and leaves
open whether the hard gain per letter is bounded away from zero.

We first give equivalent formulations for arbitrary input weights,
codes and entropy. The contraction proof below is independent of
the rounding identity. All logarithms are natural.

## Setup

Let $A$ be the adjacency matrix of $C_7$, $u = \frac{1}{2\cos(\pi/7)}$, and $P = I + u A$ be the Lovász umbrella Gram matrix of $C_7$, with row sum $s = 1 + 2u$ and $T = \vartheta(C_7) = 7/s$. For integers $n \ge 1$ and $\ell \ge 2$, set $V = \mathbb{Z}_7^n$ and
$$
K = \left(\frac{P^\ell}{s^{\ell-1}}\right)^{\otimes n} \in \mathbb{R}_{\ge 0}^{V \times V}.
$$
Since $P$ is symmetric, entrywise nonnegative, and positive semidefinite with positive diagonal, $K$ is symmetric, entrywise nonnegative, and positive semidefinite with $K_{x,x} > 0$.

Let $B \in \{0, 1\}^{V \times V}$ be the confusability matrix including loops. Here $B_{x,y} = 1$ if $x_i - y_i \in \{-1, 0, 1\} \pmod 7$ for all $i \in [n]$, and $B_{x,y} = 0$ otherwise. A subset $C \subseteq V$ is *separated* (an independent set in $C_7^{\boxtimes n}$) if and only if $B_{x,y} = \delta_{x,y}$ for all $x, y \in C$.

For $g \in \mathbb{R}_{\ge 0}^V$, write $h = Bg$ and let $g \circ h^a \in \mathbb{R}_{\ge 0}^V$ have entries $(g \circ h^a)_x = g_x h_x^a$ when $g_x > 0$ (in which case $h_x \ge B_{x,x} g_x = g_x > 0$) and $0$ when $g_x = 0$.

---

## 1. Exact Norm Identity

**Theorem 1.** *For every $a \in [0, 1]$,*
$$
\Lambda_a
:= \sup_{\substack{g \ge 0 \\ g \ne 0}} \frac{(g \circ h^a)^T K (g \circ h^a)}{(g^T B g)^{1+a}}
= \max_{C \text{ separated}} \max_{\substack{z \ge 0,\; z \ne 0 \\ \operatorname{supp}(z) \subseteq C}} \frac{z^T K z}{\|z\|_{2/(1+a)}^2}.
$$

**Proof.** Let $M_*$ denote the right-hand side.

*Lower bound ($\Lambda_a \ge M_*$).* Let $C \subseteq V$ be separated and let $z \ge 0$ be nonzero with $\operatorname{supp}(z) \subseteq C$. Define $g \in \mathbb{R}_{\ge 0}^V$ by $g_x = z_x^{1/(1+a)}$ for $x \in C$ and $g_x = 0$ for $x \notin C$. Because $C$ is separated, $h_x = (Bg)_x = g_x$ for every $x \in C$. Hence $g \circ h^a = z$ and
$$
g^T B g = \sum_{x \in C} g_x^2 = \sum_{x \in C} z_x^{2/(1+a)} = \|z\|_{2/(1+a)}^{2/(1+a)},
$$
so $(g^T B g)^{1+a} = \|z\|_{2/(1+a)}^2$ and $\frac{(g \circ h^a)^T K (g \circ h^a)}{(g^T B g)^{1+a}} = \frac{z^T K z}{\|z\|_{2/(1+a)}^2}$. Taking the maximum over $C$ and $z$ yields $\Lambda_a \ge M_*$.

*Upper bound ($\Lambda_a \le M_*$).* Fix any nonzero $g \in \mathbb{R}_{\ge 0}^V$, set $U = \{x \in V : g_x > 0\}$, and let $h = Bg$. Assign independent exponential random variables $\tau_x \sim \operatorname{Exp}(g_x)$ (with rate $g_x$) to the vertices $x \in U$, and form the random subset of local minima
$$
C = \{x \in U : \tau_x < \tau_y \text{ for all } y \in U \setminus \{x\} \text{ with } B_{x,y} = 1\}.
$$
Almost surely all $\tau_x$ are distinct, so $C$ is separated since no two confusable vertices can both be strictly smaller than the other. For each $x \in U$, the probability that $\tau_x$ is the minimum among $\{\tau_y : y \in U,\; B_{x,y} = 1\}$ is
$$
\Pr[x \in C] = \frac{g_x}{\sum_{y \in U : B_{x,y} = 1} g_y} = \frac{g_x}{h_x}.
$$
Define the random vector $Z \in \mathbb{R}_{\ge 0}^V$ supported on $C$ by $Z_x = h_x^{1+a}\mathbf{1}_{x \in C}$ for $x \in U$ and $Z_x = 0$ for $x \notin U$. Then
$$
\mathbb{E}[Z_x] = h_x^{1+a} \frac{g_x}{h_x} = (g \circ h^a)_x \qquad \text{for all } x \in U,
$$
so $\mathbb{E}[Z] = g \circ h^a$. Since $K \succeq 0$, the seminorm $\|v\|_K = (v^T K v)^{1/2}$ satisfies the triangle inequality. By the triangle inequality and the definition of $M_*$ on the separated support $C$ of $Z$,
$$
\|g \circ h^a\|_K = \|\mathbb{E}[Z]\|_K \le \mathbb{E}\big[\|Z\|_K\big] \le M_*^{1/2}\,\mathbb{E}\big[\|Z\|_{2/(1+a)}\big].
$$
Because $a \in [0, 1]$, the exponent $(1+a)/2$ lies in $[1/2, 1]$, so $t \mapsto t^{(1+a)/2}$ is concave on $[0, \infty)$. Applying Jensen's inequality gives
$$
\mathbb{E}\big[\|Z\|_{2/(1+a)}\big]
= \mathbb{E}\!\left[\left(\sum_{x \in C} h_x^2\right)^{(1+a)/2}\right]
\le \left(\mathbb{E}\!\left[\sum_{x \in C} h_x^2\right]\right)^{(1+a)/2}
= \left(\sum_{x \in U} h_x^2 \frac{g_x}{h_x}\right)^{(1+a)/2}
= (g^T B g)^{(1+a)/2}.
$$
Combining the two displays and squaring yields $(g \circ h^a)^T K (g \circ h^a) \le M_*(g^T B g)^{1+a}$. Taking the supremum over $g$ gives $\Lambda_a \le M_*$. $\blacksquare$

---

## 2. Entropic Coupling Formula

For a probability distribution $p \in \Delta(V)$, let $\Pi(p, p)$ be the set of probability distributions $\pi$ on $V \times V$ with both marginals equal to $p$, and let $H(p) = -\sum_{x \in V} p_x \log p_x$ and $H_\pi(Y \mid X) = H(\pi) - H(p)$. For any symmetric matrix $A \in \mathbb{R}_{\ge 0}^{V \times V}$ with positive diagonal, define
$$
J_A(p) = \max_{\pi \in \Pi(p, p)} \left( H_\pi(Y \mid X) + \sum_{x, y \in V} \pi(x, y) \log A_{x, y} \right),
$$
with the convention $0 \log 0 = 0$ (a positive coefficient on a zero kernel entry gives negative infinity, so any maximizing $\pi$ is supported on $\{(x,y) : A_{x,y} > 0\}$).

**Theorem 2.** *For every $a \in [0, 1]$,*
$$
\log \Lambda_a = \sup_{p \in \Delta(V)} \Big( J_K(p) - (1-a) J_B(p) - a H(p) \Big).
$$

**Proof.**

*Upper bound ($\sup_p \le \log \Lambda_a$).* Fix $p \in \Delta(V)$ and let $U = \{x \in V : p_x > 0\}$. Consider the function $\Phi : \mathbb{R}^U \to \mathbb{R}$ defined by
$$
\Phi(u) = \frac{1}{2} \sum_{x, y \in U} B_{x, y} e^{u_x + u_y} - \sum_{x \in U} p_x u_x.
$$
Since $B_{x,y} \ge 0$, $\Phi$ is convex. Because $B_{x,x} = 1$ and $p_x > 0$ on $U$,
$$
\Phi(u) \ge \sum_{x \in U} \left(\frac{1}{2} e^{2 u_x} - p_x u_x\right) \to +\infty \quad \text{as } \|u\| \to \infty,
$$
so $\Phi$ attains a global minimum at some $u^* \in \mathbb{R}^U$. Setting $g_x = e^{u^*_x}$ for $x \in U$ and $g_x = 0$ for $x \notin U$, the stationarity condition $\nabla \Phi(u^*) = 0$ and the symmetry of $B$ give
$$
g_x h_x = g_x (Bg)_x = \sum_{y \in U} B_{x, y} e^{u^*_x + u^*_y} = p_x \qquad \text{for all } x \in U.
$$
In particular, $g^T B g = \sum_{x \in U} g_x h_x = 1$.

Define the symmetric coupling $\sigma(x, y) = B_{x,y} g_x g_y$ on $U \times U$. Its marginals are $\sum_y \sigma(x, y) = g_x h_x = p_x$, so $\sigma \in \Pi(p, p)$, and
$$
J_B(p) \ge H_\sigma(Y \mid X) + \sum_{x, y} \sigma(x, y) \log B_{x, y}
= -H(p) + \sum_{x, y} \sigma(x, y) \log \frac{B_{x, y}}{B_{x, y} g_x g_y}
= -H(p) - 2 \sum_{x \in U} p_x \log g_x.
$$
Next, set $v = g \circ h^a$ and define the probability distribution $\mu(x, y) = \frac{K_{x, y} v_x v_y}{v^T K v}$ on $U \times U$. For any $\pi \in \Pi(p, p)$ supported on positive entries of K, nonnegativity of relative entropy $D_{\mathrm{KL}}(\pi \| \mu) \ge 0$ gives
$$
0 \le \sum_{x, y} \pi(x, y) \log \frac{\pi(x, y)}{\mu(x, y)}
= -H(\pi) - \sum_{x, y} \pi(x, y) \log K_{x, y} - 2 \sum_{x \in U} p_x \log v_x + \log(v^T K v).
$$
Rearranging, subtracting $H(p)$, and maximizing over $\pi \in \Pi(p, p)$ yields
$$
J_K(p) \le \log(v^T K v) - H(p) - 2 \sum_{x \in U} p_x (\log g_x + a \log h_x).
$$
Since $1 - a \ge 0$, combining the bounds on $J_K(p)$ and $J_B(p)$ gives
$$
\begin{aligned}
J_K(p) - (1-a) J_B(p) - a H(p)
&\le \log(v^T K v) - 2a H(p) - 2a \sum_{x \in U} p_x (\log g_x + \log h_x) \\
&= \log(v^T K v) = \log \frac{(g \circ h^a)^T K (g \circ h^a)}{(g^T B g)^{1+a}} \le \log \Lambda_a,
\end{aligned}
$$
where the equality uses $g_x h_x = p_x$, so $\sum_{x \in U} p_x (\log g_x + \log h_x) = \sum_{x \in U} p_x \log p_x = -H(p)$, and $g^T B g = 1$.

*Lower bound ($\log \Lambda_a \le \sup_p$).* By Theorem 1, choose a separated set $C \subseteq V$ and a nonzero $z \in \mathbb{R}_{\ge 0}^V$ supported on $C$ such that $\frac{z^T K z}{\|z\|_{2/(1+a)}^2} = \Lambda_a$. Define the symmetric probability distribution
$$
\pi(x, y) = \frac{K_{x, y} z_x z_y}{z^T K z}
$$
on $C \times C$, and let $p \in \Delta(V)$ be its common marginal, $p_x = \sum_y \pi(x, y)$. Since $\operatorname{supp}(p) \subseteq C$ and $C$ is separated, the only coupling in $\Pi(p, p)$ supported on $\{(x,y) : B_{x,y} = 1\}$ is the diagonal coupling $\delta_{x,y} p_x$, which has conditional entropy $0$ and $\log B_{x,x} = 0$; hence $J_B(p) = 0$.

Using $\pi \in \Pi(p, p)$ to lower-bound $J_K(p)$, we obtain
$$
\begin{aligned}
J_K(p) - (1-a) J_B(p) - a H(p)
&\ge H(\pi) - (1+a) H(p) + \sum_{x, y} \pi(x, y) \log K_{x, y} \\
&= \sum_{x, y} \pi(x, y) \log \frac{K_{x, y}}{\pi(x, y)} - (1+a) H(p) \\
&= \log(z^T K z) - 2 \sum_x p_x \log z_x + (1+a) \sum_x p_x \log p_x.
\end{aligned}
$$
Let $q \in \Delta(V)$ be the probability distribution $q_x = z_x^{2/(1+a)} / \|z\|_{2/(1+a)}^{2/(1+a)}$. Then
$$
(1+a)\sum_x p_x \log p_x - 2\sum_x p_x \log z_x
= (1+a) D_{\mathrm{KL}}(p \| q) - \log \|z\|_{2/(1+a)}^2
\ge -\log \|z\|_{2/(1+a)}^2.
$$
Therefore
$$
J_K(p) - (1-a) J_B(p) - a H(p) \ge \log \frac{z^T K z}{\|z\|_{2/(1+a)}^2} = \log \Lambda_a. \qquad \blacksquare
$$

---

## 3. Contraction at every step

Let $L_j=(7(P/s)^j)^{\otimes n}$ for integer $j\ge1$ and let
$E_j(g)=g^\top L_j g$ for any word probability g. Define
$G_j(p)=J_{L_j}(p)-H(p)$. The two comparisons are
$$
 E_{j+1}(g)\le E_j(g)^{9/10},\qquad
 0\le G_{j+1}(p)\le (9/10)G_j(p).
$$
They have no dimension dependent factor. The use of an entropy
and energy comparison is related to the
[hypercube work of Polyanskiy and Samorodnitsky](https://arxiv.org/abs/1606.07491).
Here two Fourier modes are killed and the argument uses only
the remaining five modes.

### Energy for arbitrary weights

Use the Fourier convention in [G285](TERNARY_FILTERS.md).
Put $S=\{0,\pm1,\pm2\}$ and
$r_b=(1+2u\cos(2\pi b/7))/s$. Extend multiplicatively to
words. Write $\Phi_g(\xi)=\sum_x g_x\chi_\xi(x)$. Then
$$
 E_j(g)=\sum_{\xi\in S^n}r_\xi^j|\Phi_g(\xi)|^2\ge1 .
$$
The constant term is one and the missing frequencies have zero
eigenvalue. For a polynomial f supported in $S^n$ in frequency,
we claim
$$
 \sum_x g_x |f(x)|^2 \le
 \sqrt{E_j(g)}\sum_{\xi\in S^n}\frac{|\hat f(\xi)|^2}{r_\xi^{j+5}}. \tag{1}
$$

Independently at each site choose a set D containing zero.
For $j\ge4$, use the four choices $\{0,b\}$ for nonzero
$b\in S$, with probabilities proportional to
$(1+r_b^j)r_b^5$. For $j=1,2,3$ combine the choices
for $\pm1$ into $\{0,1,-1\}$ with weight
$(2+r_1^j)r_1^5$, leaving the other two unchanged.
The sum Z of the unnormalized weights is less than one.
Indeed $0.801<r_1<0.802$ and $0.356<r_2<0.357$.
Substitution of the upper endpoints at j equal to 4 and 1
respectively gives less than 0.96 in both cases. See the
[rational check](../checks/slice_frame.py).

Write $c_0=1$ and $c_b=1+r_b^{-j}$ for a nonzero letter in a binary
set, or $c_{\pm1}=1+2r_1^{-j}$ in the three-letter set.
Extend c multiplicatively. On the chosen frequency product,
polynomials u and v satisfy
$$
 \sum_\xi\frac{|\widehat{\bar u v}(\xi)|^2}{r_\xi^j}
 \le\left(\sum_\eta c_\eta|\hat u(\eta)|^2\right)
     \left(\sum_\eta c_\eta|\hat v(\eta)|^2\right).
$$
Only frequencies in $S^n$ occur on the left. Induct by splitting
off the last site, starting with scalars. Let A and B be the
preceding weighted norms of the zero slices and X and Y the
square roots of the sums of squared preceding norms of the
nonzero slices of u and v respectively.
By triangle, induction and Cauchy–Schwarz, the zero difference
contributes at most $(AB+XY)^2$. With a binary choice the other
contributions are at most $r_b^{-j}(A^2Y^2+B^2X^2)$.
With the three-letter choice, each frequency of magnitude one
collects two terms, giving at most
$2r_1^{-j}(A^2Y^2+B^2X^2)$ in total. The differences of
magnitude two add at most $r_2^{-j}X^2Y^2$.
Use $2ABXY\le A^2Y^2+B^2X^2$. For the three-letter choice
the remaining coefficient fits because
$$
 (r_1^2/r_2)^j\le(0.802^2/0.356)^3<4+4(0.801)^3
 \le 4+4r_1^j,
$$
so $1+r_2^{-j}\le(1+2r_1^{-j})^2$.
This is why we switch to binary sets after the third step.
The result follows by expanding the product on the right.

Retain each frequency in the chosen product and divide its
coefficient by its inclusion probability $\pi(\xi)$. Call the
resulting polynomial f' so its expectation is f. Cauchy–Schwarz
against g in the Fourier sum followed by the product bound gives
$$
 \sum_x g_x |f'(x)|^2
 \le \sqrt{E_j(g)}
 \left(\sum_{\xi\in S^n}\frac{|\widehat{|f'|^2}(\xi)|^2}{r_\xi^j}\right)^{1/2}
 \le \sqrt{E_j(g)}\sum_\xi c_\xi |\widehat{f'}(\xi)|^2 .
$$
Taking expectations divides the original squared coefficients
by $\pi(\xi)$. Each nonzero letter contributes
$c_b/\Pr(b\in D)=Z/r_b^{j+5}$. Jensen on the left proves (1).

Set $f=L_{j+5}g$. The sum on the right in (1) is then exactly
$E_{j+5}(g)$ by Fourier expansion. Jensen gives
$E_{j+5}(g)^2\le\sum g_x|f(x)|^2$, hence
$E_{j+5}(g)\le\sqrt{E_j(g)}$. Hölder in the nonnegative
Fourier sum yields
$E_{j+1}\le E_j^{4/5}E_{j+5}^{1/5}\le E_j^{9/10}$.

### Transfer to entropy

Fix n and let m grow. Take types $p_m$ tending to p on the
alphabet of n-letter words by rounding each count down and
allocating the remaining counts arbitrarily. Let g be uniform
on the type class of $p_m$ in m blocks. At length mn,
$$
 \lim_{m\to\infty}m^{-1}\log E_j(g)=G_j(p).
$$
Indeed a joint type R with margins $p_m$ contributes
$$
 \exp\{m[H(R)-2H(p_m)+\mathbb E_R\log L_j]+O_n(\log(m+1))\}
$$
by multinomial counting, provided it avoids zero entries of
$L_j$. Other joint types contribute zero. Their total number
is polynomial in m for fixed n. Compactness on the allowed
support gives the upper limit. For the lower limit symmetrize
an optimizer by concavity. Round each off-diagonal count down
symmetrically and fill the diagonal to reach $mp_m$. This
works since all diagonal entries are positive and the rounded
off-diagonal row sums are at most $\lfloor mp_x\rfloor$.
The resulting joint types converge to the optimizer. This
proves the limit for all p including boundary laws. Applying
the energy bounds at length mn proves the gain comparisons.


## 4. The exact price of a two-step construction

Write $F(p)=n\log T+J_B(p)-H(p)$ and
$G_j(p)=n\log T+J_{K_j}(p)-H(p)$ with $K_j=(P^j/s^{j-1})^{\otimes n}$.
Since $P^{\otimes n}\le B$ entrywise and $G_j\ge0$, the contraction gives
$$
 \boxed{F(p)/10\le J_B(p)-J_{K_2}(p)=F(p)-G_2(p)\le F(p).}
$$
At all lengths, $\min_p F(p)=n\log T-\log\alpha_n$ where
$\alpha_n$ is the largest separated size. Indeed for the scaling
$gh=p$ in Theorem 2 we have equality in its lower bound for $J_B$
by relative entropy against $\sigma$. Hence
$H(p)-J_B(p)=-2\sum_x p_x\log h_x$.
The clocks in Theorem 1 give expected size
$\sum_x p_x/h_x^2\ge\exp(H(p)-J_B(p))$ by Jensen.
A uniform maximum code attains equality in the minimization.

This permits a trial construction consisting of any p and a
coupling with both marginals p. If the hard conditional entropy
$J_B$ exceeds the trial two-step score by at most b, the clocks
produce expected size at least $T^n e^{-10b}$. All conflict costs
are included. In the other direction a gap at least $cn$ for
all p and all couplings gives $\Theta(C_7)\le Te^{-c}$.

Theorem 2 also yields $\Lambda_{1/10}\le T^{-n/10}$ for two steps.
For $a=0$ the negative log of $\Lambda_0$ is exactly the minimum
gap. Equivalently $\Lambda_0$ is the largest restricted operator
norm in [the earlier projection question](../../2026-12-27_move99-configuration-entropy/FIBERSTEP.md).
Thus the same proof covers the old kernel and arbitrary input laws.

### A channel with a free choice of transition

Put $Q=(P/s)^{\otimes n}$ and let U denote the uniform word law.
With X of law p and a trial channel V from X to Z one has
$$
 G_2(p)=\max_V\{D(pV\Vert U)-2D(V\Vert Q\mid p)\}.
$$
Indeed expand $7^n Q^2(x,y)$ by introducing a middle word Z.
The log-sum variational formula maximizes
$$
 n\log7+H(X,Y,Z)-2H(p)+
 \mathbb E[\log Q(X,Z)+\log Q(Y,Z)]
$$
over triples with the specified endpoint marginals.
Symmetrize the endpoints by concavity and then take independent
conditional copies given Z to maximize the entropy at fixed
pair marginals. Substitution gives the display. Zero reference
entries require zero trial mass. Taking $V=Q$ bounds the ordinary
output divergence by $9G_1(p)/10$. The gain comparison controls
all channels with the stated cost.

The unresolved implication is extensive loss. A trial channel
can concentrate on atypical outputs, so bounding only the ordinary
output is insufficient. One needs either a uniform positive lower
bound per site on
$$
 F(p)+2D(V\Vert Q\mid p)-D(pV\Vert U)
$$
or trial laws and transitions with this cost sublinear. No
independence of coordinates is imposed.

## 5. Adaptive queries with a cost for changing the channel

The [earlier adaptive bound](ADAPTIVE_GAIN.md) charged output
divergence at coefficient one for channels satisfying a Gram
condition. For the walk we can charge more, even with arbitrary
changes of its transition law. Split the input into A and B,
where A has k sites. For a trial answer Y on k sites let V
be its law conditional on the whole input. Put
$e=D(V\Vert Q_A\mid p)$ with $Q_A=(P/s)^{\otimes k}$
applied to A. Then
$$
 \boxed{\frac{22}{21}D(p_Y\Vert U_A)+
 \mathbb E_Y G_1(p_{B|Y})\le G_1(p)+2e.} \tag{2}
$$
Here B in a subscript denotes the unread sites. Queries can
be iterated on disjoint sites chosen from preceding answers.
Sum the expected costs and apply the chain rule for divergence
against a tree answering uniformly at every node. Transition
laws in each application use only the current remaining input
and the transcript. With no unread sites (2) shows that the
two-step trial cost above is at least $F(p)/22+e/11$.

### Proof of (2)

Take $r=21/10$ and let R be the positive semidefinite square
root of the single-site transition $P/s$. On uniform probability
spaces its norm from $L^2$ to $L^r$ is at most one. Indeed for
a constant a and centered v,
$$
 \|a+v\|_r^2\le |a|^2+(r-1)\|v\|_r^2 .
$$
For real functions, differentiate $\|a+tv\|_r^2$ twice.
The first derivative vanishes at zero and the second is at most
$2(r-1)\|a+tv\|_r^{2-r}\mathbb E[|a+tv|^{r-2}v^2]$
by discarding a nonpositive term. Apply Hölder and integrate.
The case $a=0$ is immediate. Now
$\|Rv\|_r^2\le7^{1-2/r}\|Rv\|_2^2\le7^{1/21}r_1\|v\|_2^2$,
and $(11/10)7^{1/21}r_1<1$.
The norm bound tensorizes by applying it one variable at a
time with Minkowski to move the remaining $L^2$ norm outside
the $L^r$ norm. For real Hilbert outputs apply the scalar bound
to each component and triangle in $L^{r/2}$ to their squares.

Choose g as in Theorem 2 with the matrix $L_1$ in place of
the hard kernel, so $g_x(L_1g)_x=p_x$. The same scaling proof
gives $G_1(p)=2\sum p_x\log(p_x/g_x)$ by relative entropy.
For any other nonnegative weight w with $w^\top L_1w=1$
the right side with w in place of g is an upper bound.

Push g through the reference channel on A to get
$m_y(b)=\sum_a g(a,b) Q_A(a,y)$. Put
$t_y=\|m_y\|_{L_{1,B}}$ in the matrix seminorm of the unread
kernel. Then
$$
 \|7^k t\|_{L^r(U_A)}\le1.
$$
Indeed form the vector function
$h(a)=7^k L_{1,B}^{1/2}g(a,\cdot)$.
The squared uniform $L^2$ norm of $R^{\otimes k}h$
equals $g^\top L_1 g=1$ since $L_{1,A}=7^k Q_A$.
A second application of $R^{\otimes k}$ gives vectors with
lengths $7^k t_y$, proving the claim.

Apply the log-sum inequality to $pV$ and the unnormalized
reference $gQ_A$, forgetting the queried input. With
$d=D(p_Y\Vert U_A)$ this gives
$$
 G_1(p)/2+e
 \ge \sum_y p_Y(y)\log\frac{p_Y(y)}{t_y}
 +\tfrac12\mathbb E_Y G_1(p_{B|Y})
 \ge (1-1/r)d+\tfrac12\mathbb E_Y G_1(p_{B|Y}).
$$
The first step uses the trial weights $m_y/t_y$ in the conditional
gain bound. For finite e the denominators are positive on the
observed support. The last step uses
$r\mathbb E_{p_Y}\log(7^k t_Y)\le d$ by the norm estimate.
Doubling proves (2).
