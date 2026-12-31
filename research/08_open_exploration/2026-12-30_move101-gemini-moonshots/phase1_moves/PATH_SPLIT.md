# Opening a positive fraction of suffix cycles

### Setup and Fractional Chromatic Number of $H_n$

Let $q \in \{5, 7\}$, $D = q/3$, $\Theta = \Theta(C_q)$, $T = \vartheta(C_q)$, and fix the critical split $\lambda = \log_3(T/D) \in (0,1)$ with $\ell = \lfloor \lambda n \rfloor$, $t = n - \ell$, and $\Phi_q(L) = q^\lambda p_{L+1}^{-(1-\lambda)/L}$.
Let $P_q$ be the $q$-vertex path obtained by deleting one fixed edge from $C_q$, and set $a_q = \alpha(P_q) = \frac{q+1}{2}$ (so $a_5 = 3$, $a_7 = 4$). For $0 \le r \le \ell$ with $r/n \to \delta \in [0, \lambda]$, define the spanning subgraph
$$
H_n = C_q^{\boxtimes (\ell - r)} \boxtimes P_q^{\boxtimes r} \subseteq C_q^{\boxtimes \ell}.
$$

**Lemma (Exact fractional chromatic number of $H_n$).**
$$
\chi_f(H_n) = 2^r \frac{q^{\ell - r}}{\alpha(C_q^{\boxtimes (\ell - r)})}.
$$

*Proof.*
- **Upper bound.** $P_q$ is bipartite, so $\chi_f(P_q^{\boxtimes r}) \le \chi(P_q^{\boxtimes r}) \le 2^r$. Since $C_q^{\boxtimes (\ell - r)}$ is vertex-transitive, $\chi_f(C_q^{\boxtimes (\ell - r)}) = q^{\ell - r} / \alpha(C_q^{\boxtimes (\ell - r)})$. Submultiplicativity of $\chi_f$ under $\boxtimes$ (taking product weights on $I \times J$) gives $\chi_f(H_n) \le 2^r q^{\ell-r}/\alpha(C_q^{\boxtimes (\ell - r)})$.
- **Lower bound.** $P_q$ contains $K_2$, so $H_n$ contains $H'_n = C_q^{\boxtimes (\ell - r)} \boxtimes K_2^{\boxtimes r} \cong C_q^{\boxtimes (\ell - r)} \boxtimes K_{2^r}$ as an induced subgraph. Every independent set in $G \boxtimes K_m$ projects injectively onto an independent set in $G$, so duplicating an optimal dual fractional clique of $G$ across each $K_m$-fiber gives $\chi_f(G \boxtimes K_m) = m\,\chi_f(G)$. Hence $\chi_f(H_n) \ge \chi_f(H'_n) = 2^r \chi_f(C_q^{\boxtimes (\ell - r)})$. $\square$

By the greedy fractional-coloring bound $\chi(H_n) \le (1 + \ell \ln q)\chi_f(H_n)$, the chromatic growth rate is
$$
\gamma := \lim_{n \to \infty} \chi(H_n)^{1/t} = \lim_{n \to \infty} \chi_f(H_n)^{1/t} = \left(2^\delta \left(\frac{q}{\Theta}\right)^{\lambda - \delta}\right)^{1/(1-\lambda)},
$$
so
$$
q^\lambda \left(\frac{\Theta}{\gamma}\right)^{1-\lambda} = \Theta^{1-\delta}\left(\frac{q}{2}\right)^\delta.
$$
Note that $q/2 > \Theta$ for $q \in \{5, 7\}$, so $\Theta^{1-\delta}(q/2)^\delta$ is strictly increasing in $\delta$, and at the critical split $q^\lambda < \Theta \le \Theta^{1-\delta}(q/2)^\delta$, which implies $\gamma < \Theta$ for all $\delta \in [0, \lambda]$.

---

## Balanced criterion

Use the [suffix constraints](SUFFIX_COLORS.md) for $H_n$,
and write $U_n=q^\ell\max_C\min_y|C_y|$. Put
$B(\delta)=\Theta^{1-\delta}(q/2)^\delta$. For fixed L,
$$
\min(\Phi_q(L),B(\delta))\le\liminf U_n^{1/n}
\le\limsup U_n^{1/n}\le B(\delta).
$$

Indeed the balanced color construction gives the first inequality
with the value of $\gamma$ just computed. For the last, restrict
each path coordinate to a fixed edge. The surviving words project
injectively to a separated code on the other $n-r$ coordinates
since the edge product is a clique. Their number is at least
$2^r q^{\ell-r}\min_y |C_y|$. This proves the upper bound
regardless of how the prefixes were chosen.

If $L_n\to\infty$ and $\log L_n=o(n)$, the limit is exactly
$\min(T,B(\delta))$. For the lower bound use each fixed L
eventually and then take its threshold to T. For the upper
bound a uniform product of triples contains each fixed prefix
with probability $D^{-t}$, so every fiber has size at most
$L_n D^t$. In particular a strict gap is equivalent to a
positive interval starting at zero on which the balanced rate
equals $B(\delta)<T$. This does not evaluate the unknown endpoint.

At $\delta=0$, taking $r=0$ gives the original suffix graph.
Thus **even an upper bound only for codes using every suffix
equally often** below $\Phi_q(L)$ in exponential rate along an
unbounded subsequence would bound unrestricted capacity by that
upper bound. Equalization here is just trimming each fiber to
the minimum. We do not assume every optimal code can be balanced.
If $\Theta=T$, a separated common prefix pool with a proper
suffix coloring already meets every fixed threshold.

### Numerical consequence

For seven at L = 103 put $c=3.258858884021$. The
[integer comparison](../checks/list_crossing.py) gives
$$
 (7/2)c^{4414}>\Phi_7(103)^{4415},\qquad
 (7/2)c^{4415}<\Phi_7(103)^{4416}.
$$
Thus even one opened suffix cycle per 4415 **total**
coordinates makes a converse below this threshold impossible
in the relaxation. One per 4416 is inconclusive from c alone.
The argument holds if each affected coordinate independently
chooses which edge to remove, by relabeling, with the choice
fixed across words.

## Total size has a different transition

Let M be the maximum **total** size in the same relaxation.
Take $\delta>0$, $a=(q+1)/2$, $b=(q-1)/2$, and classify
the r path positions by the fraction p of even symbols.
Define
$$
 g(p)=a^p b^{1-p},\quad h(p)=-p\log p-(1-p)\log(1-p),
 \quad d(p)=\log q-h(p)-\log g(p)
$$
with zero terms interpreted by continuity. Put
$$
 F(Z)=\max_{0\le p\le1}\min\left\{
 \Theta^{1-\delta}g(p)^\delta,\quad Z e^{-\delta d(p)}
 \right\}.
$$
Then for fixed L,
$$
 F(\Phi_q(L))\le\liminf M^{1/n}\le\limsup M^{1/n}\le F(T).
$$
For $L_n\to\infty$ with $\log L_n=o(n)$ the limit equals
$F(T)$, by the same fixed-L passage as before.
This is a type-class argument in the spirit of
[graph entropy](https://www.renyi.hu/~simonyi/kst.pdf).
The path case needs only a parity coloring and a distribution
on edges.

For the lower bound keep path words with exactly j even
positions, $j/r\to p$, and use empty fibers elsewhere.
There are $\binom rj a^j b^{r-j}$ such path words. Their
parity patterns give a proper coloring with $\binom rj$
colors. Combine with a coloring on the other suffix positions.
Up to subexponential factors, the resulting color count is
at most $\exp(rh(p))(q/\Theta)^{\ell-r}$, and the number of
retained suffixes is $q^\ell\exp(-r d(p))$. As this coloring
cost is at most the balanced one in exponential rate, the
[balanced construction](SUFFIX_COLORS.md) applies on the retained
suffixes. Its prefix size per color is at least the minimum of
$\Theta^t$ divided by the color count and $p_{L+1}^{-t/L}$
in exponential rate. Multiplying by the retained count gives
exactly the two terms of the lower bound.

For the upper bound the per-fiber estimate $L D^t$ yields the
second term with Z equal to T for each type. For the first,
draw a path edge with both endpoints marginally uniform within
their respective parities. More explicitly, give odd vertex
$2i+1$ for $0\le i<b$ edge masses $(b-i)/(ab)$ to its left
and $(i+1)/(ab)$ to its right. These sum to $1/b$ and each
even vertex receives $1/a$. Choose independently across r
coordinates. Each word in the type survives the edge restriction
with probability $a^{-j} b^{-(r-j)}$. The surviving projection
has size at most $\alpha(C_q^{\boxtimes(n-r)})$. Average and
sum over the polynomial number of types. The estimates are
uniform since the binomial entropy estimate costs at most a
factor $r+1$.

The maximizer can be taken on $[a/q,1]$ since both terms
increase to the left of this interval. On the interval the
first increases and the second decreases. Take the left endpoint
if the second term is already smaller there, the right endpoint
if the first is still smaller there, and otherwise the unique
crossing. At $p=a/q$, $g(p)=q\exp(-h(p))>q/2$ and $d(p)=0$.
Thus whenever $B(\delta)<\Phi_q(L)$ the total rate strictly
exceeds the balanced rate. For growing lists the rates differ
exactly when $B(\delta)<T$. This condition is essential on
the pentagon, where the two growing-list rates agree.

## Restoring all deleted edges by pruning

For a code with **equal** fiber sizes, keeping only words
avoiding zero on the r path positions retains exactly
$((q-1)/q)^r$ and gives a separated code on the full cycles.
This worst-case guarantee is sharp even for the balanced
construction above. Use the product coloring by the r parity
bits and an ordinary coloring of the remaining suffix. Trim
each color class to the same size. For fixed remaining suffix
and fixed path word modulo identifying 0 with $q-1$, every
choice of the endpoints has identical prefix fiber. Those
choices form a clique after restoration. Each prefix can
therefore be used at most once per such class, proving sharpness.
This example can attain the balanced optimum in exponential
rate whenever $B(\delta)\le\Phi_q(L)$.

More generally write u for the common fiber size and let K
be the mean, over the $q^{\ell-r}(q-1)^r$ classes just used,
of the size of the union of their prefix fibers divided by u.
The same clique argument bounds the fraction surviving any
pruning by $K((q-1)/q)^r$. From initial rate $B(\delta)$
a repaired rate at least R thus requires
$$
 \liminf K^{1/r}\ \ge\ \frac{q}{q-1}
     \left(\frac{R}{B(\delta)}\right)^{1/\delta}.
$$
For $R=\Theta$ this is $2\Theta/(q-1)>1$. This requirement
concerns pruning a given code. A redesign can change the
classes and their unions.
