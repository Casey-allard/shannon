# All-separating neighbors and their winding numbers

[Incident edges](EDGE_SURVIVAL.md) · [Octave](OCTAVE.md) · [Translated trees](CAUSAL.md) · [Exact check](../checks/winding.py)

An arbitrary sequence of packings gains only a boundary factor over repeating a single packing. Indeed if $R_n$ maximizes the restricted $G^{\otimes n}$ norm over codes, then $R_n^k\le S_k(n)\le\sqrt{A_n}R_n^k$. Use a maximum component of a Perron vector for the lower bound and positive semidefinite Cauchy–Schwarz between successive layers for the upper. Thus the order of taking the long-time limit and the large-dimension exponential rate is immaterial by the uniform bound on $A_n^{1/n}$ and supermultiplicativity of $R_n$.

OCTAVE averaged over separating masks. Now insist on separation in **every** coordinate and allow two codes, translated independently. This avoids cancellations of a signed multiplier on a single code. Unlike the positive kernel comparison B168, an edge phase can be recovered from vertex phases only under an extra cycle condition. We test exactly that condition.

## A one-step unweighted target

Use $q=\cos(\pi/7), u=1/(2q), s=1+2u, T=7/s$ and let
$$
 p=u/s,\qquad h=h_2(p)+\log(2/s)=.5226949\ldots
$$
with binary entropy in nats. Make a bipartite graph on two separated codes $C,D$ of length $n$. Give an edge from $x$ to $y$ the jump $d=y-x$, represented in $\{2,3,4,5\}^n$. Other jumps are forbidden. A shell edge has exactly $\lfloor pn\rfloor$ entries in $\{2,5\}$, called outer.

**Criterion.** $\Theta=T$ iff along unbounded lengths there are such graphs of shell edges with minimum degree $\exp(nh-o(n))$ or greater. One can additionally require that at each vertex both the outer mask and the coordinatewise parity of $d$ distinguish all incident edges. In fact one may prescribe any subexponential number of schemes, each fixing a partition of the four jumps into two pairs at each coordinate, and require injectivity separately for each scheme. This does not assert simultaneous injectivity for all $3^n$ schemes.

For the upper test, the circulant $J$ averaging the two translates of $K$ by $\pm3$ has weights $a_0=u/2$ on the outer jumps, $b_0=(1+u)/2$ on the inner, and zero elsewhere. Every shell entry of the tensor power is $\exp(-nh+O(1))$. In Fourier space
$$
 \widehat J_j=\widehat K_j\cos(6\pi j/7),\qquad
 \cos^2(6\pi j/7)=\widehat L_j
$$
for $L$ in EDGE_SURVIVAL. For any nonempty $U\subset C,V\subset D$, place the cosine on either side in Cauchy–Schwarz. The $K$ form on a code is the identity and the $KL$ form satisfies the strengthened bound there. Hence
$$
 \|J^{\otimes n}[U,V]\|\le
 (\min(|U|,|V|)/T^n)^{11/288}.
$$
A minimum degree $m$ gives at least $m\sqrt{|C||D|}$ edges. Using normalized indicators proves sufficiency. Applied between $U$ and its neighborhood, the same estimate forces
$$
 |N(U)|\ge |U|(T^n/|U|)^{11/144}\exp(-o(n))
$$
at the target. This holds even for the thinned graph.

For necessity take codes of size $M=T^n\exp(-o(n))$. Uniform relative translation gives expected shell edge count
$$
 M^2\binom{n}{\lfloor pn\rfloor}2^n/7^n=M\exp(nh-o(n)).
$$
Select a good translate. For injectivity first take the codes to be the physical translated trees of CAUSAL, with block length and depth tending to infinity. Translation preserves their tests. Each prescribed binary pattern cuts out a product of pairs at the opposite vertex, so the degree within any one pattern is $\exp(o(n))$ by CAUSAL (2) with no history. Greedily keep an edge and discard all remaining collisions at either end under any prescribed scheme. Each choice discards only $\exp(o(n))$ edges. Finally repeatedly delete vertices of degree below the retained edge count divided by $4M$. At most half the edges disappear.

## Uniform outer frequency where it is needed

Use those same trees. For every fixed $\epsilon>0$, at any vertex and on any specified set $I$ of at least $\epsilon n$ sites, the number of shell edges with outer fraction below $1/4$ on $I$ is at most $\exp(nh-c_\epsilon n)$ for large $n$. The bound is simultaneous in vertex and set, though the bad edges may be different for each choice.

Indeed on $I$ replace the four weights of $J$ by weights multiplied by $\exp(-t1_{\rm outer})/(1-p+p e^{-t})$. For small fixed $t>0$ they remain below one with sum $s$. Outside use $J$. For an exceptional jump the log weight increases by at least $|I|[-t/4-\log(1-p+p e^{-t})]$, positive to first order since $p>1/4$. The sum of weights over the opposite tree is $\exp(o(n))$ or less by CAUSAL. This proves the assertion without summing exceptions over subsets.

## A phase obstruction invisible on four-cycles

On the chosen vertices now include **all** edges with jumps in $\{2,3,4,5\}^n$, regardless of shell or thinning. Orient from left to right. For an alternating closed walk sum the integer jumps with traversal signs and divide by seven. The resulting winding vector is integral by telescoping modulo seven. On four-cycles it is zero since two jumps against two differ by at most six per coordinate.

Let $W_k$ be the span over $\mathbb F_7$ of winding vectors of closed walks of length at most $2k$. For the near-target trees above, every ternary vector $\sigma\in W_k^\perp\cap\{0,\pm1\}^n$ has
$$
 |\operatorname{supp}\sigma|\le\frac{n\log T}{2k\log(1.00025)}+o(n)
$$
at fixed $k$. Consequently as $k$ grows the rank fraction is at least $1-\log_7 T-o_k(1)$ in the lower limit in $n$. The conclusion is necessary under equality on these regularized graphs. Rank alone is insufficient.

Here is a Fourier certificate. For $d=2,3,4,5$ replace the four entries of $J$ by
$$
 (a,b,b,a)_d\exp(2\pi i d/49),\qquad a=.28728,\ b=.76880
$$
where the tuple starts at index two. Other entries stay zero. Write $z=2\pi j/7$, $y=z+2\pi/49$. The multiplier in the positive exponential convention satisfies
$$
 |2a\cos(3y/2)+2b\cos(y/2)|\le
 1+1.0985\cos z+.023455\sin z .
$$
The right side is a Hermitian positive semidefinite multiplier whose matrix has diagonal one and support only on $0,\pm1$. Conjugate the kernel and reflect the multiplier for negative signs. Use the original $J$ dominated in Fourier absolute value by $K$ on zero signs. Hence the tensor matrix $M_\sigma$ restricted between the two codes has norm at most one by Fourier Cauchy–Schwarz. The dominating product restricts to the identity on either code separately.

The [rational verifier](../checks/winding.py) checks all seven margins above $.00009$ and
$$
 (a/a_0)(b/b_0)^3>(1.00025)^4.
$$
Thus on any shell edge with outer fraction at least a quarter on the $l$ charged sites the absolute weight improves by a factor at least $1.00025^l$. The vertex estimate above shows that if $l$ is at least any positive fraction of $n$, every row and column of the **entrywise** absolute matrix $N=|M_\sigma|$ has sum at least $1.00025^l\exp(-o(n))$. Here the complete support matters. Applying an arbitrary edge deletion to the complex matrix could invalidate its norm bound.

If $\sigma$ annihilates $W_k$, all phases cancel on every closed walk contributing to the trace. Thus
$$
 T^n\ge\operatorname{tr}((M_\sigma M_\sigma^*)^k)
 =\operatorname{tr}((NN^\top)^k)
 \ge\|N\|^{2k}\ge 1.00025^{2kl}\exp(-o(n)).
$$
This proves the claimed support estimate. For the rank statement choose a ternary vector of maximal support in $W_k^\perp$ and impose zeros there on the whole annihilator. The remaining subspace contains no nonzero ternary vector, since disjoint supports could be combined. It is a physical code of length $n-l$ and dimension at least $n-\dim W_k-l$, so $\dim W_k\ge(n-l)(1-\log_7 T)$.

The frequency method and the discrete reduction were independently checked. On two copies of the ten-square packing the exact ranks at lengths four, six and eight are respectively **0, 1 and 2**. Backtracks permit padding. Products can inherit full rank without attaining the target. Neither a single nonzero winding nor an extensive span proves equality. The outstanding issue is how much of the weighted path mass must participate in winding. The constants and the modulus here depend on seven. No exclusion for keyed pentagons, W32.3 or Haemers follows.

## Weighted winding cannot concentrate

Rank might come from extremely light exceptional cycles. Here we test the actual mass. Fix $k=3000$ and use the full graph on **any** two codes meeting the shell minimum-degree criterion. No tree or uniform subset estimate is needed. Put weight $a$ or $b$ as above on every allowed coordinate, without phase. Let $N$ be the resulting product-weight matrix between the codes. Choose a closed alternating walk of length $2k$, with marked start on the left, with probability proportional to the product of its weights. Then for some constant $c>0$ and all sufficiently large lengths, its **integer** winding $V$ satisfies
$$
 \sup_{v\in\mathbb Z^n}\Pr(V=v)\le e^{-cn}.
$$
In particular no subexponential list of winding vectors carries appreciable mass. This also excludes concentration in a small enough fixed fractional Hamming ball since the coordinate alphabet is bounded for fixed $k$.

Indeed $Z=\operatorname{tr}((NN^\top)^k)\ge\|N\|^{2k}\ge 1.00025^{2kn}\exp(-o(n))$ by the shell degree and $p>1/4$. Vary each phase independently to $\exp(i t_j d_j/7)$ with $t_j$ in a common nondegenerate interval $I$ around $2\pi/7$. The same Fourier majorant still works by its strict margins. For the phased matrix $M$, expanding $\operatorname{tr}((MM^*)^k)$ gives $Z\mathbb E\exp(i t\cdot V)$. It is at most $T^n$. If $j$ coordinates instead use arbitrary angles, dominate each corresponding Fourier multiplier by $C=2(a+b)$ using $C$ times the identity. Thus
$$
 |\mathbb E e^{i t\cdot V}|\le e^{-\delta n} C^{2kj}
$$
for some $\delta>0$, since $6000\log(1.00025)>\log T$. The walk length suffices for this argument and is not claimed minimal.

### From a small frequency box to a bound on every atom

Let $\lambda$ be uniform on $I$ and $\nu$ uniform on the whole circle. Integrate the characteristic function of $V-v$ using the product of $z\lambda+(1-z)\nu$ on each axis. The result is a polynomial
$$
 f(z)=\mathbb E\prod_{i:V_i\ne v_i}z\widehat\lambda(V_i-v_i).
$$
For some $R>1$ it is bounded by one on $|z|\le R$, since the nonzero integer moments of $\lambda$ have moduli uniformly below one by the sinc formula. Expanding the product measures gives
$$
 |f(z)|\le e^{-\delta n}(|z|+C^{2k}|1-z|)^n .
$$
Thus it is bounded by $e^{-\delta n/2}$ on a fixed neighborhood of $1$.

Apply [Hadamard's three-circle theorem](https://encyclopediaofmath.org/wiki/Hadamard_theorem) to $f((1+Rw)/(1+w/R))$ on the unit disk. A fixed small circle around zero maps into the exponential bound. The unit circle has bound one. Interpolating at radius $1/R$ gives the claimed estimate at $w=-1/R$, since $f(0)=\Pr(V=v)$. Independent review verified the argument and suggested the whole-circle measure. The interpolation constants can be extremely small. What remains open is whether separated graphs can sustain this much winding at the target degree.
