# Sliding a cut in a maximum packing

[Tilted expansion](TILTED_EXPANSION.md) changes the law and possibly
its support. Here use **every maximum code with uniform weights**.
Unlike B53 we keep pairs separated by twos. Unlike the fixed rivals
of B55, we move one side of a cut and use all the space that opens.
Maximum cardinality is essential in the argument.

Write $M=M_n=\alpha(C_7^{\boxtimes n})$, $T=\vartheta(C_7)$,
$\delta=n\log T-\log M$. Let C have size M. Put $N(A)=A+\{-1,0,1\}^n$.
On C join words whose ternary boxes intersect and include loops.
Write D for closed neighborhood in this graph. For $A\subseteq C$, put
$$
 B=C\setminus D(A),\quad R=D(A)\setminus A,\quad
 (a,b,r)=(|A|,|B|,|R|)/M,\quad V=N(A),\quad v=|V|/7^n.
$$

## The counting bounds

For all cuts simultaneously
$$
 a\le v\le a+r,\quad
 r\ge\max\{.33v(1-v),\,v-v^{10/9}\}.                       \tag{1}
$$
In particular $r\ge .33ab$ at every length, and for $a\downarrow0$
one has $|D(A)|\ge (2-o(1))|A|$ uniformly.
Indeed if $r<a$ then $v\le2a$ and $r\ge a-(2a)^{10/9}$.

First, any separated S satisfies $|S|\le M |N(S)|/7^n$.
Keep S and add the part of a uniform translate of C outside $N(S)$.
Take expectations and use maximal size. Apply this to A and B,
whose neighborhoods are disjoint.

For **every** ternary shift z, $(A+z)\cup B$ is separated.
Every cross pair originally differs by three somewhere, hence still
by at least two there. Write
$$
 U_z=\mathbb Z_7^n\setminus ((V+z)\cup N(B)).
$$
We can insert any separated subset of $U_z$ alongside the moved
packing. Thus
$$
 r M\ge\alpha(U_z)\ge M |U_z|/7^n
 \ge M\big(v-|V\cap(V+z)|/7^n\big),                        \tag{2}
$$
where alpha denotes independence in the induced strong power.
The middle bound again uses a uniform translate of C.

Independently shift each coordinate by zero with probability .122
and by each sign with probability .439. The one-letter transition P
has multipliers $.122+.878\cos(2\pi j/7)$, of absolute value at most
$.670,.075,.670$ at $j=1,2,3$ respectively and their negatives.
Parseval bounds the expected overlap fraction by $v^2+.67v(1-v)$.

For the other estimate take the spectral square root $H=|P|^{1/2}$
using absolute eigenvalues. For centered real h with $\|h\|_2=1$
in uniform measure, $\|Hh\|_2^2\le.67$ and $\|Hh\|_\infty^2\le2.83$
by Fourier Cauchy–Schwarz. Thus at $q=9/4$, interpolation gives
$(q-1)\|Hh\|_q^2\le1$ since $(5/4)^9(.67)^8(2.83)<1$.
The [Clues argument](CLUES.md#proof) adding a constant and applying
Minkowski now gives $\|H^{\otimes n}\|_{2\to q}\le1$.
In uniform norms the expected overlap fraction satisfies
$$
 \langle1_V,P^{\otimes n}1_V\rangle
 \le\|H^{\otimes n}1_V\|_2^2\le\|1_V\|_{9/5}^2=v^{10/9}
$$
by duality. This follows the [small-set argument of O'Donnell, chapter 9](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=264)
with a specific seven-cycle shift and a spectral absolute value.

## Diameter including the finite deficit

Every such graph is connected by (1). Its diameter is
$$
 O(\log(n+1)+\delta).
$$
Indeed $a'=|D(A)|/M\ge v\ge (a e^{-\delta})^{11/12}$ by applying
[Edge survival](EDGE_SURVIVAL.md#improving-the-transfer-exponent)
to the uniform input on nonempty A and bounding output entropy by
$\log |V|$. Thus for $y=-\log a$ starting at any one word,
$y_k\le(11/12)^k\log M+11\delta$ after k steps. In $O(\log(n+1))$
steps this is at most $1+11\delta$. While $a\le1/2$,
$r\ge.33a(1-a-r)$ implies $a'\ge(1+.33/2.33)a$.
Hence $O(1+\delta)$ more steps suffice to exceed half. Two such
balls must intersect. Under theta equality the diameter is $o(n)$
since $\log M_n/n\to\log T$. The deficit need not be logarithmic.

## Testing a stronger replacement

There is a construction inside any insertion region U, including
$U_z$ in (2) or V with budget $|D(A)|$. Fix k coordinates.
For each remaining suffix y let $U_y$ be its section and $j_y$ the
number of the k positions omitting a letter in that section.
With $M_0=1$,
$$
 \alpha(U)\ge\frac{M_{n-k}}{7^{n-k}}\sum_y
 |U_y|2^{-j_y}\frac{M_{k-j_y}}{7^{k-j_y}}.
$$
Take a uniformly translated maximum suffix code. For each selected
suffix translate a maximum code on its unrestricted positions.
For each retained fiber the omitted letters leave paths. Use the
largest of the $2^{j_y}$ classes of coordinate parities on those
paths. Distinct words separate at the first of these three stages
where their choices differ. Expectations give the bound.

Relative to uniform translation this gains an exponential factor if
a fraction $\exp(-o(n))$ of U has $j_y\ge\epsilon n$ for fixed
positive epsilon. Indeed the gain per such point is
$(7/2)^{j_y} M_{n-k}M_{k-j_y}/M_n$, with log
$j_y\log((7/2)/\Theta)+o(n)$ uniformly by convergence of log rates.
For regions of subexponentially small volume that hypothesis is
already impossible by counting. To improve (2) one needs a
comparison against **r** for exponentially sparse holes.

## What is missing

The bounds in (1) give a constant growth factor for small a. The
tilted power law would require a factor $a^{-1/22}$ under uniform
weights. Edge survival already gives that factor if
$-\log a\ge(121/5)\delta$, by comparing exponents. Between these
regimes the exact insertion price in (2) may exceed the volume bound.
A proof that some cut and shift force more insertions than its boundary
in every sufficiently long hypothetical maximum code with
$\delta/n\to0$ would rule out equality. Conversely, for an explicit
family a violation supplies a larger code, with its actual gain
$|S|-|R|$ for inserted set S. A rate claim requires counting that
gain through unbounded lengths.

[Finite checks](../checks/sliding_boundary.py) test all cuts and shifts
of the triple and ten-square code. The counting proof uses translations
and the stated distance rule. It assumes no multiplicative graph bound
for W32.3 or Haemers. In both pentagon controls even a single step D
reaches the full code regardless of wiring.
