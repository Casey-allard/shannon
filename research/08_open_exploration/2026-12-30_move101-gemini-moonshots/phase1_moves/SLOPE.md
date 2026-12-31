# Two inputs with unequal coefficients

Use the normalized matrix $K$ and $T=\vartheta(C_7)$ from
[single predictions](SINGLE_PREDICTION.md). That proof uses a
forbidden rectangle. A fixed handle projection can fail even
when one parity is determined by only two letters.

## A law witnessing failure of the fixed representation

In the strong cube set $L=x+2y$ modulo seven. Let $S_0=\{0,2,4\}$
and $S_1=\{1,3,5,6\}$. Retain exactly the triples in
$U=\{(x,y,z):L\in S_{z\bmod 2}\}$.

Set $c=\cos(3\pi/7)$ and $\omega=\exp(2\pi i/7)$. On the ordered
triple $0,2,4$ give $\mu_0$ masses $(1,2c,1)/(2+2c)$.
Its first Fourier moment vanishes since $\cos(4\pi/7)=-c$.
Average its translates by $1$ and $-1$ to get $\mu_1$, positive
exactly on $S_1$, again with vanishing first moment.

Draw $z,y$ independently uniformly, draw $L$ conditionally on
$z$ by $\mu_{z\bmod 2}$ independently of $y$, then put $x=L-2y$.
This law $P$ is positive on all of $U$. For frequencies
$a,b,d\in\{0,\pm1,\pm2\}$, averaging $\omega^{ax+by+dz}$
over $y$ kills every term except $b=2a$ modulo seven. The only
surviving nonzero input pairs are $(1,2),(-1,-2)$, killed by
the conditional first moment. Averaging over $z$ kills the
remaining nonconstant modes. Thus $K^{\otimes3}P=7^{-3}\mathbf1$.

Write $Q=(K^{\otimes3})_{UU}$. For any positive diagonal $D$
with $DQD\succeq J$, testing against $D^{-1}P$ on $U$ gives
$$
7^{-3}\ge\left(\sum_{u\in U}P(u)/D_{uu}\right)^2
\ge (\max_u D_{uu})^{-2}.
$$
Hence the largest diagonal of $DQD$ is at least $T^3$.
Equality follows with $D=7^{3/2}I$ by the constant eigenvector
and positivity of the other eigenvalues in the ambient matrix.
This excludes a gain from positive rescaling of this fixed Gram
matrix. The argument tensorizes by taking independent copies of
the law. It imposes no such restriction on other Gram matrices.

## Full theta separates every mask at this slope

For every $S\subseteq\mathbb Z_7$ let $U_S$ be the set where
$z$ is even exactly when $x+2y\in S$. Then
$$
\vartheta(C_7^{\boxtimes3}[U_S])\le 36.4652<T^3.
$$
For the preceding $S_0$ the upper bound is **36.38**.
These are rational upper bounds. No optimizer is claimed.

Run [the exact checker](../checks/slope.py) with
[the integer edge weights](../checks/slope.json) from the campaign directory.

```sh
python3 -I -B -W error checks/slope.py
```

Simultaneous sign reversal of the inputs and translation of $x$
implement $S\mapsto\pm S+b$. The checker enumerates the 128 masks
and requires exactly the 18 resulting representatives. For each
it enumerates the full induced graph, ordering the endpoints of
each edge lexicographically by $(L,z)$. These labels cannot agree
on an edge since $\Delta x=-2\Delta y$ would force both differences
zero. In sorted order the distinct keys are the two labels followed
by the oriented $\Delta y$ modulo seven. Each has seven translates.
The corresponding integer in the file divided by one million
gives the symmetric entry of a matrix $W$ supported on edges.

The checker proves $tI-J+W\succ0$ at the stated bound $t$.
Pairing with any PSD trace-one matrix zero on edges therefore
bounds its all-ones objective by $t$. For the arithmetic, multiply
by $10^{18}$, store the upper triangle, and eliminate positive
pivots. At each step take the entrywise floor of the exact Schur
complement in dimension $m$ and subtract $mI$. The exact complement
minus this integer matrix has diagonal at least $m$ and off-diagonal
entries in $[0,1)$, so is positive definite by diagonal dominance.
Induction backwards verifies the initial matrix. The checker also
bounds $\cos(\pi/7)$ below by $90096886/10^8$ using the sign of
$8x^3-4x^2-4x+1$ below its largest root. The three roots are
$\cos(j\pi/7)$ for $j=1,3,5$ by the multiple-angle identity.

For discovery, translations $(x,y)\mapsto(x-2r,y+r)$ allow
averaging the dual. Fourier transform in $y$ reduces it to
frequencies $0,1,2,3$ and their conjugates. At frequency $k$
each edge contributes its weight times $\exp(2\pi i k\Delta y/7)$
and the reverse conjugate. Only frequency zero gets $-7J$.
CLARABEL and SCS on Wick supplied numerical candidates. Some
CLARABEL runs reported inaccurate solutions. The saved weights
are rounded SCS candidates. The proof uses the full integer test
independently of these solvers and of the Fourier reduction.

## From disjoint blocks to shared inputs

Let $V\subseteq\mathbb Z_7^n$. Suppose $r$ distinct targets each
have their parity on all of $V$ given by an arbitrary Boolean
function of **one linear form in at most two other letters**.
Coefficients, masks and inputs may differ by target. Then
$$
\vartheta(C_7^{\boxtimes n}[V])\le T^n\exp(-c_2 r)
$$
for an absolute $c_2>0$. More generally one may also allow forms
of any fixed bounded arity with all nonzero coefficients equal
up to sign, with a constant depending on the arity bound.

First consider one relation. Absorb common scaling in the mask
and reflect individual input cycles. For two unequal coefficients
up to sign, swapping inputs if necessary reduces their ratio to
2 since the remaining ratios are $\pm2,\pm2^{-1}$. Apply the
certificates. For a signed sum of $k\ge1$ inputs, choose a triple
$A$ where the Boolean function is constant and a triple $B$ of
wrong-parity output symbols. Use the functions of Lemma 1 in
[single predictions](SINGLE_PREDICTION.md) to form
$$
g(x,z)=f_A(\textstyle\sum_i\pm x_i)f_B(z).
$$
All frequencies are low in each coordinate by expansion in
characters. The sum is $7^{k-1}$ and $g$ vanishes on every
allowed word. Thus $g$ is in the range of the transpose of the
tensor representation and its representing vector has nonzero
handle overlap. Projecting off this vector as in Lemma 2 gives
a strict factor. Constants use the one-letter lemma directly.
For each fixed maximum arity $k$, finiteness gives a common
factor $e^{-b_k}<1$ on single blocks of at most $k+1$ letters.

Induct on maximum arity starting with $c_0=b_0$. At arity $k$
choose a maximal disjoint family of $m$ blocks (target plus its
inputs). By induced containment and multiplicativity of theta
we gain $b_k m$ in log units. Alternatively fix all letters in
the union of size $h\le(k+1)m$. Every remaining target outside
the union loses at least one input by maximality. Restrictions
preserve the allowed class of forms, including a constant shift
absorbed into the Boolean function. At least $r-h$ targets remain.
Summing theta over the at most $7^h$ fibers gives a log gain of
at least $c_{k-1}r-(c_{k-1}+\log(7/T))h$.
Taking the larger of the two bounds gives the valid choice
$$
c_k=\frac{b_k c_{k-1}}{b_k+(k+1)(c_{k-1}+\log(7/T))}>0.
$$

Consequently a code of size $T^n\exp(-o(n))$ has only $o(n)$
such targets for each fixed arity bound. A cover by $\exp(o(n))$
pieces each with at least $\delta n$ targets for fixed $\delta>0$
also incurs an exponential loss by subadditivity. The pentagon
fails the wrong-parity triple step, consistently with its perfect
square code and nonlinear keyed products. No multiplicative graph
invariant or general strictness test for other graphs is asserted.

A two-input truth table need not factor through a linear form.
An unrestricted parity tree may also read its entire prefix.
A prediction valid only after fixing a long prefix does not count
without charging for that partition. The missing implication is
a structural reason for many cheap predictions in near-optimal
trees, or another mechanism for charging long dependencies.

## Joint prediction errors

Unlike the [shared selector test](../../2026-12-27_move99-configuration-entropy/SELECTORS.md)
on sampled reports, this test charges an entire error pattern on
the original letters. It does not assume independent errors.
For a uniform word in a nonempty separated code $C$ and any fixed
collection of the above predictors with distinct targets, let
$E$ be the vector of parity errors. Each fiber $E=e$ obeys exact
predictions after flipping the masks specified by $e$. Hence
$$
H_\infty(E)=-\log\max_e\Pr(E=e)
\ge c_k r-\log(T^n/|C|).
$$
All logs are natural. This also applies to the joint description
$(J,E)$ if an index $J$ chooses the entire predictor list, with
at least $r$ targets for each index. The index may depend on the
word. For fixed list length $r$, average bit error $p$ then gives
$H(J)+r h(p)\ge c_k r-\log(T^n/|C|)$ by subadditivity and
concavity of binary entropy $h$. Thus vanishing bit error with
sublinear index entropy is impossible at positive target density
along a sequence attaining the theta rate. No such prediction
scheme is known for unrestricted optimal codes.
