# The fifth logarithm conditional on the cubic

Use [Cubic inventory](CUBIC_INVENTORY.md) for notation, feasibility,
the class number argument and positivity. The rational norm there
forgets which prime above p supplied a choice. This matters at the
next digit. We keep the same ideal for both characters. For the
unrestricted problem see the [subcode reduction](DIVISIBLE_PACKETS.md).

## Exact signed list

Extend the substitution $\zeta\mapsto\exp(t)$ through degree five
in $\mathbb F_7[t]/(t^6)$, using $\Phi_7(X)=(X-1)^6\bmod7$.
For $j=3,5$ take the coefficient $\lambda_j$ of the logarithm
after dividing out the nonzero constant term. As before these
maps are additive on products, kill all units and transform by
$u^j$ under $\sigma_u$. For a centered line histogram of mass M
prime to seven and moments $F_i=\sum_x x^ih_x\bmod7$,
$$
 \lambda_3=F_3/(6M),\qquad
 \lambda_5=F_5/(120M)-F_2F_3/(12M^2).
$$
For a common code these are homogeneous polynomials in the
direction of degrees three and five. The difference histogram
fixes $2MF_2$ as its second moment.

For every nonfixed conjugate prime pair dividing the power B
write e for its common exponent and
$w_P=(\lambda_3(P),\lambda_5(P))$ using a generator. By the signed
realization proof in Cubic inventory the exact joint list is
$$
 \sum_{\{P,\bar P\}}\{(2i-e)w_P:0\le i\le e\}\subseteq\mathbb F_7^2 .
$$
Both signs change together. The same $6T<(M+7)^2$ test suffices for
nonnegativity. For $p\equiv2,4\bmod7$ the fifth coordinate vanishes
since Frobenius fixes the prime and acts nontrivially at degree five.
Use the quadratic-field formula for the cubic in this case.

## Fully split primes without a generator search

Let $p\equiv1\bmod7$, $m=(p-1)/7$ and z have order seven modulo p.
Index primes by $P_a=(p,\zeta-z^a)$, $1\le a\le6$. Define
$\chi(x)=\zeta^r$ when $x^m=z^r$ for nonzero x and put $\chi(0)=0$.
The Jacobi sum $J=\sum_x\chi(x)\chi(1-x)$ has ideal $P_1P_2P_3$.

Indeed modulo $P_a$ expand $\sum_x x^{am}(1-x)^{am}$. Positive
powers sum to zero except multiples of $p-1$, which sum to $-1$.
This gives zero for $a\le3$ and
$u_a=-(-1)^{(7-a)m}\binom{am}{(7-a)m}\ne0\bmod p$ otherwise.
Also $J\bar J=p$. In the double sum write $x=uy$ for $y\ne0,1$.
The inner sum of $\chi((1-uy)/(1-y))$ is $p-2$ for $u=1$ and
$-1-\chi(u)$ otherwise by the fractional linear bijection.
Sum against $\chi(u)$ using the nontriviality of both $\chi$ and
$\chi^2$. The same holds at all conjugates, so the three divisors
already account for the norm $p^3$.

Now $\sigma_uP_a=P_{a/u}$ and the sums of $a^{-3},a^{-5}$ over
$a=1,2,3$ are $1,-1\bmod7$. Thus
$$
 w_{P_a}=(a^3\lambda_3(J),-a\lambda_5(J)).
$$
The exponent at $P_a$ can be read by evaluating B at the unique
lift of the simple root $z^a$ modulo successive powers of p.
Indeed the distinct roots give the six factors of the cyclotomic
ring modulo each such power by the Chinese remainder theorem.

To recover J, take the centered residues
$$
 b_j=7^{-1}\sum_{a=4}^6 u_a(z^{-aj}-z^{-6a})\pmod p.
$$
If $h_j$ count occurrences of $\zeta^j$ in J, Fourier inversion
gives $b_j=h_j-h_6\bmod p$. Over the complex numbers the same
difference has modulus at most $12\sqrt p/7<p/2$ since $p\ge29$.
Thus $J=\sum b_j\zeta^j$ exactly. This is an arithmetic formula,
with no polynomial bit complexity claim.

At mass six, the two cyclic difference lists
$(8,5,4,5,5,4,5)$ and $(8,4,5,5,5,5,4)$ both have rational norm
29 and satisfy automatic positivity. Their lists are respectively
$\{(3,6),(4,1)\}$ and $\{(3,5),(4,2)\}$. Thus the norm alone loses
the conditional value.

## Propagation under products

On a base code suppose the directions with singleton joint list
$(0,0)$ have full quadratic evaluation rank, the directions whose
signed list is a graph over the cubic have full quintic rank, and
the zero frequency introduces only fixed primes. Then conditional
on a common cubic the fifth polynomial is unique if it exists on
every product power. In fact on k copies in dimension d the
conditional evaluation rank is $\binom{dk+4}{5}$.

Use one block from the second set and all others from the first
or zero. Prime multiplicities add, so the joint lists add even
when the same prime occurs in different factors. Scale the blocks
independently by nonzero residues to separate multidegrees since
0 through 5 give distinct characters. For each multidegree at most
one component exceeds two. Use the second set there, or on any
occupied block if none does. Full homogeneous evaluation rank implies
the lower ranks by multiplication by a monomial, so tensor evaluation
is injective in every multidegree. This also proves uniqueness for
nonnegative lists.

On the pinned 367 seed just 17 directions with only fixed prime
factors have quadratic rank 15. The 969 prime directions with
nonzero cubic have quintic rank 126. The [integer check](../checks/odd_inventory.py)
also compares direct character sums and the three binomials for
the 110 split primes below 5000, and compares actual centered
histograms through mass ten excluding seven against the joint lists.
These rank hypotheses are specific to the seed. They are unnecessary
for the unrestricted subcode reduction.
