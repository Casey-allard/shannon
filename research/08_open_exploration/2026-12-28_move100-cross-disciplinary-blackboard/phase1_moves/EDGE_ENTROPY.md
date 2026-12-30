# Sharp entropy contraction of the heptagon edge channel

Let K send a heptagon symbol to itself or its successor with
equal probability. For relative entropy to uniform D we prove
$$
 D(K\mu)\le\eta D(\mu),\qquad \eta=\cos^2(\pi/7).
$$
The constant is sharp by perturbing the uniform law by a small
first cosine and expanding entropy to second order. We need
the exact constant on spectator coordinates. The only external
inequality used below beyond elementary calculus is
[Frank and Ivanisvili, Theorem 2](https://arxiv.org/pdf/2605.29035),
the cubic Sobolev inequality. We derive the needed norm
inequality explicitly because the log Sobolev statement by
itself concerns continuous time.

## Norm inequality

Use uniform means denoted by brackets, and let A average
the two neighbors. Put $s=1-\cos(2\pi/7)$ and $p=2-s=2\eta$.
For $x\ge0$, $\langle x^2\rangle=1$, put
$$
 m=\langle x\rangle,\quad a=1-m,\quad
 C=\langle(x-1)^2(x+2)\rangle/3,\qquad Z=\max(C,1-m^2).
$$
The cited theorem and ordinary Poincaré give
$1-\langle x A x\rangle\ge sZ$. In their notation the mean
squared discrete gradient equals twice our energy.
It suffices to prove $\langle x^p\rangle\ge(1-sZ)^{p/2}$.
The base is nonnegative since $\langle x A x\rangle\ge0$.

Taylor expansion at one with integral fourth remainder gives
$$
 \langle x^p\rangle\ge 1-\frac p2 s
 \left[2as+(1-s)C-\frac{(1-s^2)a^2}{3D_*}\right],
 \qquad D_*=\mathbb E_t\langle(1+t(x-1))^{2+s}\rangle,
$$
where t has density $4(1-t)^3$ on $[0,1]$. Indeed the first
three centered moments are $-a,2a,3C-6a$. Divide the fourth
derivative coefficient $p(1-s)s(1+s)/24$ by $(p/2)s$.
Cauchy–Schwarz on the product space of t and the cycle bounds
the remaining mean of $(x-1)^4/(1+t(x-1))^{2+s}$ below by
$4a^2/D_*$. Zeros follow by continuity of the integral
remainder or direct integration at zero.

For $y=1+t(x-1)$ use $y^{2+s}\le(1-s)y^2+sy^3$.
Then $\langle y^2\rangle=1-2at(1-t)$ and
$\langle y^3\rangle=1-3at(1-t)^2+t^3(\langle x^3\rangle-1)$.
Since $\langle x^3\rangle\le\sqrt7$, $\mathbb E t^3=1/35$,
$\mathbb E t(1-t)=2/15$ and $.3764<s<.3766$,
$$
 D_*\le1+s(\sqrt7-1)/35-4(1-s)a/15\le1.018-.166a.
$$
On the other side, by the negative third derivative of $(1-sZ)^{p/2}$ in Z,
$$
 (1-sZ)^{p/2}\le 1-\tfrac p2 s[Z+s^2 Z^2/4].
$$
Now $2as+(1-s)C-Z\le s(2a-Z)\le sa^2$.
If $a>0$, $\langle x^3\rangle\ge1/m$ by Cauchy–Schwarz, hence
$Z/a\ge\max(1+m,1+1/(3m))\ge1+1/\sqrt3$.
For $m\le .8$ use $D_*\le .985$ and $Z/a\ge1.577$.
Otherwise use $D_*\le1.018$ and $Z/a\ge1.8$.
Both give $(1-s^2)/(3D_*)+s^2(Z/a)^2/4>s$.
The constant case is immediate. This proves
$\langle x A x\rangle\le\|x\|_p^2$ by homogeneity.

For any real f take $x=\exp(f/(2\eta))$.
Then $\langle\exp(K^*f/\eta)\rangle=\langle x A x\rangle$
and $\eta\log\langle\exp(K^*f/\eta)\rangle\le
\log\langle\exp f\rangle$. Taking the variational formula
for relative entropy proves the contraction.

## Quotients and products

On three heptagon coordinates divide by any line with all
entries nonzero, including both tight quotient types.
Noise is the image of three independent K increments.
Lift a law uniformly over its line fibers. Its deficit from
uniform is unchanged by lifting, before or after noise.
All one-coordinate marginals of the lift are uniform.

For any coordinate, applying K there gives a new joint deficit
at most $\eta$ times the old one plus $1-\eta$ times the deficit
with that coordinate deleted, by conditioning on all others.
Iterating bounds the final deficit by the expected initial
deficit on a random subset retaining coordinates independently
with probability $\eta$. The sum of the three two-coordinate
deficits is at most $3/2$ times the original deficit:
each pair of these deficits sums to at most the full deficit
by entropy submodularity and uniformity of the shared letter.
Therefore either quotient channel contracts with coefficient
$$
 \beta=\eta^3+\tfrac32\eta^2(1-\eta)<\eta .
$$
A product of channels with common coefficient contracts with
that coefficient by the entropy chain rule, conditioning on
earlier inputs instead of their noisy versions. For a joint
input $(S,X)$ of free and quotient letters with noisy output B,
the same ordering gives
$$
 D(B)\le \eta D(S)+\beta\,\mathbb E_S D(X\mid S).
$$
Every D here is relative to uniform on the indicated alphabet.
