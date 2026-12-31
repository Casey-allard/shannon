# Shorter slope envelopes

Use the notation and graph U of the
[envelope proof](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ENVELOPE.md).
Its implication (1) also holds with
$$
 150\le kh\le151,\qquad \text{threshold } 2^{77}D.
$$
The old grid bound charged worst-case errors independently of
empirical mass. Use unbiased rounding on the maximizing face
and the Gemini audit's one-site curvature improvement.

## Curvature by Hölder

For any theta-body point of the heptagon with coverage c, let
$A=2T/7$, $p=61/20$, $q=1/(1-\beta)$, u uniform and $y\in Y$.
AM-GM bounds its pairing with $a_{y,b}$ by
$6^{b-1}\sum_j c_j y_j^b$. If $\min c\ge.16$, the
[interior moment](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/INTERIOR_SLOPE.md)
gives $\sum c_j^p\le7A^p$. Apply Hölder with conjugate $1/B$.
The result is $e^h(\sum y_j^r/7^{1-r})^B$ with $r=b/B$.
Since $(x^r)''\le-r(1-r)$ on $(0,1]$, expansion at $1/7$
gives logarithmic loss at least
$b(B-b)\|y-u\|_2^2/(2B7^{1-r})$ with coefficient above .007
by $B-b>.019$, $B<.673$ and $7^{1-r}<1.11$.

Otherwise let x be y at a minimizing coordinate. On the remaining
six apply the [coverage moment](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OUTPUT_SLOPE.md)
$\sum c_j^q\le6$, Hölder with conjugate $1/\beta$, and Jensen for
the power $b/\beta$. The resulting bound
$.16(6x)^b/6+(1-x)^b$ decreases for $x\ge.01$ by differentiation
since $.16(.06)^{-.36}<1$. At .01 it decreases with b.
Use $.06^{.64}<.16521$ (raise to power 25) and
$.99^{.64}\le1-.0064-.64(.36)(.01)^2/2$ to get less than .998.
Thus in both cases the log bound is $h-\|y-u\|_2^2/500$.
Apply weighted theta multiplicativity.

## Grid on the maximizing face

Take $m=100\lceil\sqrt{k}/20\rceil$. Since $h<.013(.155)$,
$k>74000$ and $5\le m/\sqrt{k}\le5.4$. Let y maximize a
word's weight with empirical output law $\mu$. On the free
coordinates $\mu_j/y_j$ is constant and at most $1/.93$
since at most .07 mass is fixed at the floor.

Round each $my_j$ up or down preserving its expectation and
their sum. The fractional parts belong to a cube slice with
integral sum. Its vertices are integral since two fractional
entries admit opposite perturbations and one alone is impossible.
Take any convex decomposition into vertices. Dividing by m
gives grid point z with fixed floor entries and each variance
at most $1/(4m^2)$. For $s_j=(z_j-y_j)/y_j$ we have
$|s_j|<.08$, so $-\log(1+s_j)\le-s_j+s_j^2/(2\cdot.92)$
by integrating the derivative. The expected log loss is at most
$$
 \frac{bk}{8(.92)m^2}\sum_{j\ \mathrm{free}}\mu_j/y_j^2
 \le\frac{.653\cdot700}{8(.92)(.93)25}<2.68 .
$$
Some rounding attains this bound. As in (4) of the envelope
proof, take $\lambda=1/48$. If every grid tuple has weighted
sum at most one, the log cost per block after removing D is at most
$$
 2.68+151/48+6\log(1+5.4\sqrt{24000\pi})
 <50<77\log2-3.2 .
$$
The opposite implication uses $.37(150)-\log2>77\log2$.
This also retains the host shortening margin 3.2 for the new
threshold. A uniform capacity estimate on U is still required.

[Exact margin replay](../checks/smaller_envelope.py) uses rational
power comparisons and elementary series bounds. The moment bounds
and the interval for beta are inherited from the cited arguments.
