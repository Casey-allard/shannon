# The minimum field and a quantifier that changes the answer

[Recovery](HARMONIC_RECOVERY.md) uses the actual packing.
[G218](../G218.md#exact-deficit-of-the-softened-field) requires the
same packing to cover every target. Can one enforce this by weighting
each target inequality by the square of an arbitrary low-degree
polynomial in the selected and unselected bits? This allows signed
linear combinations of all harmonic sums and their products, well
beyond conditioning on a short list of words.

**Even distributions on genuine codes can pass this test for a
family that no individual code can cover.** The distinction is
whether a square can locate which target has been missed.

## Statement

Fix a nominal root B, either the true capacity R or the supremum
$c_r$ of the roots of the fixed-size degree $2r$ systems of
[Moment lift](MOMENT_LIFT.md) for fixed $r\ge1$. Use actual
expectations in the first case and those systems in the second.
Take any degree $p=e^{o(n)}$ in the first case, or $p=r-1$ in
the second. Write $X_x$ for membership bits and $X(S)$ for their sum
on S. There are systems of size $M=B^{n-o(n)}$, integers $h=o(n)$
and $L_n=e^{o(n)}$ such that for **every** set D with
$M|D|/7^n\ge L_n$ and every polynomial f of degree at most p,
$$
 E[f^2 X(D^{+h})]\ \ge\ \frac{M|D|}{7^n L_n} E[f^2]. \tag{1}
$$
Expansion is by Hamming distance. In the first case E is one
distribution of actual separated sets of common size M. In the
second case the exponent cannot improve by imposing (1), since
the unconstrained systems already bound it by definition.
No assertion that $c_2=T$ is used.

Take D to be a distance shell around an output cube. Define
$a_B$ by $D_{KL}(a_B\Vert5/7)=\log B$ below $5/7$.
For each fixed $0<s\le1$, write $p_s=5s/(2+5s)$ and
$b=\max(a_B,p_s)$. For every output y,
$$
 E[f^2\Phi_X(y;s)]\ge
 M((2+5s)/7)^n\exp[-nD_{KL}(b\Vert p_s)-o(n)] E[f^2]. \tag{2}
$$
Indeed take shell fraction tending to b with mean count at least
$L_n$, approaching from above at the critical radius sufficiently
slowly to dominate all sublinear losses. At $b=5/7$ take the mode.
Expansion costs at most h extra errors. Apply the binomial type
estimate and the entropy identity in G218. Thus at the candidate
transition the soft lower bound adds no exponential restriction at
any fixed level. An improvement must constrain the original moments
or use more information.

## Independent copies and the square

Choose a body of length $d=wt$ with $w=\lceil\log n\rceil$ and
$t$ blocks, reserving $h=n-d=o(n)$ tag positions. Take an optimal
block system of size A (an optimal code for the genuine case).
Independently at every parent use its uniformly translated version.
Use a uniform cyclic rotation of the blocks. These operations are
valid for moments by the union and Gram argument in Moment lift.
Write $m=A^t$ and $q=A/7^w$.

For any body set H with $\mu=m|H|/7^d\ge1$, write Z for its
occupancy count. In the mixture retaining the rotation as a latent
index there is a subcount U of Z with
$$
 u=E U\ge\mu/(2t),\qquad E U^2\le K\mu u,
 \quad K=1+2t^3/q.
$$
Use the good words with their designated rotation from
[Arbitrary hits](ARBITRARY_HITS.md#cyclic-conditional-probabilities).
The calculation there needs only singleton and pair moments.
Two paths sharing j initial blocks have joint entry at most
$q^t q^{t-j-1}$ by the singleton bound on the divergence pair
and independence thereafter. The pair bound follows from the PSD
two-by-two minor. All discarded terms in the count have nonnegative
localizing forms since $E[X_x f^2]=E[(X_x f)^2]\ge0$ at the stated
degree, also for each fixed rotation.

Use J independent bodies with distinct tags from $\{0,2\}^h$.
Then $M=Jm$. Choose $J\ge100(1+p)2tK$, possible with
$\log J=o(n)$ since $1/q\le 7^w$. For example first replace t by
n in this lower bound and take its ceiling, then reserve
$\lceil\log_2 J\rceil$ sites plus block rounding.
Project D onto the body to get H. Then $|H|\ge |D|/7^h$ and
every tagged hit belongs to $D^{+h}$.

For copy i split f as $g_i+b_i$ by averaging that copy and keeping
the centered remainder. With $\|f\|^2=E f^2$,
$$
 \sum_i\|b_i\|^2\le p\|f\|^2.
$$
Indeed expand each monomial as products of centered factors and
constants by copy. Components on distinct supports are orthogonal
and each support has size at most p. This holds in tensor Gram
spaces too, including the direct sum over independent rotations.
Only the bits appear in f. Averaging f over a copy does not
increase degree. Apply Cauchy to $U_i g_i$ and $b_i$ (degree at
most $p+1$) and drop $E[U_i b_i^2]\ge0$. Then
$$
 E[f^2\sum_i Z_i]\ge
 u\big[J-p-2\sqrt{2tK Jp}\big]\|f\|^2
 \ge Ju\|f\|^2/2 .
$$
This gives (1) with $L_n=\max(J,4t)$, ensuring $\mu\ge1$.
The same proof works for integer or real fixed masses with the
corresponding choice of $c_r$.

## A direct false inference

For **every** causal table offering two letters after each preceding
prefix let D consist of the words missing at most $an$ requests.
Its size is the same binomial volume as for fixed pairs. Expansion
can change subsequent requests, so (1) by itself does not work here.
Instead take H directly on the first d sites with at most $ad$
errors and place tags **last**. Its volume is again the binomial
volume, and every hit misses at most $ad+h$ requests. The very same
distribution and square estimate apply for every table at once.

Choose $a=0.05$. Already $D_{KL}(a\Vert5/7)<\log3$.
Even starting with the explicit ternary code suffices. Yet the
[six-child necessity](DEEPEST_HOLE.md#which-adaptive-targets-can-be-imposed)
forces some table to cost more than 0.33n errors on any separated
code. Thus the expectation tests pass an impossible demand even
using true sets. For the ordinary field (2) makes no such claim
of impossibility. It compares the strengthened and original
relaxations.

The pentagon diagonal and its keyed powers admit the same argument
at their actual rate using the pentagon volumes. The copy estimate
is alphabet independent. Body translations need only transitivity,
and tags two separated letters, as in Arbitrary hits. It assumes
no theta equality for W32.3 or Haemers graphs.
