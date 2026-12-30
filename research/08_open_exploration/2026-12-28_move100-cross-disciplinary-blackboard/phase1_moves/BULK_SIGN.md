# Signed energy can occupy the full typical band

[G215](../G215.md#review) asked whether the bulk spectral energy
is incompatible with a signed packing. Mere existence of exact
low-frequency zeros in [Hidden octave](HIDDEN_OCTAVE.md) gives
no control on this energy. Change how the signing is chosen.
For **any** separated code with $M\ge3.258^n$ one can retain
all but an exponentially small fraction, impose the same exact
harmonic and projection identities, and satisfy both conclusions
below. These hold also on the pooled codes of
[Common messages](COMMON_MESSAGES.md), with physical tags included.

1. The distribution of frequency counts under normalized signed
   energy is exponentially close in total variation to the
   multinomial distribution of independent Lovász frequencies.
2. Every nonzero displacement has exponentially small normalized
   signed autocorrelation, with exact zero for confusable shifts.

There is a third, deterministic conclusion below about the signed
orientation sum. It separates the behavior of signed and unsigned
triple counts.

## Coupling to random signs

Let H bound the log of the number of possible vectors of exact
test results on all signings. Use integer residue counts and
cylinder counts from Hidden octave with signs, each between
$-M$ and M. Thus $H/M\le e^{-\delta n}$ for some fixed
$\delta>0$. Include the constant test. Let B be a largest fiber
in the sign cube. For independent fair signs r let d(r) be
Hamming distance to B. It is 1-Lipschitz in each input. By
[bounded differences](https://www.cl.cam.ac.uk/teaching/2122/RandAlgthm/lec23_concentration.pdf)
$$
 e^{-H}\le\Pr(d=0)\le\exp(-2(\mathbb Ed)^2/M).
$$
Pick a nearest element a(r) with deterministic ties. Then
$$
 \Delta=(a(r)-a(-r))/2
$$
is a signed partial coloring with zero tests. It differs from r
on at most $d(r)+d(-r)$ sites of the **sign cube**, i.e. words.
The expected count of changes including erasures is at most
$\sqrt{2MH}$. This works on small subcodes as well, where the
bound may be vacuous. For a single large code apply Markov.

## Full-frequency statistics

Use $b_j$ of Hidden octave (sum one), and define
$$
 (U a)_k=\sqrt{\prod_i b_{k_i}}\sum_x a_x\omega^{k\cdot x}.
$$
This is an isometry on code coordinates since the product Gram
restricts to identity. For any frequency set A write
$P=U^*1_A U$. Then $0\preceq P\preceq I$ and
$$
 \mathbb E\|1_A Ur\|^2=\operatorname{tr}P=M b^{\otimes n}(A),
 \qquad \operatorname{Var}(r^*Pr)\le2\operatorname{tr}(P^2)\le2M.
$$
The variance follows by pairing off-diagonal signs. Apply
Chebyshev at error $M^{3/4}$ to each of polynomially many
frequency histograms. For the shift sum
$\sum_x r_x r_{x+d}$ extend by zero off the code. For nonzero d
it has mean zero and each sign change costs at most four.
Bounded differences at the same error absorbs all $7^n$ shifts.
If m signs change the shift sum changes by at most $4m$.
The whole squared spectral vector changes in one-norm by at most
$4\sqrt{mM}$ by the isometry and Cauchy. Renormalizing by the
retained count completes both conclusions. In particular almost
all energy lies within any fixed positive tolerance of octave
fraction $2b_2$, by binomial concentration. This estimate concerns
the weighted signed transform itself, not just the reference law.

## Simultaneous with the message construction

Apply the coupling separately on each uniform-type subtree before
the independent permutations and label swaps of Common messages.
For a subtree of size m, $H\le e^{(\log R-\delta)n}$ uniformly
by the same counter bound with slight slack. Jensen gives expected
changes at most $\sqrt{2H\mathbb E m}$, exponentially small
relative to $\mathbb E m=q^t|U_{\rm type}|$. This replaces the
deterministic discard bound there. Its Markov argument needs only
the expectation, and the relative mean and moment proofs still
apply. Use independent fair vectors on different trees. After
permutation and common sign flip per tree these reference vectors
are still jointly independent fair signs conditional on the
uncolored trees, permutations and swaps.

The pooled uncolored size is at least
$L\mathbb E m/2$ with high probability by concentration:
each m is bounded by $A_b^t$, with mean at least that bound
divided by a polynomial. Increase L by a polynomial if necessary.
Markov controls total sign changes relative to this lower bound.
The preceding high-probability spectral and shift conclusions on
the uncolored tagged packing therefore intersect the successful
pooling event. No claim is made about a fixed deterministic split.

## Signed contraction for either orientation

Let $F$ be either tensor from [oriented triples](ORIENTED_TRIPLES.md).
For signed weights f,g,h on a separated length-N code, suppose
the Fourier sums of f vanish on every frequency supported on at
most s sites. Then
$$
 \left|\sum_{x,y,z} f_x g_y h_z F^{\otimes N}(x,y,z)\right|
 \le (1.03)^{-s} T^{3N/2}\|f\|_2\|g\|_2\|h\|_2 .
$$
Multiply each **nonconstant** index in each of the three slots
of the absolute normalized one-site tensor by $r=1.03$.
With notation a,b,c for the three sector norms as there, its
symmetric unit-vector form is bounded by
$$
 a+(r^2-1)a(1-a^2)+r^3(1-a^2)^{3/2}/\sqrt3\le1.
$$
Indeed after factoring out $1-a$ the excess terms cost at most
$2(r^2-1)+3r^3/4<1$. The original norm proof and tensor induction
apply. Undo the multipliers on the three input arrays.
The first loses at least $r^s$ in norm by its zeros, the others
cannot grow. The feature Gram gives the stated scale. Each further
slot with such zeros gives another factor.

For the constructed label difference take $s=\lfloor .29N\rfloor$.
The same inequality on body sites alone works for repeated bodies
using a factor $\sqrt L$ per slot by grouping by tags. At theta
rate the unsigned body sum is at least $T^{3n}e^{-o(n)}$
by the exact triple counts. Hence any nonempty set of signed
slots has exponentially smaller sum. Expanding the two half
indicators gives one eighth of the total up to exponentially
small relative error for every label triple in the **weighted**
law. This does not assert that error for a specified exact type.

The isometry argument works on any orthogonal code representation
with this constant-modulus feature basis. The count threshold and
tilted trilinear estimate are specific to this heptagon problem.
They imply no strict bound on the pentagon, its nonlinear keyed
power, W32.3 or G27. A proposed obstruction must now distinguish
a prescribed signing forced by the code from a freely chosen one.
