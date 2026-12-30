# A bit hidden from the fundamental

[Diamond](DIAMOND.md) recovers *which words were chosen* with two
rotating planes. [Waves](WAVES.md) gives their normalization.
Change the old inverse problem. Require the two indistinguishable
choices to **coexist in one separated packing**. The receiver
can then read their label, even though a specified set of
harmonic measurements of the two populations agrees exactly.
This is a finite torus version of the switching configurations in
[discrete tomography](https://pub.math.leidenuniv.nl/~tijdemanr/DiscTom.pdf).
There is no assumption of a Lie group beyond cyclic translations.

## What comes free

Write $z=\exp(2\pi i/7)$. One letter has unit vector
$$
 (\sqrt{b_0},\sqrt{2b_1}z^x,\sqrt{2b_2}z^{2x})\in
 \mathbb R\oplus\mathbb C^2,\quad
 b_j=(1+2u\cos(2\pi j/7))/7,\quad u=1/(2\cos(\pi/7)).
$$
The real inner product is the Diamond kernel since $b_3=0$.
There are four rotating real coordinates and one fixed coordinate.
On the unit circle the powers are restrictions of harmonic
polynomials. For a **single** phase its square comes for free.
For sums the cross terms matter. The lines $(t,2t+s)$ for fixed
$s$ each give seven separated words. Their moment at $(a,b)$
is $7z^{bs}$ if $a+2b=0$ modulo seven and zero otherwise.
Every moment in $\{0,\pm1\}^2$ is independent of $s$, yet
$(-2,1)$ reads the shift. These lines cannot all coexist, as
$(0,0)$ and $(0,1)$ collide.

## A simultaneous split inside every large packing

Take any separated set A of M words of length n. Measure
$\sum_{x\in A}z^{k\cdot x}$ for every frequency in
$\{0,\pm1,\pm2\}^n$ with at most t octave entries ($\pm2$).
There are
$$
 D=\sum_{j=0}^t {n\choose j}2^j3^{n-j}
$$
such frequencies. We can discard at most $7D\log_2(M+1)$ words
and partition the rest into two equal parts with **identical**
measurements. Indeed record all seven residue counts for each k
on every subset of the remaining m words. While
$2^m>(M+1)^{7D}$ two distinct subsets agree. Cancel their
intersection, assign the differences to opposite sides and remove
both. Each pair has equal size and each is nonempty. Repeat until
the inequality fails. The same equality persists on the two unions
of output cubes by convolution. It also persists for their respective
complements. The unions themselves are disjoint by separation.

For $M=\exp(nC+o(n))$, $C=\log\Theta(C_7)$, the discarded
fraction is exponentially small whenever $t=\lfloor pn\rfloor$,
$0\le p<2/5$ and
$$
 h(p)+(1-p)\log3+p\log2<C.
$$
Here h is binary entropy in nats, by the binomial exponent.
In particular $p=.0179$ works throughout the current corridor.
With all octaves available, the two parts cannot agree since
their difference has strictly positive quadratic form under
the product kernel (it restricts to identity on A). In fact the
signed transform of the split has total squared mass equal to
the retained count under product weights b, all above t.
The first harmonic alone therefore fails even with exact precision
and a common admissible codebook. This is stronger than ambiguity
between two separately legal packings.

The bit is a function of the decoded word. On the retained set of
size 2m there are m possibilities conditional on each label.
Treating the m possibilities as 2m under each label would double
count the information. Conversely, a putative upper proof from
a forced nonzero low harmonic of **every** balanced signing must
survive the construction above. To improve capacity one needs
an upper limit on how much signed mass can coexist with separation
in the remaining frequencies, or a construction that increases the
total number of separated words. The split alone does neither.

## What an observer of earlier notes can infer

At $p=.0179$ one can simultaneously include **all** projections
onto at most $s=\lfloor .29n\rfloor$ sites. For each subset in the pigeonhole argument
append its counts for each cylinder on those sites. This adds at
most $\sum_{j\le s}{n\choose j}7^j$ counters with exponent
$h(.29)+.29\log7<\log(3.258)$, preserving the conclusion. Thus for a
uniform retained word the fair label remains exactly fair given
any s input positions, even chosen adaptively. Each leaf of the
observation tree is a cylinder after fixing any private randomness.
The statement extends to outputs generated locally from those
positions with independent noise. In contrast the full channel
output determines the label for every allowed noise realization.

For any fixed edge, the two halves consequently give the same
sum of either oriented completion weight restricted to any s sites,
since that weight depends only on those sites. This argument
does **not** pass to the product over all n sites or to an exact
joint type. Such a transfer would need a separate estimate.

## Controls

The counting lemma applies to any finite list of modular tests.
The strict rate comparison uses seven. The pentagon and its nonlinear
keyed product have root $\sqrt5<3$, and its kernel already uses
only the fundamental. A nonzero signed difference supported inside
one such packing has positive energy there. W32.3 and Haemers G27
supply no assumed cyclic phases or rate comparison. No graph-wide
strict inequality follows.
