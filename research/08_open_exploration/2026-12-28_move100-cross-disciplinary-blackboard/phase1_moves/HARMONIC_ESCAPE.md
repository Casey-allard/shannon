# Exponential escape from every prescribed sequence of harmonic pairs

[Move 92](../../2026-12-26_move92-wiles-euler-complex-phases-cyclotomic-halfnorm-and-galois-3color/README.md) measured a falling share on $\{0,\pm3\}^n$ in finite codes. [G138](../G138.md) rules out genuine positive laws supported spectrally inside this band as a repair of [Last note](LAST_NOTE.md). Here we allow every mode, including mixed modes. The single-kernel barrier B17 concerns obtaining an improved capacity from a quadratic energy. We bound how much of the actual word vector can lie near a band by using its support size and a **cubic** norm. This is not an improved capacity bound.

## Statement

Choose any $j_i\in\{1,2,3\}$ before sampling a frequency. Call an index exceptional for $\xi$ if $\xi_i\notin\{0,\pm j_i\}$. Let $\Pi$ project orthogonally onto all Fourier characters with at most $n/1000$ exceptions. Use counting norms and unitary Fourier transform.

* For **any** complex vector $f$ supported on at most $T^n$ words, including arbitrary amplitudes on any separated code,
$$
 \|\Pi f\|_2^2\le 1.001^{-n}\|f\|_2^2 .
$$
* For **any** physical theta diagonal $p$,
$$
 T^n\|\Pi p\|_2^2\le 1.001^{-n}.
$$
Consequently if $L(p)=o(n)$ in [Cut information](CUT_INFORMATION.md), the fraction of its squared norm in this region is at most $1.001^{-n}e^{o(n)}$. Indeed $H(p)\le L(p)+\log A_n$ gives $\|p\|_2^2\ge e^{-H(p)}$. This rules out building such diagonals even as relative Euclidean approximations by subexponentially many almost pure bands. For a union use the sum of the squared projection bounds.

In particular, a frequency drawn with probability proportional to squared Fourier magnitude on a code needs extensive contributions from at least two of the three harmonic pairs except with exponentially small probability. Apply the result for each of the three constant choices, so the two smaller counts sum to more than $n/1000$. The statement does not force all three to occur.

## Proof with integer certificate

For a real one-letter amplitude $z_s=a+b\cos(2\pi s/7)+c\sin(2\pi s/7)$,
$$
 \sum_s |z_s|^3\le B\left(\sum_s |z_s|^2\right)^{3/2},\qquad B=.541.
$$
Here is the full verification method in [harmonic.py](../checks/harmonic.py). Rescale and change global sign so one coefficient equals 20 and both others lie in $[-20,20]$. At the 5,043 integer grid entries the ratio is below .539. The program brackets the three cosines by the three roots of $8x^3+4x^2-4x-1$, obtained by summing seventh roots of unity in conjugate pairs. It bounds the sines by integer square roots and rounds each absolute value upward. The squared norm is exactly $7(2a^2+b^2+c^2)/2$. To pass off grid, independently round both free coefficients to adjacent integers preserving their expectations. Each variance is at most $1/4$, so the expected squared norm increases by a factor at most $1+3/(4\cdot20^2)$. Apply convexity of the **squared** 3-norm, then the grid bound. The resulting cubic constant is below .541.

The estimate survives permuting sites of the seven-point alphabet to change the harmonic, and complex amplitudes by the triangle inequality for the $3/2$-norm of $(\Re z)^2+(\Im z)^2$. Thus $\|z\|_3^2\le .6641\|z\|_2^2$. On an unrestricted letter the constant is one. These constants multiply on tensor subspaces, including entangled vectors: apply the last-letter inequality on each slice, then the triangle inequality for the $3/2$-norm of the sum of squared slices in the remaining variables, and induct.

Allow arbitrary frequencies on a fixed exceptional set $S$ and just the three specified frequencies elsewhere. By duality the squared projection norm is at most $.6641^{n-|S|}\|f\|_{3/2}^2$. Summing over all candidate sets overcounts only nonnegative Fourier weights. With $z=.001$,
$$
 \|\Pi f\|_2^2\le z^{-n/1000}(.6641+z)^n\|f\|_{3/2}^2 .
$$
For the first claim Hölder gives $\|f\|_{3/2}^2\le T^{n/3}\|f\|_2^2$. For the second, $p_i\le T^{-n}$ gives $\|p\|_{3/2}^2\le T^{-2n/3}$. The [integer check](../checks/harmonic.py) verifies $1000^{1/1000}(.6651)T^{1/3}<1/1.001$.

## Controls and scope

The pentagon also passes with its own constants! The same grid proof in the checker gives .641 on grid, .643 off grid, .746 for the squared norm, and the same exponential conclusion at $T=\sqrt5$. This covers both the repeated optimal diagonal and the nonlinear keyed pentagon. A proposed strictness proof from escape alone would therefore be false. No claim is made for Haemers' graph or a W32.3 spectral value. The estimate holds also for random sets of the same size.

## Direct test on positive pair mixtures

Write $A=\mathbb E[ff^*]$ with each $f$ a genuine probability law. Interpolating between norms one and two gives $\|f\|_{3/2}^2\le\|f\|_2^{4/3}$. Jensen therefore gives
$$
 T^n\operatorname{tr}(\Pi A)\le 1.001^{-n}(T^n\operatorname{tr}A)^{2/3}.
$$
Thus the near-band energy is exponentially small on the theta scale whenever the collision probability is at most $T^{-n}e^{o(n)}$, since it dominates the trace. The signed imitation in Last note has its **entire** range in this projection for large $n$: only its guard and $m=o(n)$ prefix positions need exceptions. Its trace is $T^{-n}e^{o(n)}$ by the equal-prefix calculation. Hence even preserving a subexponential fraction of that projected trace in a genuine mixture at the target collision rate is impossible. This is stronger than requiring a change in exact Fourier support.
