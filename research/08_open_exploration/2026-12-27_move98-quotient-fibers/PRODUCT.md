# Fixed bias at every length under one parity

**Theorem.** All six [product tests](SECTORS.md#six-one-mode-tests-and-a-finite-length-trap) admit a fixed positive amplitude, independent of length. In fact, let $p_i$ be arbitrary quotient diagonals of physical cube theta optimizers, chosen separately on the active letters of a linear check system $K=\ker L$. Set
$$
r_i=(1-\epsilon_i)U+\epsilon_i p_i,\qquad 0\le\epsilon_i\le 1/50.
$$
Use $r_i=U$ at inactive letters. Then $\bigotimes_i r_i$ is the quotient diagonal of an optimal $K$-fixed primal. Here $U$ is uniform on $Q$ and active means $Le_i\ne0$.

The hidden assumption in extending B57 was that a tensor construction would have to synchronize all sectors of independent one-letter optima. Only the **confusable entries** need to match. They have positive semidefinite completions in every sector near a fully fixed optimum. A telescoping sum uses only one sector correction at a time. This differs from the [earlier recursive packing argument](../../01_spectral_and_upper_atlas/c7_new_math/cycle22/packing/cycle22_packing.md#L49), which counts actual words.

## Local edge data

Use the [fiber coordinates](FIBERS.md#exact-constraint) $(q,a)$ and write $\omega=\exp(2\pi i/7)$. The sector isometry sends $e_q$ to $7^{-1/2}\sum_a\omega^{ta}e_{q,a}$. A sector matrix $M$ therefore contributes $7^{-1}E_t(M)_{qr}$ on the unique confusable shift between neighboring letters, including equality, where
$$
E_t(M)_{qr}=\omega^{-t\nu(r-q)}M_{qr}.
$$
This notation is restricted to those ordered pairs. On the diagonal it gives $M_{qq}$. The all-ones objective sees only sector zero, with multiplier seven.

Omit the letter index. Average a physical optimum of diagonal law $p$ under conjugation by line translations. Write its sector matrices as $P_t$. They are PSD, $P_{-t}=\overline{P_t}$, and their traces sum to one. Let $Y$ be a uniform-diagonal ordinary quotient optimum from [the exact certificate](FACE.md). Mix the physical optimizer with its fully fixed lift, giving sector matrices
$$
A=(1-\epsilon)Y+\epsilon P_0,\qquad B_t=\epsilon P_t\quad(t\ne0).
$$
Write $D=\operatorname{Diag}(r)$, $a=E_0(A)$ and $b_t=E_t(B_t)$. Then on confusable entries
$$
a+\sum_{t\ne0} b_t=D,\qquad \langle J,A\rangle=\vartheta(Q).
$$
Here and below a diagonal matrix on the right is restricted to the same entries. Inactive letters use $\epsilon=0$.

**Completion.** Put $C_0=A$. For $t\ne0$, take $C_t=(1-\epsilon)I/49+\epsilon W_t$, where $W_t$ has entries $\omega^{t\nu(r-q)}(P_0)_{qr}$ on confusable pairs and zero elsewhere. It is Hermitian by antisymmetry of the shift. Its operator norm is bounded by its Frobenius norm, at most $\|P_0\|_F\le\operatorname{tr} P_0\le1$. Thus $C_t\succeq0$ because $(1-\epsilon)/49\ge\epsilon$. We have $E_t(C_t)=a$ and $C_{-t}=\overline{C_t}$. The diagonal $D$ itself gives identical data in every sector.

## Assembly

For each active $i$ and each $t\ne0$ choose a character vector $s=s(i,t)\in K^\perp$ with $s_i=t$, choosing opposite vectors for opposite signs. This is possible by scaling a row of $L$ nonzero at $i$. For one sum check take the constant vector $t$.

1. In sector vector zero put $\bigotimes_j A_j$.
2. For each $(i,t)$ add in sector vector $s(i,t)$ the PSD tensor
   $$
   \bigotimes_{j<i} C_{j,s_j}\ \otimes B_{i,t}\otimes\bigotimes_{j>i} D_j.
   $$

Embed by the sector isometries. The sum is real by conjugate pairing, PSD by addition, and separately fixed on rows and columns by $K$. Every added tensor has zero all-ones objective since $s_i\ne0$. The first tensor contributes $7^d\vartheta(Q)^d=\vartheta(C_7)^{3d}$.

On every confusable physical pair, including equal words, multiply the entry by $7^d$. The result is
$$
\bigotimes_j a_j+
\sum_i\bigotimes_{j<i}a_j\otimes(D_i-a_i)\otimes\bigotimes_{j>i}D_j
=\bigotimes_j D_j.
$$
Inactive summands vanish. Thus every required edge entry is zero, the quotient diagonal is the prescribed product and the trace is one. There is no tensor of signed differences in the PSD construction. The differences occur only after restriction to the edge data.

The [one-letter perturbations](SECTORS.md#consequences-for-one-parity-and-beyond) allow positive amplitudes for each of the six representatives. Multiplying the smallest of those amplitudes by $1/50$ works for every length and every representative. The theorem also permits heterogeneous choices of letters. No numerical optimizer is used.

## What remains

The construction permits signed entries away from the prescribed pairs. It does not produce a code or prove that biased codes attain the Lovász rate. A rank-one matrix from a uniform code is entrywise nonnegative and has exactly two possible entry values. Both are extra constraints. A proposed stronger relaxation must also explain how its constraints survive passage from a subexponential deficit to fixed-block optimality. The weighted argument in [the projection proof](SECTORS.md#a-necessary-all-length-test-for-biased-parity-codes) uses the ordinary theta tensor bound.

The calibration graphs do not supply the unique-shift quotient and the full fixed optimum used here by default. No conclusion about the pentagon, keyed products, Haemers or the W32.3 complement window is inferred from them. The extreme cases check directly. With no active letters the ordinary optimum tensors. At length one with a nontrivial check the formula recovers the mixed physical optimizer.
