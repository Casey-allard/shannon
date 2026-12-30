# What small harmonic errors can hide

[Matrix tests](MATRIX_FACE.md) and [Stage 33 capture](../G153.md) require different kinds of positivity. Unlike the hidden phases in [Latent](LATENT.md), here the issue is whether an exact law can put even subexponential mass on the same support. The shortcut of assuming that pointwise approximate equations suffice fails exponentially.

Put $w=1+2u$, $K=P/w$ in Matrix notation. Its seven eigenvalues $\lambda_t=(1+2u\cos(2\pi t/7))/w$ are positive on $B$ and zero at $\pm3$. Let $Z_s=\sum_t\lambda_t^s$, so $Z_1=T$ and $Z_s<T$ for $s>1$. Flatness on $j$ letters means $7^jK^{\otimes j}p=\mathbf1$, equivalently $p\in\mathcal F_j$. Every atom is then at most $T^{-j}$ by the diagonal.

## A strict hierarchy

Fix $1\le k<d$ and $Z_{d/k}<7^\delta<T$. For growing $m$ choose an outer subspace $L\le\mathbb F_7^m$ of codimension $h=\lceil\delta m\rceil$ satisfying
$$
 \sum_{0\ne t\in L}\prod_{i=1}^m\lambda_{t_i}^{d/k}
 \le 7^{-h}(Z_{d/k}^m-1)=e^{-\Omega(m)}.
$$
Indeed a given nonzero vector belongs to a uniformly random such subspace with probability $(7^{m-h}-1)/(7^m-1)\le7^{-h}$. Let $H$ be the set of words of length $dm$ whose consecutive length-$d$ block sums form a vector in $L^\perp$. Its uniform law has Fourier transform equal to the indicator of the vectors obtained by repeating each coordinate of $t\in L$ exactly $d$ times.

Take any map $F$ consisting of $j$ disjoint nonempty signed sums with respective sizes $s_i\le k$. Unused sites are allowed. The transformed law has Fourier coefficient one at $a$ if $F^\top a$ is such a repeated vector and zero otherwise. The transpose is injective. For each contributing frequency, evenness and $0\le\lambda\le1$ give
$$
 \prod_{i=1}^j\lambda_{a_i}
 \le \prod_{i=1}^j\lambda_{a_i}^{s_i/k}
 = \prod_{b=1}^m \lambda_{t_b}^{d/k}.
$$
Thus every normalized row after smoothing differs from one by at most $e^{-\Omega(m)}$, by Fourier inversion. This holds simultaneously for all the maps, including the identity.

For any **exact** face law $p$, pushing forward by the length-$d$ sums gives another exact face law. The transpose pulls nonzero frequencies in $B^m$ back to nonzero frequencies in $B^{dm}$ where the transform vanishes. Hence
$$
 p(H)\le 7^h T^{-m}=e^{-\Omega(m)}.
$$
The length-$d$ sums themselves expose the failure for the uniform law on $H$. Their output has at most $7^h$ values, so the maximum normalized row is at least $T^m/7^h$. Choosing $d=k+1$ separates every two consecutive fixed levels. The exponents need not be uniform as $k$ grows.

## Actual packing check

For even $m$, take $d=2,k=1,h=m/2$. Here $Z_2=7(1+2u^2)/w^2=2.54095\ldots<\sqrt7<T$. Each fiber of the pair sums has graph precisely $C_7^{\boxtimes m}$, since the second letters change by the negatives of the changes of the first. Every separated subset therefore has size at most
$$
 7^{m/2}A_m\le (\sqrt7\,T)^m < 2.963^{2m}.
$$
This packing claim uses only the pair case. The result refutes completion from approximate laws on arbitrary supports. It leaves completion on separated true-rate codes open. Exact pentagon codes, including keyed ones, push forward exactly. No complement or Haemers bound is involved.
