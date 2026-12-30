# What comes for free from the spherical measurements?

The [earlier sphere attack](../../../07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md)
lost the order of distances. Drop its requirement that a single
angle tell us which pairs conflict. Use the full signed moments
of the **whole codebook** and the actual forbidden shifts.

## Recovery theorem

For n at least four put the word x on the unit sphere in complex
n-space with coordinates $z_j=r_j\omega^{x_j}$, $\omega=e^{2\pi i/7}$,
positive radii with sum of squares one. At generic fixed radii the
sums over a separated code of all spherical harmonics of the
**single degree $2n-1$** determine the code uniquely. In particular
degree seven on $S^7$ determines every lower moment for four uses.
The same holds with nonnegative rational message weights on separated supports.

Here is the radius qualification. For each signed exponent vector m
of odd absolute sum s at most $2n-1$, form the product P of powers
of z for positive exponents and conjugates for negative ones. It is
harmonic. To lift it by 2k degrees multiply by
$\sum_{j=0}^k c_j |z_1|^{2j}|z_2|^{2(k-j)}$. Set $c_0=1$ and
$$
 c_{j+1}(j+1)(j+1+|m_1|)=-c_j(k-j)(k-j+|m_2|).
$$
The complex Laplacian cancels term by term. Avoid the finitely many
zeros of these nonzero polynomials in the squared radius ratio
(for example choose ratio $\pi$). If all odd degrees up through the
cutoff are measured, equal radii work directly without lifting.

**For four uses even equal radii work at degree seven alone.**
Choose the pair of axes in the recurrence separately for each m.
At s five take unequal magnitudes, so the linear factor survives.
At s three there are two equal magnitudes zero or two equal
magnitudes one. The coefficient sums for k two are respectively
$-2$ and $-1$. At s one choose magnitudes one and zero. The
coefficients are $1,-9/2,3,-1/4$ with sum $-3/4$. At s seven
no lift is needed.

Thus a difference f of two candidates has zero Fourier coefficient
at every such m modulo seven. Rationality propagates each zero to
every nonzero scalar multiple by conjugating the seventh root of
unity. For a frequency with absolute centered residues of counts
$(a,b,c)$ at magnitudes 1,2,3, multiplication by two cycles these
counts. Its cheapest odd degree is $s=a+2b+3c$ if odd. If even,
add 1, 3, 5 or 7 according as the largest magnitude is 3, 2, 1
or 0, by flipping a representative across seven.

For four coordinates the [exact enumeration](../checks/harmonic_recovery.py)
leaves 336 frequencies, all permutations and signs of $(i,i,j,j)$
with $1\le i,j\le3$. For $n\ge5$ write $w=a+b+c$.

* With all counts positive and unequal choose a rotation with $a>c$.
  Then $s=2w-a+c\le2n-1$, and rounding up to odd still fits.
  Equal counts can escape only at full support.
* With two positive counts rotate to $(a,b,0)$. If $b>a$ use
  $(b,0,a)$ instead, as above. Otherwise $s=2w-a$ and the even
  case costs three more. Only even a below four needs checking,
  hence $a=2,b\le2$, giving degree at most nine.
* With one positive count use magnitude one, costing at most
  $w+5$ for even w and w for odd w. This fits also at n five.
  The constant costs seven.

Now average translations by all sign vectors in $\{-1,1\}^n$
to get A. Its eigenvalue is the product of the n cosines
$\cos(2\pi m_j/7)$. On every surviving frequency it is strictly
positive since $b+c$ is even. But $\langle f,Af\rangle\le0$
for the difference of two nonnegative packings. Both self terms
vanish by separation and the cross terms enter negatively.
Thus f vanishes.

## Limits and controls

This is genuine use of packing. Two distinct level sets of
$x_1+x_2+x_3+x_4$ modulo seven have identical degree-seven sums
since their difference lives on the missing diagonal. Neither is
separated. Even separated codes can agree on all separate block
marginals, as seen by pairing two distinct separated blocks in the
same versus opposite order. The extension uses joint measurements.

This sign argument needs the heptagon residue calculation. In C5
the negative cosine is at magnitude two only, so paired
multiplicities still suffice but equal counts of one each fail
the sign test. No product structure of the code was used, including
for keyed codes. No cyclic alias argument is assumed for W32.3 or
Haemers graphs. The theorem gives uniqueness with exact aggregate
measurements, no noisy inversion guarantee or extra channel symbol.
Indeed the observed frequencies already include all $3^n$ vectors
from zero and signed ones for n at least six (even weight costs
at most n+5), and the full data are expensive. The zero-error
receiver gets a single possible output of one word. An observation
shared by two words gives identical functions of that observation.
