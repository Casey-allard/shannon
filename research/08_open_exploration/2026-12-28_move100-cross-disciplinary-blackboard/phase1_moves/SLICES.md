# What the fourth coordinate reveals

[Interactive cube](../checks/slices.html) · [Exact example](../checks/slices.py) · [Network test](FOURTH.md)

Casey asked whether to view the eigenvalues as a cube and whether we were losing something in three dimensions. B113 imposed cyclic symmetry on the coefficients. We now retain interactions among four scalar coordinates, including in [a triangle without that symmetry](FOURTH.md).

## The cube

For $n$ uses, frequencies are $k\in\mathbb F_7^n$. The eigenvalues of the strong power adjacency matrix are
$$\prod_i(1+2\cos(2\pi k_i/7))-1.$$
Add the identity before taking the tensor power and remove it afterward. For the Lovász kernel $K=I+uA_{C_7}$, $u=1/(2\cos(\pi/7))$, the eigenvalues of its tensor power are
$$\lambda(k)=\prod_i (1+2u\cos(2\pi k_i/7)).$$
They are positive exactly on $S^n$, $S=\{0,\pm1,\pm2\}$. The three-dimensional array has 343 entries, 125 active. Four dimensions have 2401 entries, 625 active.

The channel determines these numbers. A word set $C$ supplies the power $P_C(k)=|\sum_{x\in C}\omega^{k\cdot x}|^2$ for $\omega=\exp(2\pi i/7)$. The weighted collision sum is
$$\mathcal E(C)=\sum_{x,y\in C}(K^{\otimes n})_{xy}=7^{-n}\sum_k\lambda(k)P_C(k).$$
It equals $|C|$ exactly for an independent set, since a distinct conflicting pair contributes positively and every separated pair contributes zero.

## Nine words are necessary and sufficient to hide a collision

Split $\{0,2\}^4$ into odd and even numbers of twos, then add $6666$ to each side. Call the results A and B. Every deletion of one coordinate yields the same multiset on both sides. In A all words separate. B has exactly one conflict, $0000$ against $6666$. The energy gap is $2u^4$. Their amplitude difference up to sign is $\prod_i(1-\omega^{2k_i})$. The checker verifies that their **powers** differ at all 1296 frequencies with no zero coordinate, including all 256 such active frequencies. It counts pairs in each residue, since equal coefficient sums make equality at $\omega$ equivalent to coefficient equality by the seventh cyclotomic polynomial.

For every $n\ge2$ the analogous construction has size $2^{n-1}+1$ and this is minimal for opposite independence verdicts with identical one-coordinate deletions. Subtract the two indicators. All axis line sums are zero. A nonzero such array has at least $2^n$ nonzero entries. Indeed it has at least two nonzero parallel slices in the last coordinate and each has the same zero-line property in dimension $n-1$. Start with two nonzeros in dimension one. At equality there are exactly two slices and they are negatives by the last line sums. Induction makes the support a binary box with alternating signs. Hence if the sets have size at most $2^{n-1}$ and differ, they are complementary parity classes of that box. Swapping the two symbols in one coordinate within the box gives a distance-preserving bijection of the classes. Their independence verdicts coincide.

Products of $m$ copies of A and B agree in every three-position projection. A permits all $9^m$ messages. B permits exactly $8^m$ because the one-block conflict graph consists of one edge and seven isolated vertices. Its eight cliques multiply and one point per clique attains the bound. This illustrates a limitation of projections, with rates far from the main target.

## Exactly how many tilted views recover the energy?

For $n\ge2$, take fixed linear surjections to $\mathbb F_7^{n-1}$ and keep the projected histograms, including multiplicity. **Eight views suffice and are necessary** to determine $\mathcal E$ on arbitrary word sets. Given all ordinary coordinate deletions, **six additional views** are necessary and sufficient.

Each histogram gives Fourier amplitudes on its row hyperplane by composition of characters. Eight hyperplanes cover all frequencies using $k_1=0$ and $k_2=j k_1$ for each $j\in\mathbb F_7$. The latter correspond to recording $x_1+jx_2$ and the other $n-2$ coordinates. With ordinary deletions only $j\ne0$ are needed. Count each frequency once in the energy sum.

Conversely, suppose the views miss some active frequency $k$. It is nonzero when at least one view is supplied. Every set
$$C_j=\{x:k\cdot x\in\{0,j\}\},\qquad j\ne0,$$
has the same projected histograms, since $k$ is nonzero on the kernel of each view. Its spectrum is supported on the line through $k$, with power $7^{2n-2}|1+\omega^{cj}|^2$ at $ck$. If all these energies were equal, the Fourier transform of the even function $c\mapsto\lambda(ck)$ would be constant away from zero. Inversion would make $\lambda(ck)$ constant for $c\ne0$. This is impossible since it is positive at $c=1$ and vanishes when a nonzero component is scaled to 3.

Finally no seven hyperplanes cover $S^n$. Otherwise the product of their defining forms is a nonzero homogeneous polynomial of degree seven vanishing on that grid. Repeat forms if needed. Divide over $\mathbb F_7$ by $g_i=x_i^5-5x_i^3+4x_i$. The remainder is zero by interpolation in each variable. Each reduction preserves degree parity and lowers total degree outside the eliminated term. Thus the product equals $\sum_i g_i(B_i+c_i)$ with $B_i$ homogeneous quadratic and $c_i$ constant. Degree one forces $c_i=0$. Degree five forces $\sum_i x_i^3 B_i=0$. Distinct summands cannot share a monomial of degree five, so every $B_i$ vanishes, a contradiction. For $(S\setminus\{0\})^n$ use five forms and $x_i^4-5x_i^2+4$ instead. The multipliers are linear and degree three forces each to vanish in the same way.

The lower bound concerns recovery of the full energy from a fixed family, including arbitrary postprocessing. It does not show that eight are necessary merely to decide independence. Tilted views preserve the information for the test but their size still grows exponentially. The capacity question still concerns all powers.
