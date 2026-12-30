# A Fourier uncertainty bound for the two seven-cycle tests

[The previous phase reduction](../G178.md) left open whether a code and its frequency alphabet could be dense on matched orthogonal subspaces. The [linear complement bound](../../../../ShannonC7/LinearPrimeCayley.lean) alone does not treat subsets. Apply the [polynomial matrix argument](https://www.ias.edu/sites/default/files/math/csdm/2017-2018/DvirMo2018.pdf) on the **frequency** side after restriction to a subspace. This bypasses the unaffordable physical degree in the [old slice-rank probe](../../../07_mechanism_campaigns/c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md). The final conclusion holds without any subspace hypothesis.

Write $N=7^n$, $u=1/(2\cos(\pi/7))$, $S=1+2u$, $T=7/S$. The two closed difference sets are
$$
 C=\{0,\pm1\}^n,\qquad B=\{0,\pm1,\pm2\}^n .
$$
For either set D write $E_D(p)=\sum_{x-y\in D}p_xp_y$. Use the unitary Fourier transform F. A B-separated set has a gap of $\pm3$ somewhere in each distinct pair. The one-letter B graph is the complement of the heptagon after multiplication of complementary labels by three.

## A sharp density threshold on frequency subspaces

In an affine subspace of dimension r, any B-separated set L obeys
$$
 |L|\le 2\#\{a\in\{0,\ldots,6\}^r:\sum a_i\le n\}.
$$
Indeed evaluate $\prod_i(1-(x_i-y_i)^2/9)$ in $\mathbb F_7$ on $L\times L$. The matrix is the identity. In affine parameters for x and y its total degree is at most $2n$. Reduce powers by $z^7=z$. Each monomial has degree at most n on at least one side. Group by that side's monomial to express the matrix as a sum of at most the displayed number of rank-one matrices. In particular, for $3r>n$, the density is at most $2\exp(-(3r-n)^2/(18r))$ by Hoeffding on r uniform integers from zero to six. This is exponentially small for $r=n\log_7 S+o(n)$ since $S>2>7^{1/3}$. At $n=3r$ the product of lines $(a,2a,3a)$ is entirely B-separated. Thus the threshold for subexponential density is sharp.

On the physical side the polynomial killing both gap classes uses degree $4n$ and splits at $2n>3n\log_7 T$. No physical density gap follows. For the pentagon the frequency split is at the mean for half-dimensional subspaces. The diagonal and orthogonal lines achieve the two endpoints there.

## Uniform exponential suppression

There are constants $c,\epsilon>0$ such that for all sufficiently large n, **every** set A of at most $T^n e^{\epsilon n}$ physical words and every B-separated frequency set L satisfy
$$
 \|1_L F1_A\|_{op}^2\le e^{-cn}. \tag{1}
$$
Here indicators denote coordinate projections. No separation of A is required.

The single-letter soft kernels are $K(x)=1_{x=0}+u1_{x=\pm1}$ and $J(y)=(1+2u\cos(2\pi y/7))/S$. Both are PSD with diagonal one and supports C and B in tensor powers. Their constant Fourier coefficients are $1/T$ and $1/S$. Thus $E_C\ge T^{-n}$ and $E_B\ge S^{-n}$ on probabilities, so $|L|\le S^n$.

If (1) fails choose unbounded n with $|A|\le T^ne^{o(n)}$ and squared norm $\eta=e^{-o(n)}$ by taking both constants to zero. The squared Frobenius norm $|A||L|/N$ forces $|L|=S^n e^{-o(n)}$. With $R=1_L F1_A$ we have
$$
 \eta^2\le\operatorname{tr}((R^*R)^2)
 =N^{-2}\sum_d r_{A-A}(d)\left|\sum_{y\in L}\omega^{d\cdot y}\right|^2
 \le N^{-2}\sqrt{|A|^3 N E_+(L)} .
$$
Here r counts ordered representations and $E_+$ counts additive quadruples. Use Cauchy–Schwarz and character orthogonality. Thus $E_+(L)\ge\eta^4(N/|A|)^3\ge |L|^3e^{-o(n)}$. By [polynomial Balog–Szemerédi–Gowers](https://people.maths.ox.ac.uk/greenbj/papers/addcomb2009-4.pdf) some subset of size $|L|e^{-o(n)}$ has doubling $e^{o(n)}$. By [Gowers, Green, Manners and Tao](https://arxiv.org/abs/2404.02244) this subset is covered by $e^{o(n)}$ cosets of a subspace no larger than the subset. Some coset therefore contains $S^ne^{-o(n)}$ members of L at density $e^{-o(n)}$. Its dimension contradicts the preceding threshold.

In particular the no-cancellation construction of G178 fails even with removal. This conclusion holds also for a union of $e^{o(n)}$ B-separated spectra, by partitioning and summing squared norms.

## Hard collision inequality for every mixed state

For any PSD matrix $\rho$ of trace one let $P=\operatorname{diag}\rho$ and $Q=\operatorname{diag}(F\rho F^*)$. For some absolute $b>0$,
$$
 \boxed{7^n E_C(P) E_B(Q)\ge e^{bn}.} \tag{2}
$$
This includes an arbitrary complex wave with probability given by its squared modulus in either basis. It requires that the two laws arise from the **same** matrix.

Suppose to the contrary that the left side is $e^{o(n)}$ on unbounded lengths. Then both energies approach their respective lower bounds up to $e^{o(n)}$. For either law p write R for T or S, D for C or B, W for K or J and $v<1$ for its maximum off-diagonal value. For fixed $a>0$ let m be the mass of atoms smaller than $R^{-n}e^{-an}$. Apply the PSD constant term on that restriction and split at Hamming distance dn as in [G178](../G178.md):
$$
 m^2\le m e^{-an}\sum_{j\le dn}\binom nj 6^j+v^{dn}R^n E_D(p).
$$
Take d positive sufficiently small. This makes m exponentially small for every **fixed** a.

For P use the fixed $a=\epsilon$ of (1). The remaining set A has at most $T^ne^{\epsilon n}$ words, with no separation required. For every B-separated L,
$$
 \sqrt{Q(L)}=\|1_L F\sqrt\rho\|_{\rm HS}
 \le e^{-cn/2}+\sqrt{P(A^c)}.
$$
Insert $1_A+1_{A^c}$ before the square root and use the operator bound on the first term. Thus all such masses are exponentially small with one fixed exponent.

Only for Q let a tend to zero slowly so the retained mass is at least half. Renormalizing there costs at most four in energy. Merging confusable atoms gives a B-separated subset of the retained atoms of size at least $1/(4E_B(Q))$. In the original Q it carries at least $e^{-an}/(4S^n E_B(Q))=e^{-o(n)}$, a contradiction. This asymmetric use of the two cutoffs is essential. A subexponential amount of mass on both sides would not suffice. Tensoring any fixed instance removes the sufficiently-large-length qualifier in (2).

For any wave supported on a physical code the same projection bound holds with no discarded P mass. Thus $S^n E_B(Q)$ alone has a uniform exponential penalty there, regardless of code size or phases, by the same Q argument. Its soft energy is exactly $S^{-n}$ since the Fourier transform of Q vanishes on $C\setminus\{0\}$ by the physical support. In particular the gap is genuinely in the hard tail. The pentagon diagonal wave is uniform on a line and its transform is uniform on the orthogonal line, giving product exactly $5^{-n}$ on even powers. The argument makes no graph-universal claim about W32.3 or Haemers.

## How much interference is necessary?

Let $a=Ff$ for a unit wave f and let A satisfy the size bound of (1). Then
$$
 \sum_{x\in A}|f_x|^2\le e^{-cn}
 \sum_{\xi-\zeta\in B}|a_\xi||a_\zeta|. \tag{3}
$$
Use the [clock extraction](../G153.md) on nonzero coefficients, with independent exponential clocks of rates $|a_\xi|$. Keep local minima under B. Their set L is B-separated, with inclusion probability $p_\xi=|a_\xi|/\sum_{\zeta-\xi\in B}|a_\zeta|$. On L use coefficients $a_\xi/p_\xi$ and zero elsewhere. Their mean vector is a and their expected squared norm is exactly the right-hand sum. Apply (1) by adjunction to each realization and use convexity of squared norm.

Consequently for an exact soft minimizer $P=|f|^2$ giving $e^{-o(n)}$ mass to any such A, exponential absolute mass must cancel. For every nonzero $d\in B$, $\sum_\xi a_{\xi+d}\overline{a_\xi}=0$ by Fourier inversion and exact soft minimality. Yet (3) requires the sum of absolute summands over all these d to be at least $e^{cn-o(n)}-1$. Each d contributes at most one by Cauchy–Schwarz. Even removing all changes on at most $\delta n$ positions for sufficiently small fixed positive $\delta$ leaves exponential mass by binomial counting.

For arbitrary near-minimizers only (3) is automatic. An exponentially small kernel coefficient at some active differences can hide large uncancelled correlations. Neither (2) nor (3) excludes a large physical code with an expensive frequency law. In particular the unrestricted sparse-spectrum question at the end of G178 survives.

## What cancellation changes on a matched subspace

There is a sharp replacement for the impossible spectral set in G178 if we insist on $E_K(P)=T^{-n}$ before removal, i.e. all nonconstant B coefficients vanish, but allow arbitrary complex cancellation. Keep $|\operatorname{supp} Ff|\le S^n e^{o(n)}$. A successful sequence with removal exists **if and only if** for subspaces H of size $T^n e^{o(n)}$
$$
 \alpha(C[H])/|H|=e^{-o(n)},\qquad
 \vartheta(B[H^\perp])/|H^\perp|=e^{-o(n)}. \tag{4}
$$
Here restriction denotes the induced simple graph, deleting loops. The distinction between theta and independence on the second side is necessary in this derivation.

In fact for $W=H^\perp$ the maximum of $P(H)$ over all laws P with the stated Fourier zeros is exactly $\vartheta(B[W])/|W|$. To see this, average a trace-one theta primal matrix over translations of W. It becomes $g(x-y)/|W|$ with $g(0)=1$ and zeros on the nonzero forbidden differences inside W. PSD says g is the characteristic function of a probability law on the characters of W by finite Fourier diagonalization. These are the cosets modulo H. The theta objective is $\sum_W g$, or $|W|$ times the probability of the trivial character. Conversely project any admissible P to these cosets to get such a matrix. To lift any such matrix take that coset distribution and spread each mass uniformly in its coset. This kills all remaining required frequencies outside W. Translations allow the same maximum on any coset.

For necessity [G178](../G178.md#allowing-arbitrary-cancellation-on-a-sparse-spectrum) extracts a coset containing a physical code of size $T^n e^{-o(n)}$ and carrying $e^{-o(n)}$ mass. Apply the preceding maximum. For sufficiency take the uniform-within-cosets lift and let $f=\sqrt P$. It has spectrum in W, and each point on H has probability $e^{-o(n)}/|H|$. Apply the removal criterion. Thus a solution of this particular form demands an exponential separation between theta and independence on the induced frequency graph, even under its own strong powers since the polynomial bound applies also on $W^k$. No such separation has been constructed here. Dropping exact Fourier zeros removes the second condition in (4).
