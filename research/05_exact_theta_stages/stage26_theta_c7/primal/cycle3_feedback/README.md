# A four-line integer improvement for a finite mixed cycle product

Let $H=C_5^{\boxtimes2}\boxtimes C_7^{\boxtimes2}$. Its Lovász number is $5\vartheta(C_7)^2\approx55.0346$. The archived 51-word packing and the following upper certificate give

$$51\le \alpha(H)\le 54.$$

This rules out a regular eleven-way, two-output-coordinate transition construction with a five-cycle ambiguity graph. The asymptotic upper bound for $C_7$ remains $\vartheta(C_7)$. The archived catalyst with Perron rate $3.207571$ has 47 transitions; a separate archived relation realizes the 51-word packing. [Stage 18 theorem and witnesses](../../../../02_discovery_stages/stage18/round4/trellis_r4b.md) · [51 physical triples](../../../../02_discovery_stages/stage18/strikes/r4b_k2_VT_C5.json)

## Fourier certificate

On $\mathbb Z_q$ use the circulant matrix $F_q$ with diagonal 1, entries $c_q$ at the two neighbors, and zeros elsewhere. Take rational values
$c_5=618033/10^6$ and $c_7=554958/10^6$. Write $m_q=(1+2c_q)/q$. Both matrices are positive definite. For odd $q$ the cycle adjacency matrix and the path on $q-1$ vertices have the same smallest eigenvalue $-2\cos(\pi/q)$; the checker verifies positivity of each shifted path by the integer recurrence for its leading principal minors.

The tensor $K=F_5^{\otimes2}\otimes F_7^{\otimes2}$ is positive definite, has diagonal 1, and vanishes between distinct members of an independent set. If a hypothetical independent set has 55 elements, its indicator $z$ has $z^TKz=55$. Any larger independent set contains one of size 55. The constant Fourier component alone contributes $55^2m_5^2m_7^2$.

We first bound projections. In $C_5^{\boxtimes2}\boxtimes C_7$, retaining only the constant Fourier component gives $N\ge N^2m_5^2m_7$, whence $N\le16$. For either physical heptagon coordinate $x$ or $y$, fixing it to two consecutive values and projecting away that coordinate preserves independence and injectivity, since those two values form a clique. Hence the coordinate histogram $n$ obeys $n_i+n_{i+1}\le16$. For either diagonal $x+y$ or $x-y$, the physical words in any one level induce a heptagon on the two physical coordinates. The 55-word set therefore obeys $n_i\le16$ in each of the two diagonal histograms. All four histograms are nonnegative integer vectors of length seven summing to 55.

We retain four **disjoint** sets of nonconstant characters, all with the two pentagon frequencies zero. In the $(x,y)$ frequencies they are $(k,0),(0,k),(k,k),(k,-k)$ with $1\le k\le6$. For any corresponding histogram $n$, put $v=n-(55/7)\mathbf{1}$. An axis contributes exactly $m_5^2 m_7\,v^TF_7v$. A diagonal contributes exactly $(m_5^2/7)\,v^TF_7^2v$. Indeed, the heptagon eigenvalues in the two slots are $\lambda_k\lambda_0$ or $\lambda_k\lambda_{\pm k}=\lambda_k^2$, respectively, and Parseval removes the zero frequency. All discarded terms are nonnegative.

Let $D=10^6$, $U=7v$ and $B=DF_7$. Enumerating the integer histograms gives the following minima.

| Line | Constraints in addition to $0\le n_i\le16$, $\sum n_i=55$ | Exact minimum | Attaining $n$ |
|---|---|---:|---|
| Axis | $n_i+n_{i+1}\le16$ | $U^T B U=12,687,052$ | $(7,8,8,7,9,7,9)$ |
| Diagonal | None | $U^T B^2 U=3,282,322,082,928$ | $(5,10,7,7,10,5,11)$ |

The author checker visits 1,108,173 diagonal vectors and seven axis vectors after choosing a minimum entry in the first position and reflecting its two neighbors into order. Ties can cause harmless repetition. The independent referee enumerated all 12,320,868 labeled diagonal vectors and all 28 labeled axis vectors, confirming both minima. The constant term, two axis minima and two diagonal minima together give

$$
z^T K z\;\ge\;
55+\frac{29453845169577534277}{78125000000000000000000}
\;>\;55.
$$

This proves the upper bound for the finite graph. The independent referee reduced the diagonal test to 483 vectors using a near-kernel tridiagonal integer transform. The referee also obtained $\alpha(J\boxtimes C_7^{\boxtimes2})\le54$ for **any finite graph $J$ with $\vartheta(J)\le5$**. A Lovász handle supplies a positive semidefinite nonedge-orthogonal matrix dominating the constant matrix $\mathbf 1\mathbf 1^T/5$ with diagonal at most one. Replacing the two pentagons by this factor increases the coefficient of each retained physical Fourier contribution from $m_5^2$ to $1/5$. [Independent short certificate and extension](../../synth/mixed54/README.md)

## The finite-state construction it excludes

A stationary encoder starts in one state, emits a physical letter $y\in C_7^{\boxtimes2}$ allowed in state $i$, and moves to state $j=f(i,y)$. Assume the next state for each allowed pair is deterministic and that distinct confusable histories of the same length always have different final states. Restrict to reachable states. Join two distinct states in $T$ if some two such confusable histories end there. Different edges of $T$ may have witnesses of different lengths. The extension of any given pair uses the same time-homogeneous transition rule. A phase can be included in the state.

The transition triples $(i,y,j)$ are an independent set in $T\boxtimes C_7^{\boxtimes2}\boxtimes\overline T$. If their sources are equal, take a common history; distinct transitions emit distinct letters by determinism. If their sources are adjacent, choose a witnessing pair of histories. Confusable next letters then force distinct adjacent target states, in both cases. This extracts an explicit catalyst from the reachable history pairs. Applied with catalyst $\overline T$, archival Theorem 4B.1 bounds the transition-matrix spectral radius by 10 whenever $T$ is perfect. In particular, any system with at most four states satisfies this perfect-graph barrier. [Stage 18 Theorem 4B.1](../../../../02_discovery_stages/stage18/round4/trellis_r4b.md)

For $T=C_5$, its complement is isomorphic to $C_5$; the four-line theorem allows at most 54 physical transition triples. Regular outdegree eleven would require 55. An irregular matrix can have a Perron eigenvalue exceeding its mean row sum, so its rate requires a different argument. [Direct irregular-construction tests](IRREGULAR.md)

For the special rule $j=f(y)$, independent of the previous state, there is a tighter bound. In each physical $2\times2$ square $Q$ the set $J$ of output targets has at most four members. The transitions on $Q$ project injectively onto an independent set in $T\boxtimes\overline T[J]$. The second graph has at most four vertices and is perfect, hence has a clique partition with $\alpha(\overline T[J])=\omega(T[J])$ parts. Each part carries at most $\alpha(T)$ source incidences. Summing over all 49 squares, and using that each physical letter belongs to four squares, gives
$$4|E|\le49\alpha(T)\min\{4,\omega(T)\}.$$
For $T=C_5$ this gives at most **49** transitions. The same inequality excludes regular outdegree eleven for the odd holes $C_7,C_9$ and all odd antiholes $\overline{C_q}$ with $q\ge5$. For example at $q=9$ the bound is 98 and uniform eleven would require 99. For all larger odd antiholes the bound stays 98.

## Scope under strong powers

Marginal rounding alone need not recur in every block. Given any code in $H^{\boxtimes r}$, make 49 translates, shifting both heptagon coordinates in every data block by the same $a\in\mathbb F_7^2$. In one additional $H$ block encode the translation using 49 independent guard words, available from the $5\times10$ product code. Distinct guard words separate the copies. This produces a code with 49 times the original cardinality and uniform heptagon-pair marginal at every data block, so the four one-block nonconstant contributions vanish on all those blocks. This construction preserves limiting rate. A tensor upper bound would require constraints on conditional fibers or higher-order Fourier coefficients. [Multi-block dilution and conditional test](MARGINAL_DILUTION.md)

## Reproduction

From the repository root, run the following commands. The verifier uses C++17 and 128-bit integer support in GCC or Clang.

```sh
mkdir -p scratch/cycle3/feedback
g++ -O2 -std=c++17 research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_feedback/four_lines.cpp -o scratch/cycle3/feedback/four_lines
scratch/cycle3/feedback/four_lines
```
