# p1b-w1 — selected primary-source excerpts (verbatim)
Captured read-only from `wick:/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/`.Repository git HEAD: `3344da59991ed94f9ba711217b29c1d760badfa6` (2026-11-24 16:18:47 -0800, Merge pull request #6 from openai/codex/update-11-24).
Line numbers are 1-based in the named `.tex`/`README.md` file. Full manifest and all phrase hits are in `../sources_snapshot.json`.
## A. Provenance (README statements)
**vp_readme_edition_subsumption** — `VP-and-VNP-are-different-November-23-2026/README.md:3-14`
```latex
OpenAI · November 23, 2026 edition

The November 24 preprints in family 379, *Euclidean tensor geometry and its applications to complexity and combinatorics*, subsume the results of this preprint.
[Paths, trees and grids separate Valiant’s hierarchy](../Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026/paper.pdf) proves the separation as part of the full arithmetic hierarchy over every field.
[Circuit lower bounds for Hamiltonian cycle and the permanent](../Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/paper.pdf) strengthens the quantitative lower bounds for both polynomials, with the same characteristic restriction for the permanent.

Theorem 1.1 gives a border arithmetic circuit size lower bound of
$\exp(\Omega((\log n)^{5/4}))$ for an explicit VNP family over every field.
Corollary 1.2 transfers the bound to the directed Hamiltonian cycle polynomial
over every field and to the permanent outside characteristic two.
The [Lean proof of the exact VP–VNP separation](../../lean/OAI/Computability/VPVNP/ClassSeparation.lean)
is also available in this repository.
```
**euclid_readme_edition** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/README.md:3-7`
```latex
OpenAI · November 24, 2026 edition

Over every field, Theorem 1.1 assigns costs to tensors whose indices are placed in a real Hilbert space. A bit shared between two sites costs their Euclidean distance. For any finite set of sites, the cost of sharing one bit among them is the mean width of their convex hull, normalized to give a segment its length. For three sites this is half the perimeter of their triangle.

This geometry lets the companion papers compare a tensor with the networks that produce it. Two applications are the [matrix multiplication lower bound](../The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf) and the [fixed-petal sunflower bound](../An-exponential-bound-for-sunflowers-November-24-2026/paper.pdf).
```
**mmm_readme_edition** — `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/README.md:3-4`
```latex
OpenAI · November 24, 2026 edition

```
**circuit_readme_edition** — `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/README.md:3-7`
```latex
OpenAI · November 24, 2026 edition

Arithmetic circuits computing the directed Hamiltonian cycle polynomial of order $N$ over any field require at least $\exp\!\big(c(\log N)^2/(\log\log N)^2\big)$ gates at every sufficiently large $N$. The constant $c>0$ is absolute, and the threshold depends only on the characteristic. The same bound holds for the permanent in every characteristic other than two. Theorem 1.1 allows circuits to approximate the coefficients of the degree-$N$ component.

The [companion paper on Valiant’s hierarchy](../Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026/paper.pdf) gives an explicit grid witness for $\mathsf{VP}\ne\mathsf{VNP}$.
```
**sunflower_readme_edition** — `An-exponential-bound-for-sunflowers-November-24-2026/README.md:3-4`
```latex
OpenAI · November 24, 2026 edition

```
## B. The verified primary hinge / case splits / contradiction flows
### B1. VP/VNP Nov 23: the strict-shortening hinge
**vp_abstract** — `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:28-33`
```latex
\maketitle
\begin{abstract}
We prove that VP differs from VNP over every field. The lower bound holds for
border circuits and is superpolynomial, of the form $\exp(\Omega((\log n)^{5/4}))$. In particular
it applies to the permanent outside characteristic two. The proof trades two kinds of
hardness against one another: the rigidity of tensor networks priced in Euclidean space,
```
**vp_hinge_setup** — `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:185-195`
```latex
Thus the proof is not just a rigidity argument and not just an algorithmic lower bound
(for a different use of algorithms and diagonalization in lower bounds see \cite{Williams13}): if geometry
fails to prove hardness directly, its failure powers a hierarchy theorem. We organize the
proof around that hinge. After making shortening precise and giving the direct bound,
we state and reduce the contrasting \emph{stretch theorem} (\S\ref{sec:stretch})---stretch because a single fixed
saving will boost the lower bound to stretched exponential. Its reductions go to a boundary
lemma (\S\ref{sec:slicing}) and a replay lemma; the rest of the core argument constructs the replay. One
can also proceed directly to that construction (using the one-dimensional, exact version of
the boundary lemma for motivation), returning to \S\ref{sec:slicing} at the end.

\section{The hinge}\label{sec:hinge}
```
**vp_strict_shortening** — `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:197-211`
```latex
A bit tensor network has arbitrary local tables. Joining ports sums over a shared bit; multiply
all local entries and sum over assignments (external ports left as arguments). A width-$b$
cable joins $b$ pairs of ports. Place nodes in a metric space: charge width times distance for
each cable, including any run up to an external terminal. Thus local reblocking or other
computation at the same point costs nothing.

\begin{definition}\label{thm:shortening}
In dimension $D\ge 2$, let $C_{D,m}$ consist of width-$m$ cables on the $D$ coordinate
diameters of the Euclidean unit ball ($m\ge 1$). That is, the tensor at the $2D$ terminals testing
equality across all diameters. A strict shortening is a finite sum identity for this tensor over
a field, using $A$ networks in the ball each of cost $\le w$ where
\[
  w + 2D\log_2 A < 2Dm.
\]
\end{definition}
```
**vp_no_strict_shortening_case** — `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:231-238`
```latex
\subsection{If wire cannot be saved}

Suppose no strict shortening works (any $D,m$) over an algebraically closed field. Take a
bounded-degree expander on $d\asymp a\sqrt{\log n}$ vertices, so every balanced cut (sides of size at
least $d/3$) has at least $\gamma d$ edges across it. Here $\gamma >0$ is absolute, $a>0$ a small constant to
choose (for expanders see \cite{HLW}). Use bundles of $m=\lfloor c\log n\rfloor$ bits ($c>0$ sufficiently small) on
each edge, and a variable for each vertex and setting of its incident bits. The polynomial $g$ is
the partition function: multiply one variable per vertex and sum over consistent assignments.
```
**vp_stretch_theorem** — `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:278-288`
```latex
\section{Stretch theorem and reduction}\label{sec:stretch}

Here is what we have left to prove.

\begin{theorem}[stretch]\label{thm:stretch}
If a strict shortening exists in the characteristic over consideration
(which may be zero), then the border cost in Theorem~\ref{thm:separation} exceeds $2^{n^\sigma}$,
some $\sigma >0$, for all
sufficiently large $n$.
\end{theorem}

```
### B2. Euclidean geometry Nov 24: spectral flats, mean width, proof by contradiction
**euclid_proof_strategy_two_questions** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:166-177`
```latex
\subsection{Proof strategy}

There are two questions. If a spectral space contains a Euclidean
flat, which tensor prices does its geometry force? And why must there
be such flats in arbitrarily large dimensions? A \emph{spectral flat}
of dimension \(d\) is a copy of \(\mathbb R^d\) with compatible
spectral prices whose binary wires cost their Euclidean lengths. The
existence statement that drives the proof is the following.
\begin{theorem}[Existence of spectral flats]\label{thm:flats}
Over every field there is a spectral flat of every positive finite
dimension.
\end{theorem}
```
**euclid_assume_largest_flat** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:204-211`
```latex
\paragraph{Assume there is a largest flat.}
The proof of Theorem~\ref{thm:flats} occupies Parts~II and~III. Field
transfer reduces its failure to a finite field with a largest flat
dimension \(k\ge1\). A configuration approaching the corners of a
Euclidean \((k+1)\)-cube could be filled in, rescaled, and passed to a
limit to give a larger flat. The bound on dimension thus excludes
those corners uniformly. The rest of the argument uses this geometric
obstruction twice (Figure~\ref{fig:map}).
```
**euclid_proof_map_caption_script** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:221-249`
```latex
\node[both] (cube) {A largest flat dimension excludes a larger cube\\
                     (Section~\ref{sec:prices})};
\node[leftbox] (port) at (-2.85,-1.65) {Bounded-degree port graphs\\
                     (Section~\ref{sec:ports})};
\node[rightbox] (probe) at (2.85,-1.65) {Local tests guide wire routing\\
                     (Section~\ref{sec:protocol})};
\node[leftbox] (comp) at (-2.85,-3.35) {Compress exact networks using tagged permutations\\
                     (Sections~\ref{sec:motifs}--\ref{sec:exact})};
\node[rightbox] (tag) at (2.85,-3.35) {Approximate the tagged gates\\with borrowed wires\\
                     (Section~\ref{sec:width})};
\node[both] (sim) at (0,-5.15) {Simulate many copies at smaller size per copy\\
                     (Section~\ref{sec:descent})};
\node[both] (diag) at (0,-6.75) {Distribute the compressed simulation's trace on the original grid
                     and derive a contradiction (Section~\ref{sec:diagonal})};
\draw[flowarrow] (cube.south -| port.north)--(port.north);
\draw[flowarrow,sea] (cube.south -| probe.north)--(probe.north);
\draw[flowarrow] (port)--(comp);
\draw[flowarrow,sea] (probe)--(tag);
\draw[flowarrow] (comp.south)--(sim.north -| comp.south);
\draw[flowarrow,sea] (tag.south)--(sim.north -| tag.south);
\draw[flowarrow] (sim)--(diag);
\end{tikzpicture}
\caption{The proof by contradiction. The left branch reduces network
size exactly if it may use gates for tagged permutations. The right
branch implements those gates with a controlled error. Compression
also reduces communication when the final argument distributes the
trace of the simulation.}
\label{fig:map}
\end{figure}
```
**euclid_compress_exact_networks** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:251-267`
```latex
\paragraph{Compress exact networks.}
Under cube exclusion, bounded-degree graphs control the mean squared
distance between all pairs of vertices by the mean squared distance
along their edges, for every placement in a spectral space
(Section~\ref{sec:ports}). The construction uses nonlinear spectral
calculus~\cite{MendelNaor,MendelNaorBarycentric,MendelNaorHadamard}.
These \emph{port graphs} restore bounded degree during compression.
A second, fixed wire configuration lets us replace a network by a sum
of networks with fewer bits crossing between groups of vertices.
To assemble that sum into one exact computation, we must keep track of
which tagged records have been routed to which vertices. A
tagged-permutation gate tests that the addresses form a permutation
and that their payloads match. With these gates, the wire replacement
gives an exact reduction in size per copy
(Proposition~\ref{prop:oracle-descent}). Related methods of compressing
wire assignments occur in algorithms for satisfiability
\cite[Appendix~D]{falseeth} and in crossing decompositions~\cite{Anthropic}.
```
**euclid_implement_permutation_gates** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:269-300`
```latex
\paragraph{Implement the permutation gates.}
The second use of cube exclusion is local. Place \(k\) pairs of distant
wire endpoints along perpendicular axes at each tested location. If
nearby locations retain the prescribed prices for these wires, their
motion can be read from the changes in distances to the far ends.
A transverse segment in the limit would produce the excluded cube.
These tests range over possible local spectral prices. A failed test
allows a local wire replacement, while
successful tests identify a new link whose effect on subsequent prices
pays for its use. This gives an exact routing identity
(Theorem~\ref{thm:protocol}). Terms that spend too little on links between the layers have low
enough price to discard. Routing the surviving shorter lists recursively gives an approximation for
\(2^h\) records with \(h\)-bit payloads using
\(O(2^h h^{1+\varepsilon})\) trivalent vertices for every fixed
\(\varepsilon>0\) (Theorem~\ref{thm:cheaptag}).

The approximation has an algebraic meaning. Let \(I\) be the tensor
product of wires borrowed in the \(k\) coordinate directions. A
network intended to compute \(f\) while returning those wires produces
a tensor \(X\) in the same spaces as \(f\otimes I\). Its error is the
ordinary difference \(X-f\otimes I\). After fixing the data indices,
it suffices for the simulation that the error have price less than
\(H(I)\) by a specified margin in each prescribed flat placement of
the borrowed wires. The tagged-permutation approximation has this
bound even with its data indices exposed, as required for substitution. The
margin pays for subsequent sums. Once the margin exceeds the premium for adding two errors, a tensor
cannot approximate two distinct scalar multiples of \(I\), since their
difference has the full price \(H(I)\). Inserting these approximate gates into the exact
reduction and reusing borrowed wires along grid lines gives
Theorem~\ref{thm:collapse}. A bounded-degree computation of size \(V\)
with sufficiently few external bits then has an approximation of amortized
size at most \(V/(\log V)^A\) for arbitrarily large fixed \(A\).
```
**euclid_program_contradiction** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:302-314`
```latex
\paragraph{Program the contradiction.}
Run many steps of a universal weighted computation on a grid. Let \(Z\)
be its exact tensor and \(\widehat Z\) the tensor obtained by substituting
the smaller simulations. The error estimate gives
\(H(Z-\widehat Z)<H(I)\). At this size, the original grid has enough
capacity to evaluate the accelerated contraction itself, once its trace
has been compressed. Each pair of external wire ends can be routed to
the step that needs its input while the other steps still have their
borrowed wires. We can consequently program the exact contraction to
return \(\widehat Z+I\). Its error is then \(I\), contradicting the
strict price bound. Section~\ref{sec:diagonal} carries out this
diagonal argument, which has a precedent in the use of faster
algorithms to prove circuit lower bounds~\cite{williams}.
```
**euclid_diagonal_start** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/diagonal.tex:1-7`
```latex
\section{A diagonal argument on the external wires}\label{sec:diagonal}

Suppose that $k$ is the largest dimension of a spectral flat over a
finite field $F$. We shall construct two tensors on the same external wire
ends whose difference has price strictly below that of the through
identity $I$. We shall then compute this difference entry by entry and
obtain $I$ itself.
```
**euclid_diagonal_price** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/diagonal.tex:121-124`
```latex
\begin{equation}\label{eq:diagonal-price}
 H\bigl(Z(a)-\widehat Z(a)\bigr)
 \le 2RE-D+O_k(Eg^2/R)+2kR(\ell+g^k)<2RE=H(I).
\end{equation}
```
**euclid_diagonal_end** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/diagonal.tex:301-310`
```latex
\[
           Z(a)-\widehat Z(a)=I,\qquad
           H\bigl(Z(a)-\widehat Z(a)\bigr)=2RE .
\]
This contradicts the strict inequality in
Equation~\eqref{eq:diagonal-price}. Spectral flats over each finite
field therefore have unbounded dimension. Restricting to coordinate
subspaces gives flats of every finite dimension, and the field transfer
in Lemma~\ref{lem:transfer} proves Theorem~\ref{thm:flats} over every
field.
```
**euclid_ports_start** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ports.tex:4-9`
```latex
We prove Theorem~\ref{thm:flats} by contradiction. If some Euclidean
dimension cannot be realized, we will find a finite field over which
spectral spaces uniformly exclude the corners of a fixed Euclidean cube.
This exclusion constrains how points can move relative to a maximal flat
in the routing argument of Section~\ref{sec:protocol}. Section~\ref{sec:ports}
uses the same exclusion to construct sparse graphs for compression.
```
**euclid_flat_definition_mean_width** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ew.tex:1-8`
```latex
\section{The cost of sharing a label on a Euclidean flat}
\label{sec:flatprice}
A \emph{spectral flat} is a Euclidean space equipped with spectral
prices, or an isometric copy of such a space inside a larger spectral
space. On a flat, the distances between pairs of sites determine the
price of a bit shared by \emph{all} the sites. The price is the mean
width of their convex hull (Theorem~\ref{thm:flatlaw}). For three sites
it is half the perimeter of their triangle, as in Figure~\ref{fig:triangle}.
```
**euclid_mean_width_theorem** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/ew.tex:161-166`
```latex
\begin{theorem}[Mean width of a shared label]\label{thm:flatlaw}
Suppose $\mathbb R^D$ embeds isometrically in a spectral space. For
every nonempty finite set $V\subseteq\mathbb R^D$, the price of its
binary diagonal is $\delta(V)=W(V)$. Consequently the price of a
common $q$-valued label on $V$ is $(\log q)W(V)$.
\end{theorem}
```
**euclid_curvature_theorem** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/curvature.tex:176-179`
```latex
\begin{theorem}[Curvature]\label{thm:geometry}
Every complete geodesic spectral space $X$ is $\operatorname{CAT}(0)$.
In particular every spectral space embeds with prices in such a space, called below a \emph{Hadamard spectral space}.
\end{theorem}
```
**euclid_hilbert_theorem** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/hilbert.tex:12-20`
```latex
\begin{theorem}[Isometry-invariant spectral prices]\label{thm:hilbert}
Let $F$ be a field over which there is a spectral flat in every
finite dimension, and let $K$ be a real Hilbert space. There is a
compatible spectral price system on $K$ over $F$ whose binary wire
distance is the Hilbert distance. For every nonzero finite tensor $T$,
its price $H(T;x)$ is jointly convex in the leg positions
$x=(x_1,\ldots,x_r)$ and depends on $x$ only through the labeled
distances $\|x_i-x_j\|$. It satisfies $H(T;tx)=tH(T;x)$ for $t\ge0$.
\end{theorem}
```
**euclid_ports_definition** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/port-graphs.tex:20-36`
```latex
\begin{definition}\label{def:ports}
A field \emph{has ports} if it admits a family of regular, symmetric
multigraphs of unbounded order and bounded degree, and a constant
$\gamma$ such that
\[
 \mathcal V(x)\le\gamma\mathcal E_G(x)
\]
for every graph in the family and every assignment into a spectral space
over the field. Here $G$ denotes normalized adjacency. A diagonal arc
keeps the walk at its current vertex.
\end{definition}
This property depends only on the characteristic, since it concerns
only joint prices of binary wires (Lemma~\ref{lem:comparison}).
By Theorem~\ref{thm:geometry} one may test either finite spectral
points or complete $\operatorname{CAT}(0)$ spectral spaces. Testing
an assignment that is constant on each of two components and takes two
distinct values shows that every port graph is connected.
```
**euclid_ports_proposition** — `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/port-graphs.tex:56-59`
```latex
\begin{proposition}\label{lem:refresh-graph}\label{lem:ports}
If a finite field $F$ has a largest spectral flat dimension $k$, then
$F$ has ports.
\end{proposition}
```
### B3. Matrix multiplication Nov 24: Euclidean flats give ratio two; tripod; compression contradiction
**mmm_euclidean_flat_ratio_two** — `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex:143-155`
```latex
Figure~\ref{fig:three-wires} gives two descriptions of \(T_n\). Each of \(i,j,k\) occurs at exactly two factors. The
price of the tensor is therefore the sum of three wire lengths
times \(\log_2 n\). A rank decomposition with \(r\) terms supplies
the same tensor from a single shared label, the choice of term, with
\(r\) possible values. If the price per bit of this three-way label
is \(D\), monotonicity gives
\[
      (\text{sum of the three wire lengths})\,\log_2 n
                                     \ \le\ D\,\log_2 r .
\]
Thus the ratio of a triangle's perimeter to its shared-label rate is a
lower bound on the exponent. Prices coming from Euclidean flats give
ratio two~\cite{oaG}. A different geometry is needed to reach \(9/4\).
```
**mmm_tripod_intro** — `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex:188-198`
```latex
The critical ratio occurs at three tips of a tripod with unit arms.
The distances between tips are all two. If the shared-label rate is
\(8/3\), the ratio is \(6/(8/3)=9/4\). Under the strict-saving
hypothesis such a tripod cannot occur. Part~\ref{part:spheres} exploits
this exclusion. If varying the parameters of a tensor were to move
its preferred site in a certain family of prices, the motion would
produce a homogeneous tripod. A rectangular multiplication decoder
first determines the limiting rate when one arm is long. The rigidity
of polynomial multiplication then carries this equality to the tripod
with three equal arms (Proposition~\ref{prop:tripod}). Ruling out that
motion lets us price an entire family of tensors in a single extension
```
**mmm_tripod_principle** — `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/boundary.tex:1-35`
```latex
\section{A lower bound from the price of a shared label}\label{sec:boundary}

Consider a square matrix product of side \(n\), with its two inputs
and its output at the tips of a tripod with three unit arms. Each of
the three matrix indices is shared by two tips at distance \(2\), so
the product tensor has price \(6\log n\). A rank-\(r\) decomposition
supplies that tensor from a label with \(r\) values shared by all
three tips. If the rate of this shared label is \(8/3\), its price is
\((8/3)\log r\), and price monotonicity gives \(r\ge n^{9/4}\).
We will find such a tripod in the family constructed in
Section~\ref{sec:motion}. We first test the shared-label rate when one
arm is much longer than the other two. The following principle carries
the resulting equality to three equal arms.

\begin{proposition}[Tripod principle]\label{prop:tripod}
Over an algebraically closed field, place three sites at pairwise
distances \(a_i+a_j\) for \(i\ne j\), where \(a_1,a_2,a_3\ge0\).
Their common-label rate \(D(a)\) satisfies
\[
       D(a)\ \ge\ D_*(a)
       :=a_1+a_2+a_3-\bigl(a_1^{-1}+a_2^{-1}+a_3^{-1}\bigr)^{-1}.
\]
The reciprocal term is zero when any \(a_i=0\).

Now fix three infinite rays in a spectral space that form a metric
tripod with origin \(O\), and suppose that their prices are
homogeneous under radial dilation. In \(D(a)\), place site \(i\) on
ray \(i\) at distance \(a_i\) from \(O\). If \(D(a)-D_*(a)\)
vanishes at one positive triple, it vanishes at every positive
triple. The same conclusion holds if the defect tends to zero as one
arm tends to infinity with the other two held at fixed positive lengths.
\end{proposition}

The first assertion applies to any placement with the specified
distances. The second compares placements on a single tripod.
```
**mmm_compression_theorem** — `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/obstruction.tex:28-39`
```latex
\begin{theorem}[Compression of tensor powers]\label{thm:shaving}
Suppose \(\omega_k<9/4\). For every \(\eta>0\) there is a \(\gamma>0\)
such that the following holds for all sufficiently large \(n\).
Write \(h=\lceil\log_2 n\rceil\). If a trivalent \(k\)-network of size
\(m\le n^{1.05}\) with \(e\ge n\) exterior bits represents \(V\), then
for some integer \(d\ge1\) its power \(V^{\otimes d}\) has a trivalent
\(k\)-network with \(de\) distinct exterior bits and size at most
\begin{equation}\label{eq:shave}
                   d\big(mh^{-\gamma}+eh^\eta\big).
\end{equation}
Here \(d\le n^{o(1)}\) uniformly in the input network for fixed \(k,\eta\).
\end{theorem}
```
**mmm_volume_theorem** — `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/obstruction.tex:53-60`
```latex
\begin{theorem}[Volume of list distinctness]\label{thm:many}
There is a constant \(\sigma>0\), depending only on \(k\), such that for
all sufficiently large \(w\) and every integer \(1\le t\le 2^w\),
\begin{equation}\label{eq:many}
                  \operatorname{vol}_k(D_w^{\otimes t})
                          >t n_w w^\sigma .
\end{equation}
\end{theorem}
```
### B4. Circuit lower bounds Nov 24: ports vs no-ports case split
**circuit_ports_case_split** — `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/intro.tex:131-140`
```latex
A characteristic \emph{admits ports} when there are regular graphs of
bounded degree and arbitrarily large order with the following expansion
property. Place the vertices in any of its wire metric spaces. The
mean squared distance between two independent uniform vertices must be
at most a fixed multiple of the mean squared distance along a uniform
edge. The same constant must work for all the graphs and placements.
This is a nonlinear Poincar\'e inequality
\cite{MendelNaor,MendelNaorHadamard,EMN}. Either outcome gives a
circuit lower bound (Figure~\ref{fig:plan}). The proof requires no
classification of the characteristics.
```
**circuit_when_expansion_fails** — `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/intro.tex:144-166`
```latex
\paragraph{When expansion fails.}
Consider a polynomial that uses one variable from each of $d$ rows in
every monomial. Its coefficients form a tensor with one index per row.
A small circuit expresses this tensor as a sum of terms, each of low
matrix rank across some balanced partition of the rows. The cut may
change from term to term. On four rows, take the product of wires on
$12$ and $34$, then add a second product on $13$ and $24$, using
disjoint local supports. Each term has rank one across its own cut.
Every balanced cut severs both wires of at least one term, so their
sum can have large rank across every cut.

Part~\ref{part:no} chooses \emph{one placement of the rows} at which
every low-rank term is cheap to supply. Start with all suppliers at the
center and the rows at unit distance. For each balanced cut, move two
suppliers towards their respective rows. A rank-$R$ term pays for one
wire of dimension $R$ between the suppliers, but saves on transport to
the rows. Every balanced cut saves order
$d/\sqrt{\log d}$ in transport per unit separation, to first order.
In Euclidean space some bisection of any centered set of unit vectors
gains only $O(\sqrt d)$, by averaging over random bisections. Failure of
expansion yields directions with the larger gain through an entropy
inequality for random walks. A product construction combines these
directions for all cuts (Sections~\ref{sec:poincare}--\ref{sec:lamps}).
```
**circuit_when_expansion_holds** — `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/intro.tex:183-197`
```latex
\paragraph{When expansion holds.}
In Part~\ref{part:port} the same geometry yields identities that
compress a tensor network while preserving its value \cite{oaG}.
Here a coefficient of the witness is the signed number of computation
paths of a program on a specified input. A sufficiently small network
for its coefficient table would let a program use compression to
simulate its own count within its allotted time and add one. The
contradiction depends on which work the program must do itself and which
it can delegate to the branches it counts. Sections~\ref{sec:compr}--%
\ref{sec:batches} establish this distinction and give a lower bound
even for networks computing batches of independent copies of the table
over a finite field (Theorem~\ref{thm:batches}). This use of an
algorithm to prove hardness has precedents in circuit complexity
\cite{ki,williams} and in tensor-network algorithms for satisfiability
\cite{falseeth,Anthropic}.
```
**circuit_log_poincare_intro** — `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/entropy.tex:4-13`
```latex
single placement of the row sites that works for every balanced cut.
To construct it, we shall look for placements that make two random
changes of state have very different mean squared lengths. The
simplest comparison is on a regular graph. One step follows an edge,
and the other goes to an independent uniform vertex. If a class of
Hadamard spaces has no ports, the constant that bounds the second
energy by the first is at least of order \(\log n\) on \emph{every}
\(n\)-vertex graph of bounded degree. This bound will allow us to
distinguish two walks by the information they generate.

```
**circuit_log_poincare_theorem** — `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/entropy.tex:54-65`
```latex
\begin{theorem}[Logarithmic Poincaré obstruction]\label{thm:loggraph}
Let \(P\) be the walk on a \(d\)-regular multigraph with \(n\ge2\)
vertices, \(d\ge1\), and uniform stationary law \(\pi\). Suppose
that \(\mathcal V_\pi(x)\le\beta\mathcal E_P(x)\) for every
placement \(x\) in every member of a class of Hadamard spaces
without ports. Then
\[
                 \beta\ \ge\ c\,\frac{\log n}{\log(d+1)}
\]
for an absolute constant \(c>0\).
\end{theorem}

```
**circuit_theorem_main** — `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/intro.tex:22-32`
```latex
\begin{theorem}[Unrestricted arithmetic circuits]\label{thm:main}
There is an absolute constant $c>0$ such that, for each characteristic
$\chi$ (including zero), there is an $N_0(\chi)$ with the following
property. Over every field $F$ of characteristic $\chi$ and at every
order $N\ge N_0(\chi)$, the degree-component border size satisfies
\[
  \bsz_F^{[N]}(\HC_N)\ \ge\
       \exp\!\left(c\,\frac{(\log N)^2}{(\log\log N)^2}\right).
\]
The same bound holds for $\Per_N$ if $\chi\ne2$.
\end{theorem}
```
## C. Phrase-audit highlights (98 `.tex` files, 167971 words)
| phrase | occurrences | hit lines |
|---|---:|---:|
| `flat-vs-contracting` | 0 | 0 |
| `flat vs contracting` | 0 | 0 |
| `flat` | 121 | 113 |
| `contracting` | 10 | 10 |
| `euclidean flat` | 7 | 7 |
| `spectral flat` | 14 | 14 |
| `ratio two` | 2 | 2 |
| `dichotom` | 0 | 0 |
| `compression` | 33 | 33 |
| `tagged permutation` | 12 | 12 |
| `cube exclusion` | 5 | 5 |

Also `flat vs. contracting`: 0 (first probe, per-file counts).

### All 10 `contracting` hits (all ordinary tensor/wire/index contraction)
- `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:867` — `Therefore the full primed contraction with fixed pin has its coefficients given by contracting`
- `VP-and-VNP-are-different-November-23-2026/build/references.tex:218` — `Igor L. Markov and Yaoyun Shi. Simulating quantum computation by contracting tensor`
- `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/curvature.tex:125` — `Contracting the indices at the centers against the two factors`
- `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:6` — `\emph{wire} because contracting its first index with a two-dimensional index of`
- `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex:22` — `then have additive prices, and contracting wires produces a tensor whose price is at most the sum of`
- `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/assembly.tex:144` — `transcript. Contracting the installed relations therefore gives its`
- `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/background.tex:49` — `Joining two wires by contracting their common endpoint gives a wire`
- `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/prices.tex:7` — `with each new site contracting all its copies at once.`
- `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/shaving.tex:24` — `original wires, contracting along the chain now gives the first`
- `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026/build/prices.tex:4` — `wires and contracting tensors at their endpoints. A price assigns a`

### `hinge` hits (only VP/VNP Nov 23 `Paper.tex`)
- `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:188` (x1) — `proof around that hinge. After making shortening precise and giving the direct bound,`
- `VP-and-VNP-are-different-November-23-2026/build/Paper.tex:195` (x2) — `\section{The hinge}\label{sec:hinge}`
