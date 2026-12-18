# FIELD MAP — 24 field seats for the first synthesis wave

Each field seat is **two agents**: a *research gatherer* (L0) and a *field expert* (L1).
The gatherer writes a FieldPassport; the expert receives the passport and writes two
mechanism cards plus an inverse question and cross-interfaces.  Field IDs are stable and
are used in card IDs (`F04-C1`, ...).  The seed questions are prompts, not boundaries.

**Repository-first rule (all seats).** Before any external literature, every gatherer
reads `REPO_ATLAS.md` and runs at least three queries against the project's own FTS
archive: from the campaign directory,
`python3 -B tools/archive_local.py "<terms>" --limit 8`.
The atlas maps all 80 campaigns and the current open fronts; the archive is the record of
what was already tried.  The FieldPassport must list the queries and exact paths read,
and must say explicitly when the archive has no relevant hit.  External references are
allowed but secondary.

| id | field | seeds the gatherer/expert should chase |
|---|---|---|
| F01 | **Extremal combinatorics** | hypergraph removal, containers, supersaturation, forbidden configurations, polynomial method, stability, shifts, compression. Can a capacity-level object be expressed as an extremal density of a 2/3-uniform family? What is the extremal theorem that gives an all-n rate, not a finite-n bound? |
| F02 | **Additive combinatorics** | additive energy, sum-product, inverse theorems, Freiman, progression-free sets, incidence, Balog–Szemerédi–Gowers, Bohr sets. Is Θ(C7) an additive-energy / product-set exponent? Can a higher-order inverse theorem see stability at the θ-face? |
| F03 | **Algebraic combinatorics** | association schemes, Delsarte LP, Terwilliger algebra, Schur rings, Hecke algebras, symmetric functions, representation theory of S_n, flag algebras, coherent configurations. Is there a scheme beyond the known ones whose LP/SDP is not θ-tight? |
| F04 | **Spectral graph theory / matrix analysis** | interlacing, eigenvalue multiplicities, Gram matrices, low-rank/inertia, spectral radius, operator inequalities, nonbacktracking, joint spectral radius. Can a new scalar spectral functional be multiplicative and below θ? Is there a rank/inertia invariant that survives strong products? |
| F05 | **Representation theory** | wreath products D7≀S_n, Schur–Weyl, character theory, induction/restriction, branching, Hecke corners, nonabelian Fourier, representation zeta. What is the exact representation-theoretic content of the θ-face? Can an obstruction live in an irreducible sector not yet used? |
| F06 | **Information theory** | zero-error capacity, graph entropy, type classes, common information, multi-terminal, Shearer, Brascamp–Lieb, Rényi, channel capacity, feedback, list decoding. Can a new type-adaptive entropy inequality be proved all-n? Is there a nontrivial multi-terminal reformulation of Θ(C7) with an equality theorem? |
| F07 | **Probability and statistical mechanics** | hard-core/Gibbs measures, large deviations, Lee–Yang, log-concavity, stochastic localization, spin glasses, belief propagation, entropy compression. Can one prove an all-n curvature/log-concavity inequality (not `C1` at a fixed level)? Is a phase transition at the θ-face provable? |
| F08 | **Polynomial optimization / real algebraic geometry** | SOS/Lasserre/DNN hierarchies, copositive matrices, moment problems, Positivstellensatz, real-zero, hyperbolic polynomials, theta bodies, sums of nonnegative functions. What non-conic/non-SOS object can escape the fixed-level ceiling (the level-3/4 Parillo gap, copositive gap, non-SOS PSD)? |
| F09 | **Algebraic geometry and tensor rank** | tensor rank/border rank, secant varieties, Strassen equations, invariant theory, projective geometry, matroid representability, Chow varieties, asymptotic rank. Can a rank invariant or secant obstruction be evaluated on the Strassen-support tensor of C7 and give a new sub-θ bound? |
| F10 | **Number theory / arithmetic geometry** | p-adic valuations, Galois/cyclotomic fields, heights, character sums, Frobenius, arithmetic dynamics, Hasse principles, local-global, adeles. What is the strongest arithmetic obstruction after the recorded valuations/Smith/Hasse attempts? Could a new integrality or Galois-cocycle invariant survive all powers? |
| F11 | **Finite geometry and coding theory** | finite fields, caps, arcs, blocking sets, designs, incidence, linear/nonlinear codes, rank-metric codes, association schemes. Can a nonlinear/geometric code construction beat the finite-power records, or a Delsarte-like LP for a nonclassical scheme beat θ? What is the exact obstruction to 7^{3/5}? |
| F12 | **Algebraic topology / homotopy** | independence complexes, homology/cohomology, Morse theory, Lefschetz, fixed points, configuration spaces, stable homotopy, cobordism, K-theory. Can a topological invariant (e.g. a characteristic class / spectral sequence differential) be multiplicative under strong products and detect sub-θ? |
| F13 | **Homological algebra / category theory / sheaves** | derived functors, persistence, sheaf cohomology, operads, monoidal categories, exact sequences, abelian envelopes, localizations, noncommutative motives. Is there a functorial invariant of a code/complex whose asymptotics is multiplicative and not θ-tight? Can a derived/∞-categorical structure give a new composition law? |
| F14 | **Operator algebras and quantum information** | C*/von Neumann algebras, tracial states, NPA/hierarchy, quantum correlations, entanglement, noncommutative polynomials, quantum graphs, operator systems. Beyond the known tracial NPA levels: a genuinely noncommutative/quantum object with all-n control? |
| F15 | **Mathematical logic / model theory** | finite model theory, ultraproducts, compactness, o-minimality, definability, quantifier elimination, proof theory, nonstandard analysis, amenability. Can definability/compactness forbid or force a family of codes? Can a nonstandard limit object repair finite-state obstructions? |
| F16 | **Complexity theory / proof complexity** | communication complexity, circuit and formula lower bounds, LP/SDP proof complexity, automata, query complexity, nondeterministic communication, information complexity. Can an information-complexity lower bound for a natural relation imply a capacity bound? Is Θ(C7) a proof-complexity threshold? |
| F17 | **Convex geometry / functional analysis** | Banach spaces, type/cotype, metric embeddings, Brunn–Minkowski, log-concave measures, Mahler volume, projection bodies, hypercontractivity, Gaussian isoperimetry. Which geometric inequality has a sharp equality case at C5 (sqrt5) and could beat θ on C7? |
| F18 | **Harmonic analysis** | uncertainty principles, Fourier decoupling, restriction, additive energy, Fejér kernels, spectral synthesis, Wiener algebra, idempotent measures, Fourier-Hausdorff. Is there a norm/uncertainty inequality strict below the θ phase that is all-n? Can decoupling see a sub-θ uncertainty exponent? |
| F19 | **Dynamical systems and ergodic theory** | subshifts, periodic orbits, topological entropy, transfer operators, joint spectral radius, mixing, invariant measures, Bratteli diagrams, renormalization. Can an infinite-state/aperiodic symbolic system reach a rate not attainable by finite automata (NonPerron barrier), and can its entropy be evaluated? |
| F20 | **Matroids and submodular optimization** | polymatroids, matroid intersection, submodular functions, rank functions, entropy regions, Ingleton-type inequalities, submodular minimization, valuated matroids. Which entropy/rank inequality of multi-source codes decides a sub-θ point? What is the exact matroid obstruction for the partition-rank wall? |
| F21 | **Boolean analysis and hypercontractivity** | Fourier on the cube, influences, noise stability, sharp thresholds, hypercontractivity, invariance principles, polynomial threshold functions. Can a Boolean/noise inequality be tensorized to an all-n statement about independent sets? |
| F22 | **Random matrices and free probability** | random matrix spectra, free convolution, nonbacktracking matrices, operator norms, free entropy, microstates, asymptotic freeness. Can a free-probabilistic object (free entropy, microstate count) capture a non-θ capacity asymptotic? |
| F23 | **Tropical and non-Archimedean geometry** | tropicalization, valuations, amoebas, Newton polytopes, Berkovich spaces, asymptotic cones, non-Archimedean analysis. Can a valuation/tropical invariant of the code polynomial be multiplicative and not collapsed by the θ bound? |
| F24 | **Graph limits and flag algebras** | graphons, local weak limits, exchangeability, flag algebras, graph classes, entropy measures. What is the capacity analogue of a graphon limit? Can a flag-algebra SDP at a genuinely new limit object break the θ wall? |

## Cross-pollination pairing plan (L2)

The pair agents are chosen to join a structural field with an analytic/obstruction field,
not two vocabularies from the same family.  The first-wave default pairing is:

1. F09 algebraic geometry/tensor rank ↔ F18 harmonic analysis
2. F06 information theory ↔ F20 matroids/submodular
3. F12 algebraic topology ↔ F14 operator algebras/quantum
4. F10 number theory ↔ F19 dynamical systems
5. F01 extremal combinatorics ↔ F17 convex geometry/functional analysis
6. F05 representation theory ↔ F21 Boolean analysis
7. F08 polynomial optimization ↔ F11 finite geometry/coding
8. F07 probability/stat mech ↔ F03 algebraic combinatorics
9. F16 complexity/proof ↔ F15 logic/model theory
10. F22 random matrices/free probability ↔ F13 homological algebra/category
11. F23 tropical/non-Archimedean ↔ F04 spectral graph/matrix
12. F24 graph limits/flag algebras ↔ F02 additive combinatorics

If a field's cards suggest a better partner, the integration layer may reassign in a
later round; these 12 pairs are the first forward pass.
