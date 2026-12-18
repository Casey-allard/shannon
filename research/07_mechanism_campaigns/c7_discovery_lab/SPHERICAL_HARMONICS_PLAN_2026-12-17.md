# SPHERICAL HARMONICS — START OF THE THREE-WAY ATTACK (2026-12-17)

User recommendation: spherical harmonics / spherical space / hyperspherical R8→S7. The prior Cycle 37 report (research/01_spectral_and_upper_atlas/c7_new_math/cycle37/cycle37_report.md) already contains the exact R8→S7 / octonion / E8 synthesis. This note records the fresh starting points and the tests to run.

## What Cycle 37 established (must not be repeated unchanged)

- The Clifford-torus embedding T4↪S7 fails inner-product monotonicity: adjacent (1,1,1,1) gets 0.623490, non-adjacent (2,0,0,0) gets 0.694370. Standard spherical-code bounds cannot be applied to that embedding.
- Continuous B_k Cohn–Elkies stays at θ: 3.317667 (k=1), 3.317863 (k=2), 3.320027 (k=3).
- **The one real positive:** the 3-point Bachoc–Vallentin / spherical-harmonic SDP on C7² gives `10.259448` (`rate 3.203037`) versus θ²=11.0069, exact on C5=2 and C7=3. It is a finite-n bound only. The pairwise-coupled multiplicative ansatz fails (eps_safe=0, dual coeffs O(1/k²), G3 obstruction).

## The three directions to try

1. **Harmonic-orthonormal embedding in H2(S7), not the Clifford torus.** Use the SO(8) traceless-symmetric-square representation (dim 35) or the traceless symmetric cube (dim112). Find a C7-equivariant orbit that is a valid orthonormal representation / give a 3-point spherical moment evaluation. Warning: a single orthonormal representation can only re-derive θ; the real object must be the degree-3 harmonic moment SDP, not just vectors.
2. **SO(8) recoupling / tensorization of the 3-point Bachoc–Vallentin SDP.** Decompose the degree-3 harmonic moment constraint into SO(8) irreps and test whether any component is multiplicative; the Cycle37 G3 kill was only the pairwise-coupled ansatz.
3. **35/112 dimension pattern.** Spherical harmonic dimensions on S7: H1=8, H2=35, H3=112, H4=294. Compare α3=33 (35−2), α4∈[108,112] (upper exactly112). Test whether optimal codes have a degree-2/3 harmonic Gram representation.

## First checks done for direction 3

- The explicit witness `external/c7_proof_bundle/certificates/witness_k3_33.json` has 33 words. Its translation stabilizer in Z7³ is trivial (1 translation); coordinate histograms are 4–6 counts, not uniform. So no obvious coordinate symmetry gives a 35-dimensional SO(8) orbit.
- That does not disprove the dimension link, but the correspondence is presently numerology: no map from the 33-code to the 35-dim harmonic space has been constructed.
- Harmonic dimensions rechecked: 8,35,112,294 (H1..H4). The 112 versus α4 upper bound is exact only because alpha4≤112 is an upper bound, not an attained code.

## Immediate next computation

Direction 1: construct the C7-restriction decomposition of H2(S7) and H3(S7), then search for an equivariant orthonormal orbit. If all single-vector harmonic-representation bounds return θ, the working route is direction 2 (the 3-point spherical SDP).

## Harmonic restriction computed (direction 1 start)

For the natural order-7 subgroup of SO(8) given by a 7-cycle of coordinates plus one fixed point (d0=2, character multiplicities n1=n2=n3=1), character theory gives:

- H2(S7) = 5 copies of the regular C7 representation (5 of every irreducible character; dim 5·7=35);
- H3(S7) = 16 copies of the regular C7 representation (16 of every character; dim16·7=112).

We also computed the H2 decomposition for all SO(8) conjugacy types of order-7 rotations (d0+2(n1+n2+n3)=8): in every type the decomposition is a sum of complex character pairs and every character appears, so the restriction supplies all needed irreps. Thus the natural cyclic action has no shortage of harmonic multiplicity and does not explain the missing 2 of 35 or the α4≤112 coincidence by itself. Next: direction-2 — SO(8) recoupling/tensorization of the 3-point Bachoc–Vallentin moment matrix.

## Direction 2: n=3 three-point SDP / tensorization attempt

- The Cycle37 three_point_lasserre_sdp on C7² has m=40 non-neighbours and gives 10.259448.
- Direct n=3 lift: m=316 → 317×317 PSD. Building its explicit B3 + shift symmetry equality list reached **26 GB RSS after 10 min before solving**; process killed at memory safety. Need a symmetry-reduced orbit representation.
- To test the consequence of symmetry, I built a vectorized no-symmetry 3-point SDP. At n=2 it gives **10.63327085** (rate 3.26086965), versus 10.259448 with the Cycle37 B2+shift equalities. So the symmetry constraints are doing real work in the bound (they are not immediate consequences of mere graph automorphism invariance; the shift equalities need a separate audit).
- The n=3 no-symmetry build (m=316) did not finish before the shell timeout and was lost; no value.
- Important distinction: the Cycle37 3-point SDP is equivariant under hyperoctahedral B_k (signed coordinate permutations), not under a literal SO(8) action on the vertex set (SO8 does not act on Z7²). An 'SO8 recoupling' must therefore mean a representation-theoretic decomposition of the moment/harmonic degrees, not an automorphism ansatz.

Next required computation: a symmetry-reduced orbit SDP (using B3 blocks) for n=3, or a direct SO8 moment representation. Until then Tensorization/G3 is still unresolved.

## Symmetry audit and shift-only n=3 attempt

- Verified the Cycle37 shift equality M[u,v]=M[-u,v-u] (for independent {0,u,v}) on a genuine translation-invariant distribution: conditional triple counts from a random translate of the displayed 10-code satisfy it for all 414 independent triples (0 violations). It is not an invalid symmetry.
- Important audit test: dropping all symmetry constraints gave n=2 value 10.63327085. Dropping only the B2 signed-permutation equalities but **keeping the 594 shift equalities** reproduces exactly **10.25944758** (status optimal, 1.8s). So the shift symmetry is the load-bearing constraint; B2 equalities are redundant (as they must be by averaging).
- n=3 shift-only has 40759 equalities. Launched in background; after 10.6 min it reached **55.8 GB RSS** (state D) before solving. Killed at the memory safety boundary; no value produced.
- B3 symmetry reduction sizing for n=3: 316 nonneighbours; B3-invariant matrix space has only **16 vertex orbits and 1245 pair orbits (~1261 variables)** versus ~50k pair variables. Next: build the orbit quotient SDP with a PSD constraint (or block-diagonalize B3 irreps) so n=3 can run within memory.

## Spinor / chirality check (start)

- Lifted order-7 SO(8) rotations to Spin(8) and computed the 8_s/8_c character decompositions under C7.
- For the natural 7-cycle-coordinate subgroup (three rotation planes + one zero-angle plane), 8_s and 8_c have identical C7 character decompositions — chirality is invisible there.
- For order-7 rotations using all four planes (e.g. angle multiplicities (1,1,2,0)) the two chiral spinor characters differ. So a chiral distinction is available for some Spin(8) embedding types, but not the naive coordinate-cycle one.
- This is only a representation check; no spinorial moment SDP has been built yet. The next step is to choose an all-four-plane order-7 subgroup and build the n=2 spinor-valued moment matrix.

## Abelian-character caveat after the spinor check

- Since C7 is abelian, **every** complex 8-dimensional representation of C7 is a direct sum of 1D characters with multiplicities. For the natural 7-cycle subgroup, 8_v, 8_s, 8_c all have the same C7-character multiset (2 trivial characters + each nontrivial character once). Thus triality/spin chirality gives no new C7-only invariant in that embedding.
- For all-four-plane order-7 rotation types, 8_s and 8_c have different C7-character multiplicities, so a chiral subtype exists. But a C7-equivariant moment hierarchy still decomposes into characters; the chirality labels only multiplicity spaces. A genuinely new spinor functional would need extra non-abelian Spin(8)-triality structure that does not descend to an automorphism of C7^n.
- Consequence: do not expect a spinor block by itself to improve the 10.259 scalar 3-point SDP under C7 symmetry. The next real test is whether a **triality-based non-scalar invariant** exists that is compatible with the graph adjacency; so far no such map is constructed.







## Triality-covariant coupling: obstruction found

- Any C7-equivariant spinor-valued moment construction is a direct sum of 1D C7-character blocks (C7 abelian); triality only permutes multiplicity spaces. No new C7-invariant contraction follows. For the natural 7-cycle action 8v,8s,8c have identical character multiset; all-four-plane types differ only in character multiplicities.
- The natural anti-periodic/twisted C14 analogue was already closed in socratic_step22 geometry_fourier ROUND5: τ-invariant theta on C14=7; quotient-consistent SDP returns 2θ(C7); twisted Fourier modes are orthogonal to τ-invariant indicator vectors. No non-vacuous linear/SDP formulation remains.
- Thus a 'triality-covariant coupling' would require a non-abelian structure not present as a graph automorphism of C7^n. I did not find a canonical such map; this line is on hold.
- Next recommendation: direction 3 (degree-2 harmonic Gram test for the 33-code) and then return to C1 if it is only a dimension coincidence.


## Three H4-projected views triangulation test

- Used the Cycle37 E8→H4 Elser–Sloane 4×8 projection P (rows [1,φ]/sqrt(1+φ²) in coordinate pairs) and three coordinate-permuted views (identity, [0,2,4,6,1,3,5,7], [0,3,6,1,4,7,2,5]) as the three H4 projections. Embedding of Z7³: six Fourier (cos/sin) coords plus two constants → R8.
- Degree-2 polynomial features per 4D view: 1+4+10=15 (rank14 after sphere relation); three views=45 columns, rank40. Every one of the 343 words has a unique feature row; even ONE view is injective (343/343). So three-view degree-2 spherical moments easily triangulate positions — the triangulation is not the bottleneck.
- Adjacency is NOT separated by Euclidean feature distance: adjacent pair distances range 0.558–3.099, nonadjacent 0.784–3.496 (overlap). Medians differ (1.560 vs 2.816) but no threshold/certificate follows.
- Thus the triangulation idea passes injectivity trivially but gives no immediate code bound. Need a non-Euclidean/phase/chiral step to make adjacency a low-degree harmonic condition.


## Add one: fourth H4 view

- 4 views, degree2: global min/max overlap remains (adj 0.796–3.369; nonadj 1.362–3.993), but nearest-neighbour adjacency hit becomes 100% (3 views:98.8%).
- Degree3 with 3 views: 98.5% NN adjacency, still overlap. 4 views degree3:99.7%.
- So adding a view improves nearest-neighbour association but does not produce separability; no threshold certificate or spectral bound yet.


## B3+shift orbit-reduced n=3 3-point SDP (attempt)

- Built the exact orbit quotient: B3 has 1278 pair orbits on the 317 non-neighbor+0 set; unioning with 46,013 generated shift equalities (duplicates from both orders) leaves **563 component variables**. n=2 after the same reduction has 73 variables and solves to **10.25944822** (reproduces 10.25944758 within optimal_inaccurate).
- At n=3, the orbit quotient has only 563 variables and 3452 deduped constraints, but the 317×317 PSD cone in CVXPY still OOM-killed the process before status (no value). So orbit reduction alone does not make the 317-block SDP fit.
- Next required: full block diagonalization by B3 irreps (and/or direct conic solver) to decompose the 317 block into smaller PSD blocks. Without that the n=3 evaluation remains uncomputed.


## B3 isotypic block-diagonal n=3 3-point SDP — result

- Built B3's 10 isotypic projectors via its class algebra; 317-dim permutation rep splits into blocks of dims [1,66,36,4,51,36,16,81,9,17]. Replaced the 317×317 PSD constraint by these 10 blocks.
- n=2 validation: 73 orbit variables, value **10.259447586** (status optimal) — exact match to Cycle37.
- n=3: 563 orbit variables, **value 35.1275096197**, cube-root **3.2750338**, CLARABEL status `optimal_inaccurate` after 31 iterations (34s); no SCS cross-check yet. Compare α3=33, θ³=36.5173, Θ-lower cube≈34.61. So this is a first finite n=3 Bachoc–Vallentin value, above the known lower cube; not a corridor move.


## SCS cross-check and multiplicativity test

- SCS independently solves the n=3 B3-block SDP to **35.127520238979** (status optimal, 2800 iters, gap 8.5e−7), matching CLARABEL's 35.12750962 to ~1.1e−5. The finite value is real.
- Naive multiplicativity test: if the 3-point relaxation were multiplicative, the n=3 value would equal v2^(3/2) = 32.86139272. Actual v3 = 35.12750962, ratio **1.06896**. So this 3-point SDP value is NOT multiplicative in the strong product.
- Improvement over θ: n2 0.93209·θ²; n3 0.96194·θ³. The relative gain shrinks. No evidence that this hierarchy approaches the lower corridor.
- Therefore the 3-point spherical route currently has no all-n bound mechanism; the finite values are new data but not a proof path. Recommendation: return main effort to C1/G2; do not chase n=4 unless a multiplicative construction emerges.
