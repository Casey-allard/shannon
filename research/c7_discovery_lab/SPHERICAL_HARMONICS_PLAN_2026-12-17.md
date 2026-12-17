# SPHERICAL HARMONICS — START OF THE THREE-WAY ATTACK (2026-12-17)

User recommendation: spherical harmonics / spherical space / hyperspherical R8→S7. The prior Cycle 37 report (research/c7_new_math/cycle37/cycle37_report.md) already contains the exact R8→S7 / octonion / E8 synthesis. This note records the fresh starting points and the tests to run.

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

