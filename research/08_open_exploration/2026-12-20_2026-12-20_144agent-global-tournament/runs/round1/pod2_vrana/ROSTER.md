# Pod 2 roster — `pod2-vrana` (24 members: lead + exactly 23 workers)

Timeline: tree=`c5f2cc0dd3e255de`; tasks=`pod2-vrana`; shared task `task-2`.
Campaign: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`
Pod directory: `runs/round1/pod2_vrana/`

| # | Agent | Subteam | Distinct assignment |
|---:|---|---|---|
| 0 | `pod2-vrana` (lead) | lead | Shared harness, gate-feasibility LP on the 9 Species-2 graphs, central verification, aggregation, POD_REPORT |
| 1 | `p2-w01` | twisted_tensor | Twisted / graded non-Kronecker tensor composition laws on anti-blocking cones |
| 2 | `p2-w02` | poset_closure | Minimal-poset {K2,P6,C5,C7,Cbar7,C9,Pet} P1–P4 linear/SDP closure |
| 3 | `p2-w03` | antiblocking_cuts | STAB(G)° base cone + orbit-asymmetric multiplicative cuts (pyramid-cap variants) |
| 4 | `p2-w04` | vertex_weighted | Orbit/vertex-weighted theta with local homomorphism-count weights |
| 5 | `p2-w05` | gadget_composition | Fixed-gadget graph compositions (join, disjoint union, lexicographic, Mycielski) |
| 6 | `p2-w06` | hom_invariants | Homomorphism-count / flag-density multiplicative invariants |
| 7 | `p2-w07` | spectral_radius | Spectral/inertia asymmetric bounds (Hoffman, Cvetković, energy) |
| 8 | `p2-w08` | renyi_entropy | Rényi-order-q / entropy-regularized fractional-cover functionals |
| 9 | `p2-w09` | coboundary_twist | Asymmetric skew-splitting / coboundary perturbations of theta on the Vrana axioms |
| 10 | `p2-w10` | weighted_clique_cover | Weighted fractional clique covers + odd-hole/clique LP closures |
| 11 | `p2-w11` | magnetic_fourier | Complex / magnetic-phase Fourier PSD cone symbols on circulant graphs |
| 12 | `p2-w12` | asymmetric_norms | Non-self-dual operator/Banach tensor-norm dual families on fitting matrices |
| 13 | `p2-w13` | tropical | Tropical / max-plus spectral and clique-cover functionals |
| 14 | `p2-w14` | polynomial_cones | Asymmetric slot-weighted degree-3/4 polynomial cones (non-SOS) |
| 15 | `p2-w15` | hybrid_envelope | Obstruction table for known bounds + min/max/geometric hybrid constructions |
| 16 | `p2-w16` | graph_limits | Fraction-graph / circulant limit perturbation of theta and its dual corner |
| 17 | `p2-w17` | nonconvex_union | Unions/intersections of anti-blocking cones and non-convex tensor closure |
| 18 | `p2-w18` | poset_stress | C9/Pet/P6 co-homomorphism stress tests and P3/P4 violations of crossed values |
| 19 | `p2-w19` | orbit_sdp | Strong-product orbit-level SDP/LP feasibility of an asymmetric value point |
| 20 | `p2-w20` | rank_asymmetry | Asymmetric field-weighted / multiset-rank Haemers variants + duplicate audit |
| 21 | `p2-w21` | entropic_channel | Channel/entropy optimization with graph-dependent cost tilts |
| 22 | `p2-w22` | lagrangian | Fractional Motzkin–Straus / Lagrangian and complement-Lagrangian functionals |
| 23 | `p2-w23` | audit_kill_ledger | Independent Buckets 1–28 duplicate audit, kill ledger, verifier/duality cross-checks |

Workers are instructed not to spawn agents and to write only inside `agents/<own-name>/`.
Lead mirrors surviving candidate directories into `candidates/` and owns `POD_REPORT.*`.
