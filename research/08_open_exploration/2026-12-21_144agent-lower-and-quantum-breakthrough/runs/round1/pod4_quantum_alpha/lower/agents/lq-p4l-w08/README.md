# W08 — construction-driven designs for an m=11 alpha*(C7⊠C7) POVM code

**Agent:** `lq-p4l-w08` (Pod 4 Lower, round 1)
**Tree:** `tree-cf3b9aaf4be9b9c1`
**Question:** construct an exact 11-message zero-error entanglement-assisted POVM code on `C7⊠C7` (which would prove `alpha*(C7⊠C7)=11`), or give strong structural reasons it cannot exist. Focus: classical 10-code + extra message, Hales-type codes, complex Hadamard / MUB / Fourier designs, orthogonal representations.

## 0. Bottom line

- **No m=11 witness was found.** The best numerical rank-one frame residual in this work is
  `Fo = 0.2905104899` (r=8, warm start from the cyclic classical 10-message frame plus a random 11th message; 1500 Adam steps). This is slightly below the previous campaign's best reported `0.312592` (r=4), but is still far from 0. `Fo=0` is required. No exclusion is claimed.
- **Classical structure is complete:** `alpha(C7⊠C7)=10` (HiGHS MILP), **exactly 980** maximum independent sets, falling into **3** orbits under `Aut(C7⊠C7) = (D14 × D14) ⋊ S2` (order 392), with orbit sizes **392, 392, 196** (stabilizers 1,1,2). **All 980 dominate all 49 vertices** (`N[I]=V`); none fails to dominate. All have `i_10=980` consistent with prior `Z(C7⊠C7;x)`.
- **Four rigorous restricted no-go theorems** are recorded (proofs in `outputs/restricted_nogos.json`, scripts 02/04):
  - **A (commuting):** pairwise-commuting `beta_i^u` ⇒ `m ≤ alpha(C7⊠C7)=10` (any rank `r`, any PSD `rho`).
  - **B (classical-support saturation):** the classical 10-message frame supported only on a maximum independent set I (any rank, any positive-definite `rho`, general higher-rank β) is operator-saturating: at every k∈I the ranges span the full support of ρ, every 3×3 neighbourhood span is full, so **no 11th PSD message of any rank can be appended**. This is the lead's observation, generalised to arbitrary rank `r` and arbitrary positive `rho`, and verified on all 3 orbits × r=2..10 (27 cases: all availability dimensions are 0).
  - **C (all-sites-active rigidity):** with `m=r` rank-one vectors in `C^r` and every message active at every site, cross-message orthogonality forces a common basis up to diagonal phases, hence all messages collinear and `rank(rho)=1`; impossible for r=m=11.
  - **D (leakage):** in ANY feasible m=11 PSD ensemble and for every maximum independent set I, `sum_{u in I} sum_{i=1}^{11} Tr beta_i^u ≤ 10 Tr(rho)`; equivalently at least `Tr(rho)` (i.e. ≥1/11 of total trace 11 Tr(ρ)) lies outside every classical 10-code. So an 11-code cannot be an arbitrarily small perturbation of a classical 10-code.
- **Localised extra message is impossible:** `theta(C7⊠C7[V \ N[u]]) = 9.7476824644 < 10` (CLARABEL, 40 vertices, margin 0.2523175). Since `alpha*(H) ≤ theta(H)`, no 10-message alpha* code can live outside a closed neighbourhood N[u]; so adding a single vertex-localised 11th message to 10 messages on `V\N[u]` cannot work.
- **MUB / complex-Hadamard design obstruction:** for the 7 Weyl–Heisenberg MUBs of C^7, all cross-basis overlaps have modulus exactly `1/sqrt(7)=0.3779644730 != 0`. A dictionary made of these bases cannot mix bases across confusable active sites; if all sites are multi-active it forces one common basis everywhere ⇒ commuting ⇒ m≤10. Similarly a single complex-Hadamard/Fourier orthonormal basis gives commuting β ⇒ m≤10. Two explicit structured m=11 designs (MUB-row basis and Fourier-character phase) have Fo=2.822 / 2.980 (not close to feasible).

## 1. Files and reproduction

All commands use the mandated interpreter and CPU-only prefix. Each script is deterministic and exits 0.

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents/lq-p4l-w08
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_classical_mis_structure.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_restricted_nogos.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_numerical_search_m11.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_design_ansatze.py
```

Scripts:
- `scripts/w08_lib.py` — shared exact graph/mask (`common/c7sq.py`), corrected complex Adam gradient, rank-one frame objective, availability subspaces, SDP completion check.
- `scripts/01_classical_mis_structure.py` — MILP, exhaustive 980-MIS enumeration (bitset DFS, 46,313 nodes), Aut orbits, difference profiles, clique/neighbourhood structure.
- `scripts/02_restricted_nogos.py` — domination audit, Theorems A–D (analytic statements, numeric sanity), admissible theta of deleted neighbourhood, exact rational m=10 baseline.
- `scripts/03_numerical_search_m11.py` — 42-restart m=11 Adam search ranks 3..12 (random + warm classical), saves best arrays and candidates if any residual < 1e-10.
- `scripts/04_design_ansatze.py` — cyclic saturation audit (27 cases), WH-MUB audit, structured design Fo, SDP availability positive/negative controls.

Outputs:
- `outputs/classical_mis_structure.json` — 980 MIS, 3 orbits, representatives, diff profiles, domination data.
- `outputs/restricted_nogos.json` — theorem statements, domination audit, theta, exact m=10 rational baseline, numeric trace sanity.
- `outputs/m11_numerical_search.json` — all 42 runs, best per rank/kind, Fo, lam, no witness.
- `outputs/design_ansatze.json` — saturation audit, MUB audit, design diagnostics, SDP controls.
- `outputs/best_arrays/*.npz` — saved best `W` (11×49×r complex), `Fo`, `lam` per rank/kind (17 arrays).
- `logs/*.log` — captured stdout of each script.

## 2. Classical maximum independent sets (script 01)

`alpha(C7⊠C7)=10` by exact HiGHS MILP (`scipy.optimize.milp`). Exhaustive enumeration gives 980 independent sets of size 10 (46,313 search nodes). Under `Aut(C7⊠C7)` of order 392 there are exactly **3 orbits**:

| orbit | size | stabiliser | 2×2-clique hits | empty 2×2 cliques | 3×3 occupancy counts |
|---:|---:|---:|---|---:|---|
| 0 | 392 | 1 | `{0:9, 1:40}` | 9 | `{1:15, 2:27, 3:7}` |
| 1 | 392 | 1 | `{0:9, 1:40}` | 9 | `{1:14, 2:30, 3:4, 4:1}` |
| 2 | 196 | 2 | `{0:9, 1:40}` | 9 | `{1:14, 2:29, 3:6}` |

Representative grids (rows x=0..6, `#`=selected vertex, columns y=0..6):
```
orbit 0            orbit 1            orbit 2
...#.#.            ...#.#.            ...#.#.
.#.....            #......            .#.....
....#.#            ...#.#.            ...#..#
..#....            .#.....            .#.....
#...#..            ....#.#            ....#.#
..#....            ..#....            ..#....
#......            #......            #......
```
All are Hales-type maximum codes (defect `sum_Q d(Q) = n^2-4m = 9`, i.e. 9 empty 2×2 blocks), with distinct difference-multiset signatures (three genuinely different Aut-orbits). Every one of the 980 sets dominates all 49 vertices: `N[I]=V` (verified in `outputs/restricted_nogos.json`, `domination_audit: {count:980, dominate_all_49:980, fail_to_dominate:0}`). No maximum independent set fails to dominate, so there is no classical "free vertex" for an 11th deterministic message.

Exact rational m=10 baseline: the r=2 integer frame on orbit 0 (message i uses e0 at I[i] and e1 at I[(i+1)%10], rho=I2) passes `common.c7sq.exact_verify_rational` (`hermitian_exact=true, sum_exact=true, cross_zero_exact=true`, 44,100 cross entries checked).

## 3. Why naive "classical 10 + extra" fails (scripts 02, 04)

**Theorem B (saturation)** is the key answer to the assignment's "add an 11th message to the classical 10-code". Let I be any of the 980 maximum independent sets and suppose the 10 messages have `beta_i^v = 0` for `v not in I`; let `rho = sum_u beta_i^u` be positive definite on its support C^r.

At any k∈I the β_i^{I_k} are PSD with pairwise orthogonal ranges (site self-confusability) and `β_i^{I_k} ≤ ρ`. Let `T_k = span_i range(β_i^{I_k})` and `P_k` the projector onto `T_k`. Then
`sum_i Tr β_i^{I_k} ≤ Tr(P_k ρ P_k) ≤ Tr ρ`.
Summing over the 10 sites k∈I gives
`10 Tr ρ = sum_i Tr ρ ≤ sum_k Tr(P_k ρ P_k) ≤ 10 Tr ρ`,
so equality holds and `T_k = supp(ρ)=C^r` for every k. For any vertex w, domination gives `N[w]∩I ≠ ∅`; choosing k in it, all ten messages' ranges at k span C^r, so any 11th PSD `beta_11^w` must have range orthogonal to C^r ⇒ `beta_11^w=0`. Summing over w contradicts `sum_w beta_11^w = ρ ≠ 0`. ∎

This matches the lead's observation and extends it: not only the cyclic embedding, but **every** classical-support 10-message ensemble of any rank is saturated. Numerically, `available_subspaces` returns `d_u = 0` for `u=0..48` in all 27 tested cases (3 orbits × r=2..10); see `outputs/design_ansatze.json` → `cyclic_saturation_audit`.

**Theorem A (commuting):** if all β_i^u commute, simultaneously diagonalise and for each basis coordinate a with ρ_aa>0 pick u_i(a) with `(β_i^{u_i(a)})_aa>0`. For i≠j, `u_i(a)` and `u_j(a)` cannot be equal or confusable, else the diagonal entry of `β_i^{u_i}β_j^{u_j}=0` is a product of two positive reals. So `{u_i(a)}` is an independent set, `m ≤ α = 10`. This covers classical deterministic codes, all single-basis / single complex-Hadamard / Fourier-basis designs, and all commuting POVM families in any dimension.

**Theorem D (leakage):** at any fixed site u the 11 PSD `β_i^u` have pairwise orthogonal ranges and each ≤ρ; choosing an orthonormal basis of each range gives `sum_i Tr β_i^u ≤ Tr(P_{T_u}ρP_{T_u}) ≤ Tr ρ`. Summing u over a maximum independent set I (size 10) gives `sum_{u∈I,i} Tr β_i^u ≤ 10 Tr ρ`, while total trace over all sites is 11 Tr ρ. Hence **at least Tr(ρ) of total trace lies outside every one of the 980 maximum independent sets**. An m=11 code must therefore move a non-negligible fraction of every message off any classical 10-code.

**Theorem C (all-sites-active rigidity):** for m=r rank-one messages in C^r with all β_i^u nonzero for every i,u, at each site the m vectors form an ONB; cross orthogonality at confusable pairs makes the transition matrices diagonal; connectedness then forces all vectors of message i to be proportional to one fixed vector, so the frame has rank 1 ≠ r. Hence for m=11,r=11 at least one message must be zero at some site.

**Localised extra message:** if 10 messages were supported in `V\N[u]`, then `m ≤ α*(G[V\N[u]]) ≤ θ(G[V\N[u]]) = 9.7476824644 < 10` (CLARABEL, 40 vertices, 144 edges, optimal), impossible. So "10 messages away from a vertex + 11th at that vertex" is excluded.

**MUB / complex Hadamard / Fourier designs:** the 7 WH MUBs of C^7 were constructed and checked (`within_basis_orthonormal=true`, cross-basis `|inner|=0.3779644730 = 1/sqrt(7)` for every pair). Because no cross-basis pair is orthogonal, a rank-one r=7 ansatz drawing vectors from these bases must use a single basis on any connected active region, hence commuting and m≤10. A single Hadamard/Fourier basis is commuting outright. Two explicit structured m=11 designs (MUB-row basis with linear labels; Fourier-character phase design) have `Fo = 2.822157` and `2.979592`, far from feasible.

## 4. Numerical m=11 search (script 03)

Objective `Fo(W) = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2` for `W_i ∈ C^{49×r}` with `W_i^* W_i = rho`; parametrised `W_i = Q_i diag(lam)`, `Q_i^*Q_i=I_r` (rho diagonal WLOG), optimised by Adam on the complex Stiefel product with SVD polar retraction and the corrected complex gradient
`dFo/dW_i = 4 sum_{j≠i} (M o (W_i W_j^*)) conj(W_j)` (finite-difference check in `w08_lib.py`).
Note the prior campaign's `povm_search.py` used `K @ W_j` rather than `K @ conj(W_j)`; here the Wirtinger-consistent gradient was verified numerically (relative error ~1e-4 finite-difference with eps=1e-6) and the search uses it.

42 deterministic restarts: ranks r=3..12 × 3 random seeds (Haar-like complex Gaussian polar-orthonormalised, 1500 steps, lr=0.02), plus r=3..8 × 2 warm starts from the feasible cyclic classical m=10 frame + random 11th message (noise 0 / 0.03). Summary (`outputs/m11_numerical_search.json`):

| r | best Fo (random) | best Fo (warm classical) |
|---:|---:|---:|
| 3 | 1.460671 | 0.654556 |
| 4 | 1.786946 | 0.533180 |
| 5 | 1.585255 | 0.435349 |
| 6 | 1.392226 | 0.361363 |
| 7 | 1.300056 | 0.318726 |
| 8 | 1.206784 | **0.290510** |
| 9 | 1.129306 | — |
| 10 | 1.034895 | — |
| 11 | 0.984109 | — |
| 12 | 0.930993 | — |

(Exact values are in the JSON; `best_by_r` there is the min over both kinds per rank. Best overall: `Fo=0.29051048990675227`, kind `warm_classical`, r=8, seed 20274221, lam ≈ [0.351,0.363,0.359,0.348,0.351,0.356,0.351,0.348].)

No restart reached Fo < 1e-10; **no candidate manifest was saved** (the script only calls `common.save_candidate` below that threshold). Best W arrays for each rank/kind are stored in `outputs/best_arrays/*.npz` for reuse. Nonzero Fo at local minima is numerical negative evidence only, not an exclusion; the unrestricted alpha* allows general PSD β with higher rank per site, which the rank-one frame search only samples.

**SDP availability controls (script 04):** given a fixed 10-message rank-one frame, the existence of an extra general PSD message is the SDP "find PSD `Y_u` on `S_u = (span_{v~u,i} range β_i^v)^⊥` with `sum_u B_u Y_u B_u^* = rho`". Negative control: the saturated classical 10-frame has `S_u=0` for all u → `status=infeasible_zero_availability`. Positive control: dropping one message from the r=4 classical frame leaves a 9-message frame with five 1-dimensional available subspaces; the SDP returns `optimal` and reconstructs a 10th message with `sum_residual=2.50e-16`, `cross_residual=0.0`, and `common.verify_ensemble` residual `2.50e-16 ≤ 1e-12`. This validates the completion test; applied to the saturated classical frame it proves no direct append exists.

## 5. Why alpha_q=10 vs alpha*=11 may differ, and what a witness would require

Known: `alpha(C7⊠C7)=10` (classical, 980 codes) and `alpha_q(C7⊠C7)=10` (projective/maximally entangled, Mančinska–Roberson/Hales), while Beigi gives `alpha* ≤ floor(theta(C7)^2)=floor(11.006915699)=11`. Thus m=11 is open only in the genuinely non-projective / non-maximally-entangled regime: if it exists, at least one of (i) `rho` non-uniform, (ii) β_i^u non-projective / higher rank, (iii) noncommuting POVMs is required (Theorems A, B, C; uniform-ρ projective = alpha_q=10 by the literature). The structural results here show more: any m=11 ensemble must have **all 11 messages genuinely non-classical** (saturation), carry **≥1/11 of total weight off every one of the 980 maximum independent sets** (leakage), and cannot be built from a single MUB/Hadamard basis or from single-site-localised extra messages. A future witness must simultaneously break all of these; conversely these give precise falsifiers for restricted construction families.

## 6. Claims ledger

| Claim | Status | Evidence |
|---|---|---|
| `alpha(C7⊠C7)=10`; 980 MIS; 3 Aut-orbits sizes 392/392/196 | exact (MILP + exhaustive enumeration + Aut enumeration) | `classical_mis_structure.json`, script 01 |
| all 980 MIS dominate all 49 vertices | exact | `restricted_nogos.json` domination_audit |
| commuting β ⇒ m≤10 | proved (written proof) | Theorem A, script 02 |
| classical-support 10-frame (any rank/ρ) saturated, no 11th PSD message | proved (written proof) + 27-case numeric audit | Theorem B, script 02/04 |
| r=m all-sites-active rank-one m=11 impossible | proved (written proof) | Theorem C, script 02 |
| leakage: weight outside every MIS ≥ Trρ for any m=11 ensemble | proved (written proof) | Theorem D, script 02 |
| theta(C7^2 minus N[u])=9.7476824644<10; localised extra message impossible | numerical SDP (CLARABEL, margin 0.2523) | `restricted_nogos.json` |
| WH-MUB cross overlaps all 1/sqrt7; MUB-dictionary m≤10 | verified numerically + written lemma | `design_ansatze.json` |
| exact rational m=10 baseline (r=2, rho=I2) | exact Fraction via common.c7sq | `restricted_nogos.json` |
| SDP completion positive control (9→10 messages) feasible residual 2.5e-16 | numerical | `design_ansatze.json` |
| best m=11 rank-one numerical residual Fo=0.2905104899 (r=8 warm) | numerical, not an exclusion | `m11_numerical_search.json`, arrays |
| existence of m=11 alpha* code | **open; not constructed and not excluded here** | no residual < 1e-12 |

## 7. Falsifier and closed-bucket avoidance

- **Falsifier of the negative numerical evidence:** any explicit `(rho, beta_i^u)` with `sum_u beta_i^u=rho` and `beta_i^u beta_j^v=0` for confusable (u,v) and residual `<1e-12` (verified by `common.c7sq.verify_ensemble`) falsifies the "no witness found" statement; the script auto-saves such a candidate. Falsifier of Theorem B: a classical-support (on one of the 980 MIS) 10-message PSD ensemble with nonzero available subspace at some site; none exists under the stated assumptions. Falsifier of the theta localised bound: an exact alpha* code of size 10 on the 40-vertex graph would contradict `theta<10`.
- **Closed-bucket avoidance:** this work does not attempt or revive any of Buckets 1–37 (classical spectral upper bounds). It works inside the separate finite-dimensional entanglement-assisted zero-error POVM problem `alpha*(C7⊠C7)` with arbitrary finite rank and general POVMs; its upper-bound statements (commuting m≤10, theta<10 on the deleted subgraph) are exact/standard restricted no-gos, not classical theta/Haemers/Lovász proposals. No protected paths or other pods' outputs were read or modified.
