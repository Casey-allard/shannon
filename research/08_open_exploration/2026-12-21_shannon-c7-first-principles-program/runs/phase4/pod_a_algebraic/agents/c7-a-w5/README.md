# c7-a-w5 — Phase 4: independent verification of Q_H, G_p bounds, and rank-7 classification

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-4 task:** task-67.
**Write scope:** `runs/phase4/pod_a_algebraic/agents/c7-a-w5/` only.
**Status:** FINAL. No certified G_p bound below theta(Q_H) found; Q_H rebuilt and verified; rank-7 G_p classification numerically/exact verified.

**Ground truth used:** `theta(C7)=3.3176672073940954`, `theta(Q_H)=5.216754752740535` (`=theta(C7)^3/7`),
`Theta(Q_H) in [sqrt(21), theta(Q_H)]` from Phase 3.

## 0. One-screen results

- **Q_H rebuilt from first principles** (`scripts/qh_core.py`, `scripts/verify_qh.py`,
  `outputs/verify_qh.json`): from `D3={0,1,6}^3\{0}` (26 vectors), quotient by the
  line `B=(1,2,3)` in `Z7^3`, `S0=pi_B(D3)∪{0}` (27 points), Cayley graph on `Z7^2`.
  Verified **n=49, 26-regular, 637 undirected edges, symmetric, no loops, connected,
  |S0|=27**; adjacency has 11 distinct eigenvalues (rank-11 translation scheme),
  `lambda_min=-6.4058132` (Hoffman bound 9.686≠theta).
- **alpha(Q_H)=4 exact**: HiGHS MILP optimum 4 with zero-conflict witness
  `[7,9,22,36]`; brute force over all C(49,4)=211,876 4-subsets finds exactly
  **735 independent 4-sets**, and **0** of them admit a common non-neighbour
  (hence no independent 5-set) -> alpha=4 without relying on MILP. `omega(Q_H)=8`
  (MILP witness `[4,5,7,8,14,15,46,47]`).
- **theta(Q_H)=5.216754752740535 independent**: CLARABEL SDP gives
  `5.2167547527836655` (`X_min_eig=-4.14e-13`, trace err `1.3e-15`, difference from
  formula `4.31e-11`); exact algebraic formula `-35+98y-42y²`, `y=2cos(pi/7)`,
  rational interval width `7.34e-60`; verified polynomial identity
  `(2+y)^3(-35+98y-42y²) ≡ 49 y^3 (mod y^3-y^2-2y+1)`, i.e.
  `theta(Q_H)=theta(C7)^3/7` exactly.
- **Independent G_p(Q_H) search: no bound <5.21675475 found.**
  Exact integer clique-cover representations (disjoint lifted cliques):
  d=1: 7 cliques sizes 7 -> min G_p **7.068439**; d=2: 13 cliques (7×8,6×7) ->
  **6.565911**; d=3: 19 cliques (14×8,5×7) -> **6.398402**. All are exact integer
  d-representations; exact rational interval certificates at p=1/200 and p=1/20
  (`sharp_certifier` on 49×49/98×98 rational matrices) certify all above
  theta(Q_H) (`d=3 p=1/200: [6.39840181,6.39840181]`, `p=1/20: [7.01496759,7.01496759]`).
  Translation-orbit-averaged d=2 cover: min 43.872; random fractional clique-cover
  mixtures d=1 best 28.883; alternating projections for rank 13/16/20/24 d=2 had
  feasibility residuals 2.66/0.28/0.37/0.45 (no feasible low-rank matrix found).
- **Read-only sibling rechecks all PASS** (`outputs/recheck_phase4_peers.json`):
  w1 basic/clique cover identical; w1 Fourier-fractional minimization only returns
  rank-49/98 identity (not a G_p candidate); w2 block-circulant d=2 best values
  37.67..46.79 > theta_Q; w3 box-secant rank-5 strict witness independently
  re-verified (49x5, rank5, diag 1, max nonedge dot -0.05910 -> Phi_box(Q_H)<=6>theta_Q;
  rank4 hunt max nonedge dot +0.002254, not strict; would be needed for 5<theta_Q);
  w4 Phase-4 bounds are C7 G_p objects, not Q_H candidates; lead d=1 Fourier best
  36.09 >theta_Q; simple fitting-rank tables read.
- **G_p(C7) rank-7 classification theorem verified numerically/exact**
  (`scripts/verify_rank7_classification.py`, `outputs/verify_rank7_classification.json`):
  exact rational examples `M=D N7 D^{-1}` (unimodular integer 2x2 blocks) satisfy
  structure exactly, exact rank 7, exact `M^2=2M`, exact `det(K)>=128^2` and exact
  G_{1/200} intervals `[3.52155,3.52155]` > theta. w1 Phase-2 10 analysed samples:
  max `||M²-2M||` residual `1.32e-8`, min product of first 7 singular values
  `136.65 >=128`, all 14 directed edge blocks rank1, edge kernel dims `[1]*7`,
  sum rank7; first two stored matrices structure errors ~1e-15, M² residuals
  ~1e-14/2e-14, products 159.9/755.7. Lead corrected 58 rank-7 solutions:
  min pseudo-det `151.318>=128`, max M² residual `3e-11`. Lead **pre-correction**
  `rank7_lowP_trial{4,11,26}_M.npy` are **invalid C7 representations**: all have
  non-edge error 1.26-1.66 on the five missing pairs `(0,4),(0,5),(1,5),(1,6),(2,6)`
  and `||M²-2M||` 2.09-3.06; excluded. Theorem proof is w1 Phase-2 README §2
  (equality case of Bukh-Cox rank bound + basis change); independently verified
  all exact algebraic consequences on rational examples and all numerical receipts.

## 1. Q_H exact verification detail

`scripts/qh_core.py`: `D3={0,1,6}^3\{0}` (26 nonzero); `reduce_line(x,(1,2,3)) =
(x2-2x1, x3-3x1) mod 7`; `S0=pi(D3)∪{(0,0)}` has 27 points
`[(0,0),(0,1),(0,6),(1,0),(1,1),(1,2),(1,3),(1,4),(1,6),(2,2),(2,3),(2,4),
(3,2),(3,3),(3,4),(4,3),(4,4),(4,5),(5,3),(5,4),(5,5),(6,0),(6,1),(6,3),(6,4),(6,5),(6,6)]`.
Q_H adjacency `A_uv=1` iff `u!=v` and `v-u in S0`; all conditions in `outputs/verify_qh.json`.

## 2. G_p upper-bound search on Q_H

`scripts/qh_gp_search.py` -> `outputs/qh_gp_search.json`, `qh_cover_d{1,2}_M.json`.
- Maximal cliques (Bron-Kerbosch): 1379 = 49 size8 + 1330 size7.
- Fractional clique cover LP = 49/8 = 6.125; exact integer clique cover = 7.
- Integer d-fold clique partition: each base clique lifted with disjoint copy
  assignments so `M=sum_j v_j v_j^T` is an integer d-representation; singular values
  equal clique sizes exactly. d=1: 7 cliques sizes7 (rank7, min G_p 7.068439);
  d=2: 13 cliques (7 size8,6 size7) rank13, min G_p 6.565911; d=3: 19 cliques
  (14 size8,5 size7) rank19, min G_p 6.398402. All > theta_Q=5.216755.
  Exact Fraction/Sturm certificates (rank factorization, charpoly of K, intervals)
  at p=1/200 and p=1/20: all lower endpoints > theta_Q upper rational endpoint.
- Translation-averaged d=2 cover: min G_p 43.872 (rank rose); random fractional
  clique-cover mixtures (d=1, 30 LP vertices): best 28.883 (full-rank small eigenvalues).
- Alternating projections (d=2, rank r=13,16,20,24, 200 it): feasibility residuals
  2.658, 0.280, 0.374, 0.453 -> not feasible representations (no low-rank candidate).
- Conclusion: best feasible G_p(Q_H) upper bound found here **6.398402** (d=3
  clique partition) > theta_Q; even the clique-cover family limit ~6.125*8^p>6.1>theta_Q.
  Window remains `[Theta(Q_H)>=sqrt21=4.582575695, G_p upper 6.398402]` (theta inside).

## 3. Read-only candidate verification (Phase-4 siblings)

`scripts/recheck_phase4_peers.py` -> `outputs/recheck_phase4_peers.json/.log`; all PASS.
- **w1**: `01_qh_basic.json` S0 identical, 26-regular/637 edges/alpha4/theta target;
  `02_clique_cover.json` 7 cliques cover49, M is valid d=1 rep (diag1, nonedges0),
  rank7 mod 2,3,5,7,11,13; `04_qh_fourier_fractional` minimises nuclear norm to
  identity (d=2 nuc196 rank98, d=3 nuc294 rank147) — not a G_p upper candidate;
  minrank probe log only incomplete r4 residual; no candidate below theta.
- **w2**: `bc_d2.json` d=2 block-circulant best values p=.02..9: 37.67..46.79,
  all `below_theta=false`, min best 37.666 > theta_Q. (Likely inflated by zero
  singular values; even so nowhere near theta_Q.)
- **w3**: `qh_box_witness_rank5.npy` (49×5) Gram rank5, min eig -3.6e-15, diag
  min/max 0.9999999999999996/1.0000000000000002, max nonedge dot **-0.0590997**
  -> Phi_box(Q_H)<=6 >theta_Q. Rank4 hunt best max nonedge dot +0.002254 (not strict;
  rank4 strict would give Phi_box=5<theta_Q). Algebra screen alpha4/omega8/frac6.125
  spectrum consistent with ours.
- **w4**: `phase4_bounds.json` (17 p rows) is C7 G_p lower-bound/pinching work, not a
  Q_H candidate; all upper_clique >theta(C7), max lower_best 7.0; pinching/subadditivity
  test logs no violations (these are universal C7 inequalities).
- **lead**: `qh_basic.json` matches our invariants (theta_sdp 5.2167547527836655);
  `qh_gp_d1_fourier_search.json` d=1 Fourier best 36.09..48.63 >theta_Q;
  `qh_simple_fitting_ranks.json` field-rank tables I+cA over F2..F19 read;
  `qh_minrank_factor_r{5,6,7}.npy` factor arrays only (no certified sub-theta matrix).
- No sibling file modified; no sibling script rewriting outputs executed.

## 4. Rank-7 d=2 classification verification

`scripts/verify_rank7_classification.py` -> `outputs/verify_rank7_classification.json`.
- The theorem (w1 Phase-2 README §2): every rank-7 d=2 representation of C7 over C
  is block-diagonal similar to `N7`, `M_{ij}=C_i^T P_i^T P_j C_j^{-T}` with
  `P_i=[e_{i-1},e_i]`, `C_i in GL2(C)`; hence `M²=2M`, spec `{2^7,0^7}`, product of
  seven nonzero singular values `>=2^7` (projection singular values >=1), and AM-GM
  gives `G_p >= (7/2)2^p > theta(C7)` for all p>0.
- Exact rational examples (3 random unimodular integer `D` blocks): valid structure,
  exact rank 7, exact `M²=2M`, exact `det(K)>=16384` (values 2.78e7..3.49e7),
  G_{1/200} intervals `[3.52150,3.52178]` > theta(C7).
- w1 samples/corrected lead consistent (above); pre-correction lead lowP matrices
  invalid on 5 nonedge pairs (omitted by old script). No counterexample found.
- We did not re-derive the equality-case Bukh-Cox proof from scratch; verification is
  of the theorem's algebraic consequences on exact examples and of all saved receipts.

## 5. Artifacts / reproduction

From this worker directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`:
- `scripts/qh_core.py` — Q_H reconstruction (first principles).
- `scripts/verify_qh.py --out outputs/verify_qh.json` — regular/edges/alpha/omega/theta SDP+formula.
- `scripts/sharp_certifier.py` — copied exact rational/Sturm G_p certifier from Phase 2.
- `scripts/qh_gp_search.py --out outputs/qh_gp_search.json` — clique covers, exact certs, search families.
- `scripts/verify_rank7_classification.py --out outputs/verify_rank7_classification.json` — rank-7 check.
- `scripts/recheck_phase4_peers.py --out outputs/recheck_phase4_peers.json` — read-only sibling audit.
- outputs: `verify_qh.json`, `qh_gp_search.json`, `qh_cover_d1_M.json`, `qh_cover_d2_M.json`,
  `verify_rank7_classification.json`, `recheck_phase4_peers.json` + `.log` files.

## 6. Missing lemmas / blockers

- No certified `G_p(Q_H)<theta(Q_H)` candidate. Need an explicit rational d-representation
  with exact certifier interval below 5.21675475, or a proof `G_p(Q_H)>=theta(Q_H)`
  (e.g. `G_p>=H_f`; H_f(Q_H) unknown; fractional clique cover=49/8=6.125>theta_Q).
- Low-rank d=2 search needs a real feasibility method (plain alternating projections
  fail; possibly Dykstra/Newton on determinantal constraints). Box-secant rank4 strict
  Gram would give Phi_box=5<theta_Q but hunt max nonedge dot +0.00225 (not found).
- G_p(C7) rank-7 classification is verified at the consequence/exact-example level;
  full independent formal re-proof of the equality-case argument remains w1's text;
  sub-theta G_p(C7) needs rank>=8 d=2 or d>=3 (open).
