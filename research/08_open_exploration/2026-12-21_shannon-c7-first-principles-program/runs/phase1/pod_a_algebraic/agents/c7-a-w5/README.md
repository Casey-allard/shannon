# c7-a-w5 — Phase 1: independent verification / certification support for Pod A targets

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-1 task:** task-54.
**Write scope:** `runs/phase1/pod_a_algebraic/agents/c7-a-w5/` only.
**Status:** FINAL checkpoint (all requested independent verification receipts captured).

Ground truth unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No finite-level value is claimed as a Theta bound.

---

## 0. One-screen results

1. **Exact clique-cover number of C7^3: `bar_chi(C7^3) = 49`** — independently proved in
   `scripts/clique_cover_c73.py` / `outputs/clique_cover_c73.json`:
   - lower bound `>=49`: every clique/box in C7^3 meets at most 2 of the 7 z-slices;
     each slice is C7^2 requiring `bar_chi(C7^2)=14` cliques; counting incidences
     `7*14 <= 2m` gives `m>=49`. `bar_chi(C7^2)=14` re-proved by exact MILP (LP 12.25).
   - upper bound `<=49`: explicit 49-box cover from a 2-dimensional `F_7`-subspace
     `H <= Z_7^3` (one of 8 covering subspaces among 57 tested): `H+{0,1}^3 = Z_7^3`
     (all 343 vertices covered; every box verified a clique). Explicit coordinates in
     `outputs/clique_cover_c73.json`.
   - independent agreement: w1 Phase-1 outputs also report `m3=49` with a cover; our
     `recheck_phase1_peers.py` re-verifies w1's cover from its coordinates.
2. **Block-simplex lift for C7^4: explicit exact rank-146 strict Gram ⇒
   `r_+(C7^4) <= 146`, `Phi_Box(C7^4) <= 147`** (`scripts/block_simplex_lift_c74.py` ->
   `outputs/block_simplex_lift_c74.json`, `block_simplex_lift_c74_W.npy`).
   Construction: r=49 cliques partitioning C7^3, regular-heptagon rank-2 base for C7
   (`eps=-cos(4pi/7)=0.222520934`), regular simplex in R^{48}, dim `2*49+48=146`.
   Integer-scaled `W` (2401×146, scale 1e7):
   - exact integer check over **all 2,785,160 unordered non-edges** of C7^4:
     `max_nonedge_dot = -189,600,399,171 < 0`, min `-72,796,357,422,373`; diagonal positive;
   - `rank_Q(W)=146` certified by rank mod `1000000007` and mod `1000000009` =146
     (columns upper-bound 146).
   - fourth root `147^(1/4)=3.482004545 > vartheta(C7)=3.317667207` → **does not beat
     theta**; target `r_+(C7^4)<=120` (`121^(1/4)=sqrt(11)=3.31662479`) is not reached.
   - independent agreement: w1's `witness_C7_4_rank146.npy` (scale 1e4) is separately
     rechecked over all non-edges and modular ranks (see §4).
   - The block-simplex lift **formula itself is prior art** (Stage-18 Thm G4B.1);
     Phase-1 new/verified content is the exact `m3=49`, the explicit C7^4 instance,
     and the exact integer rank/sign certificate. Stage 18 only had `bar_chi(C7^3)>=49`
     and no explicit C7^4 bound.
3. **`G_p` candidates from w4 verified; no candidate `G_p(C7)<theta` found.**
   - exact clique `d=2` representation `N_7` (14×14 integer): `N_7 vv=I_2`, non-edge
     blocks zero, `N_7^2=2N_7`, trace14, rank7, **exact singular values 2 (×7), 0 (×7)**.
     Hence exact `G_p(C7) <= (7/2)*2^p` for every p>0, with rigorous rational intervals
     from 90-bit integer nth roots. At p=1/200 lower bound **3.51215111978326 > θ**;
     all 11 tested p values lie above θ (`1/200..19/20`).
   - w4 `block-circulant d=2 p=.005` candidate: reconstructed matrix is structurally a
     d-representation (diag err 0, nonedge err 0) and equals `N_7` up to **9.62e-12** →
     same exact bound. w4 `weighted_cliques p=.005` best rounds exactly to a 0-1
     perfect-matching matrix with `M^2=2M` and eigenvalues 2×7,0×7 → same singular
     spectrum/bound. w4 `global_scan d2 best` value 3.5126368788 (rank7 to machine
     precision, s.v. [2.2123,2.1288,2.0290,2.0175,2.0113,2.0030,2.00004, 7×~1e-16])
     is a numerical candidate above θ, not an exact certificate. w4 `diffev_gp`
     values 7.30 / 8.19 / 10.42 at p=.05/.2/.5; seeded basin no improvement.
   - independent structured search (`scripts/gp_verify_and_search.py`):
     block-circulant d=2 best matches `(7/2)2^p` at p=.005..0.5 (never beats);
     block-circulant d=3 best 4.6748 at p=.005 (all above θ); random LP vertices in
     the d=2 PSD weighted-clique-cover polytope (120 vertices) never beat the clique
     bound; no value below θ. Best rigorous upper bound remains `(7/2)2^p -> 3.5` as p→0.
4. **Prior-art status**: `Theta_Box` and the block-simplex lift are **prior art** from
   Stage-18 / Stage-27, not new. Exact citations and separation from Phase-1 new work
   are in §3.

---

## 1. Receipts / artifacts

| script | output | purpose |
|---|---|---|
| `scripts/clique_cover_c73.py` | `outputs/clique_cover_c73.json`, `.log` | exact `bar_chi(C7^2)=14`, `bar_chi(C7^3)=49` lower bound + explicit 49-box subspace cover |
| `scripts/block_simplex_lift_c74.py` | `outputs/block_simplex_lift_c74.json`, `.log`, `..._W.npy` | explicit rank-146 strict Gram for C7^4; exact integer sign check over 2,785,160 non-edges; rank_Q=146 mod-prime certificate |
| `scripts/gp_verify_and_search.py` | `outputs/gp_verify_and_search.json`, `.log` | exact N_7 singular values/rational intervals, w4 candidate structural+spectral rechecks, independent structured d=2/3 search |
| `scripts/recheck_phase1_peers.py` | `outputs/recheck_phase1_peers.json`, `.log` | read-only recheck of w1 cover/witness/truncations, w2, w4, lead outputs |

Commands (from this directory):
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py --out outputs/<name>.json`
(script-specific --out paths as above; deterministic; no writes outside this directory).

## 2. Key exact checks in detail

### 2.1 C7^3 clique cover
- `bar_chi(C7^2)=14`: MILP optimal (HiGHS status 0, LP relaxation 12.25).
- `bar_chi(C7^3) >= ceil(7*14/2)=49`: each box has z-coordinate in {a_z,a_z+1}; a clique
  lies in a box; each slice needs >=14 cliques.
- Explicit cover from subspace `H = span_F7{(1,0,?),(0,1,?)}` (lexicographically first
  covering subspace; 8 of 57 2D subspaces cover): 49 boxes, `H+{0,1}^3=Z_7^3`.
- `outputs/clique_cover_c73.json` also records `chosen_box_coords` and `all_covered`.

### 2.2 C7^4 lift
- `alpha^2=1-beta^2`, `beta^2 = 0.5 * eps/(1+eps)=0.091009048506` < `alpha^2 eps`;
  within-block nonedges negative; between-block simplex offdiag `−beta^2/48<0`.
- Integer W (2401×146, entries up to ~1e7): exact sign check all unordered nonedges
  `max=-189,600,399,171`; diag positive; rank mod two 1e9 primes =146 = #columns ⇒
  rank_Q=146 exactly (no rational rank computation needed).
- `Phi_Box(C7^4) <= 1 + r_+ <= 147`; `147^(1/4)=3.482004545 > theta`; no Theta beat.

### 2.3 G_p exact certificate
- Definition: M d-representation of C7 iff `M in C^{7d x 7d}`, `M_vv=I_d`, `M_uv=0_d`
  for ordered non-edges; `G_p=inf ||M||_p^p/d`.
- `N_7` from cliques `P_i={(i,0),(i+1,1)}`: exact 14×14 integer matrix. Checked:
  symmetric, diag blocks I2, nonedge blocks zero, `N^2=2N`, trace14, rank7 →
  singular values exactly 2×7, 0×7 → `||N||_p^p/2 = 7*2^p/2=(7/2)2^p`.
- Rigorous rational intervals for p=r/s in `{1/200,...,19/20}` via integer nth roots
  of `(7/2)^s 2^r`; lower endpoints all `>=3.512151 > θ`; full table in
  `outputs/gp_verify_and_search.json` (`clique_witness_exact.p_intervals`).
- w4 clique upper values match our intervals to `8.9e-16`.
- All w4 numerical candidates (block-circulant, weighted-cliques, global scan,
  seeded basin, diffev, d4 weighted) have values above θ; none is below 3.5 except
  approaching 3.5 from above as p→0.

## 3. Prior-art audit (Stage-27 / Stage-18) — what is prior vs new

**Prior art (read directly):**
- **Stage-18, `round4/geometry_r4b.md` (2026-12-??):**
  - Defines strict vector coloring / PSD box-secant `Phi_Box`; states Theorem G4B.1
    (Block-Simplex Lift): `d_svc(overline{G boxtimes H})+1 <= bar_chi(H)(d_svc(overline G)+1)`
    with proof; corollary covering H by cliques.
  - `Phi_Box(C7)=3 < theta`; `Phi_Box(C7^2) <= 11 < 11.006916=theta^2` (49×10 strict
    vector coloring, 980/980 non-edges negative, integer-rounded ×100 max dot -75).
  - `bar_chi(C7^2)=14` exact MILP; `bar_chi(C7^3) >= 49` only (lower bound); explicit
    analytic `V_41` (343×41) gives `Phi_Box(C7^3) <= 42 < 42.875=bar_chi_f^3`, all
    54,194 non-edges negative (max_int -1,307,446).
  - Searches at k=40..35 for C7^3 stalled with positive edges; no strict vector coloring
    below rank 36 found; no C7^4 construction or exact `bar_chi(C7^3)` recorded.
  - Negative closure theorems Stage-18 UB Lean: integer operator-norm regularization
    `Thm 3B.1`, blow-up fractionalization, measure-coloring `Thm 4B.1-4B.3`; these
    do not apply to the true multi-power asymptotic limit.
- **Stage-27, `round1_proposals/spectrum_proposals.md` §3 (2026-12-??):**
  - Defines `Theta_Box(G)=liminf_n Phi_Box(G^{boxtimes n})^{1/n}`; chain
    `Theta <= Theta_Z2 <= Theta_Box`; Theorem 3.1 exact identity
    `Phi_Box(G)=1+rank_+^neg(G) >= ind_Z2(Box(complement G))+2 >= alpha(G)`, PSD
    essential, Law-4 continuous-torus equivalence (`K_{7m/2m}` blow-ups);
    Theorem 3.2 circulant-vs-symmetry-breaking ranks `24 -> 14 -> 10` on C7^2 and
    Factorized-Bundle Haemers Wall `>=H_f^R(C7)=3.5>theta`.
  - Explicitly states the multi-power asymptotic limit and non-factorized tropical
    compression as **open**; kill-switch targets `Phi_Box(C7^3)<=36` or `H7^2<121.15`;
    no proof of `Theta_Box(C7)<theta`.
  - Stage-18/27 `Theta_Box` is therefore **prior art**, not a new Phase-0/1 candidate.

**Phase-1 new / independently verified here (not prior):**
- exact `bar_chi(C7^3)=49` (previous record only `>=49`) with explicit 49-box
  subspace cover and independent w1 agreement;
- explicit exact rank-146 integer strict Gram for `C7^4` proving
  `r_+(C7^4)<=146` / `Phi_Box(C7^4)<=147` (Stage-18 had no C7^4 number), exact
  sign checks over all 2,785,160 non-edges and rank mod-prime certificate;
  failure of w1 rank-120 truncation/optimization to reach strict feasibility (their
  logs + our read-only check);
- exact `G_p` clique representation certificate & structured d=2,3 searches
  (Phase-1 verification of w4's Phase-0 `G_p`; no candidate below θ);
- no new Theta bound; certified corridor unchanged.

## 4. Sibling recheck status (read-only)

`outputs/recheck_phase1_peers.json` / `.log` (w1..w4 + lead; read-only, no sibling
writes): all checked items PASS.
- w1: cover `m3=49` re-verified from its 49 chosen box coordinates (covers all 343,
  all boxes cliques); `witness_C7_4_rank146.npy` (int32, shape 2401x146) rechecked
  over all **2,785,160 unordered non-edges**: `max_nonedge_dot = -1 < 0`, min
  `-90,099,952`, diag min `99,993,674`, rank mod 1e9+7 and 1e9+9 =146; lifted json
  consistent. Truncated candidates all have positive non-edges:
  `opt_V_C7_4_k120.npy` max `+5.72e-6` (not strict); `trunc_V...k110/k115/k120/k128`
  max `+526.9/+545.8/+572.5/+469.0` (not strict).
- w2: d=2 clique cover 14; d=3 MILP timed out (status1, no claim); symmetric wreath
  floors rank 16/74/448 for n=2/3/4 (wreath-invariant class only) and sign-flip bounds;
  no strict candidate; prior-art audit file present (12 files).
- w3: no Phase-1 outputs present at finalization checkpoint (recorded honestly).
- w4: all G_p upper bounds above theta (min upper search best 3.512151119783175);
  seeded-basin any_improved=false; diffev p=.05/.2/.5 values 7.3032/8.1863/10.4175;
  clique_rep q=7 verified independently above.
- lead: clique heuristic 59 (superseded by exact 49); G_p d2 general search best
  equals the clique bound >theta at every tested p.

## 5. Missing lemma / blockers

- `C7^4` target `r_+(C7^4)<=120` remains open: block-simplex lift gives 146 (prior
  Stage-18 bound formula; now explicit integer certificate). A non-factorized
  projective/tropical compression or a smaller-rank strict coloring is needed.
- `G_p(C7) < theta` remains open/not found: best rigorous upper bound is
  `(7/2)2^p` (→3.5 as p→0); need `G_p>=H_f` proof or an explicit d-representation
  with `||M||_p^p/d < theta`. Small d=2,3 structured families do not beat the clique
  witness.
- `Theta_Box(C7)<theta` still requires the missing all-n power law / non-factorized
  compression (Stage-27 Open Lemma), not changed by this finite-level work.
