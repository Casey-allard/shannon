# Track M — multi-frame unions and higher powers over the C23 vertex sets (Step 19)

All numbers are in `RESULTS.json` (rebuilt by `m_collect_results.py`; `logs/finalize.sh` re-runs every check).
Graph: C_7^5 on Z_7^5, u~v iff every coordinate has cyclic distance <= 1. CPU only, at most about 24 threads.

How the bounds are certified:
- Every theta interval is a certificate pair. The upper bound comes from dual edge multipliers z with
  theta <= lambda_max(J+Z). The lower bound comes from a PSD matrix with exactly zero edge entries, normalised.
- The solver is `m_theta_admm.py`: Wen-Goldfarb-Yin dual ADMM, with the primal side polished by a low-rank
  Gauss-Newton step. The optimal X has rank about 7.
- Every certificate was re-checked by `v_cert_check.py`, which shares no code with the solver. It builds its own
  graph and components, uses scipy's `evr` eigensolver, and confirms each bound with a Cholesky factorisation.
- Every independent set was re-checked by `v_power_check.py` (exact multilinear neighbourhood count) and
  `v_mis_check.py`. Neither shares code with the search.
- alpha = 367 "OPT" means CP-SAT proved optimality. The 367-sets themselves are independently verified; the
  optimality proofs are CP-SAT's alone.

## 0. Frame structure
- **No frame map exists.**
  - X_tandon is not an Aut(C_7^5)-image of I_tandon: |Stab(I)| = 1 but |Stab(X)| = 5.
  - X_tandon is not even an AGL_5(F_7)-image of I_tandon: the sorted |Fourier|^2 spectra differ by up to 880.
  - The Dual-Bohr affine map phi sends I to a set with 347 internal edges, which overlaps X in only 147 points.
  - T = Y_X Y_I^{-1} has order 42 mod 7.
  - The box B(T^k Y_I) gives alpha >= 365 for k = 0 and >= 364 for k = 1, with 58,818 edges in both cases.
  - For k = 2..5 the box gives only 282 / 275 / 275 / 278 (CP-SAT, 600 s), with 67.5k–70.4k edges.
  - So **T does not iterate into further good frames.**
- **Ports are frame flips.** Take every Aut-image of I or X that differs from the current union in at most k
  points (k = 1..4), and iterate.
  - The closure is exactly **G_712 = G_710 plus the two (2,1)-bridges**: 12 distinct 367-frames, and no vertex
    outside a frame.
  - Some frames are almost the same set: Aut-images of I share 365 points with X.
  - The greedy max-overlap series U_K (K = 3..8, sizes 704..710) stays inside G_712.

## 1. M1 — recovered numbers (all have alpha = 367 OPT)
| graph | n | theta certified (checked) | theta^(1/5) |
|---|---|---|---|
| I ∪ X (= U_2) | 702 | [366.99999832, 367.00022] (exactly 367: bipartite with perfect matching, plus 32 K1) | 3.257866 |
| **G_710** | 710 | **[368.510471, 368.511005]** | 3.260544 |
| **G_712** (closure) | 712 | **[368.889936, 368.890434]** | 3.261215 |
| G_bridge900 | 900 | [368.889936*, 368.910743]; SCS-dual certificate tightens the UB to 368.901440 (computed in numpy, not run through v_cert_check) | ≤ 3.261235 |
| g3frame | 1037 | [368.510471*, 368.581266] | ≤ 3.260669 |
| Step-18 PART 3 union 0 / 1 | 1029 / 1051 | [368.510471*, 368.570835] / [368.510471*, 368.544651] | ≤ 3.26065 |
| union 2 / 3 | 1047 / 1035 | [368.510471*, 368.533563] / running (`theta/part3_union_3`) | ≤ 3.260584 |

\* The lower bound is raised by monotonicity, because G_710 or G_712 is an induced subgraph.

Corrections and comparisons:
- **Step 18's "primal" values for G_710 (368.5398) and G_bridge900 (368.9432) exceed the certified upper bounds
  here. They were SCS overshoots, not lower bounds.**
- The third frames of PART 3 add at most +0.06 to theta(G_710). The four unions' theta are 368.51–368.57, which
  recovers the missing Step-18 numbers. Step 18's own figure was SCS-only (UB 368.6363 on G_710).
- Second solver and formulation: SCS on the Lovász dual SDP (`m1_scs_dual.py`). Its numpy-certified intervals
  contain ours:
  - G_710: [368.4370, 368.5155], status optimal, t = 368.5121.
  - G_712: [368.7261, 368.8982], t = 368.8960.
  - The other graphs are running (`m1/scs_dual_b.json`).
- An SCS primal-formulation attempt returned an inaccurate result with useless certificates; it is kept in
  `logs/partial`.

## 2. M2 — K-frame unions (frames are Aut-images of I or X; ports = 0 by construction)
| K | ovl: n / theta | lowe (most independent new frame): n / theta | rand (null): n / theta |
|---|---|---|---|
| 2 | 702 / 367 | 702 / 367 | 702 / 367 |
| 3 | 704 / [367.3727, 367.3769] (solver log) | 1018 / [367.6883, 367.7366] | 1056 / [367.0000*, 367.0410] |
| 4 | 705 / ≤ theta(G_712) | 1331 / [367.69*, 367.864] (solver log; running) | 1395 / [367.066, 367.275] (solver log; running) |
| 5–8 | ≤ 368.8904 | 1642..2583 (running) | 1731..2698 (running) |

- alpha = 367 OPT for lowe at K = 3, 4, 5. The runs at K >= 6 were stopped for the thread budget and have not
  been re-run.
- **Whole frames barely move theta.** A random third frame adds at most 0.04, and the most independent frame adds
  0.74. The +1.5 of G_710 and +1.89 of G_712 come from the 8–10 frame-flip ports.
- theta(U_K) is monotone and must tend to theta(C_7)^5 = 401.94 once the frames cover Z_7^5. Its growth is
  coverage, not capacity.

## 3. M3 — powers
- **Compression.**
  - Twin/module compression gives only the 32 isolated vertices (G_710 becomes 678 vertices plus one weight-32
    vertex).
  - G_678 is triangle-free; its fractional clique cover number is chi_f-bar = 339 (exact LP).
  - Exact decomposition: alpha(G_710^2) = 22,464 + alpha(G_678^2).
- **Lower bounds (all independently verified).**

  | | square | cube |
  |---|---|---|
  | baseR5 letter blocks, exact CP-SAT OPT | 134,753 | 49,496,015 |
  | 27-atom frame-refined quotient of G_712 (refines the letters) | **OPT 134,753** | 49,496,015 (2 h, FEASIBLE, bound 50.58M) |
  | ILS on G_710^2 (25 min) | no gain | — |
  | ILS on (G_712 ∪ lowe-frame)^2 (25 min) | no gain | — |
  | ILS on G_710^3 (358M vertices, 2.3 h+, still running) | — | no gain |

- **Certified upper bounds.** alpha(G_710^2) <= 135,703.7 and alpha(G_710^3) <= 50,039,286, from theta and the
  decomposition. Both are above the targets 135,093 and 49,652,700, so **nothing is excluded.** Neither theta nor
  chi_f-bar can separate the targets; only a non-theta bound (Track H) could.

## Interpretation
Over these vertex sets the fractional room is real: theta^(1/5) is 3.26054–3.26125, above C23. But every integer
object stays at the letter optimum.
- alpha = 367 on every union, up to 1,642 vertices.
- Squares are 134,753 = 367^2 + 64, also on the exact frame-refined quotient.
- Cubes are 49,496,015, giving per-5-dimension rates of 367.087 for the square and 367.161 for the cube.
- With the stage-36 fourth power (rate 367.218), an r_inf − c/m fit extrapolates to about 367.35 < 367.5485.

Multiplying frames does not help: without ports, theta hardly moves. The ports are exactly the frame-flip closure,
which saturates at 10 vertices. **I see no sign of capacity above 367.5485 per 5 dimensions here.**

## Still running at hand-back (background, nohup; logs under `logs/`)
- theta for part3 union 3: `logs/theta_m1_b2.log` → `theta/part3_union_3_*`.
- theta for lowe K4..K8 and rand K4..K8 (5400 s per graph): `logs/theta_m2_{lowe,rand}_b.log` → `theta_m2/`.
- SCS dual cross-check for g3frame and part3 unions 0–3: `logs/m1_scs_dual_b.log` → `m1/scs_dual_b.json`.
- Cube ILS on G_710^3: `m3/ils_g710_m3_s11.log`; stops by itself at 6 h.
- When the jobs finish, run `logs/finalize.sh`. It re-checks every certificate and rebuilds RESULTS.json.
