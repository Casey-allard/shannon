# c7-pod-a (lead) — Phase 1

**Task:** shared task-54 (`solve-p1-a`), tree-6be26c8968d658d3.
**Scope:** pod coordination; clique-cover / block-simplex analysis; G_p
multistart search and spectral-relaxation diagnostics; integration.

## Results contributed by lead

1. **Clique cover C₇³ / block-simplex analysis.** Lead's set-cover MILP gave
   `\barχ(C₇²)=14` optimal and C₇³ incumbent 56 (120 s); randomized
   greedy/local search gave 59 (not competitive). w1/w5 then proved
   `\barχ(C₇³)=49` exact (slice counting lower bound + explicit 49-box
   cover). Lead independently verified w1's integer rank-146 C₇⁴ witness
   `witness_C7_4_rank146.npy`: 2401×146 int, positive diagonal (min
   99,993,674), ALL 2,785,160 unordered non-edges negative (max −1, min
   −90,099,952), rank 146 by float SVD and mod 1000000007. Hence
   `r_+(C₇⁴) ≤ 146`, `Φ_box(C₇⁴) ≤ 147 < ...` root `3.4820 > θ`.
2. **G_p general d=2 multistart search.** `scripts/gp_d2_search.py`:
   56-parameter real d=2 block representations (7 cyclic edges × two 2×2
   blocks; diag I₂, non-edges zero), analytic SVD gradient, 61 starts per p
   (witness + perturbed witness + random), p∈{0.005,0.01,0.02,0.05,0.1,0.2,
   0.3,0.5}. Best value at every p equals the clique witness `3.5·2^p`
   exactly (3.512151, 3.524344, 3.548858, 3.623427, 3.751207, 4.020444,
   4.309005, 4.949749) — no dip below θ. Output
   `outputs/gp_d2_general_search.json`.
3. **G_p spectral-relaxation diagnostic.** `scripts/gp_spectral_relax.py`:
   minimize `Σσ_i^p/d` over nonnegative singular-value vectors using only
   (i) trace `Σσ=7d`, (ii) Fan product of top `3d` singular values ≥1,
   (iii) rank ≥ `7d/2`, (iv) optional PSD cap `σ≤3`. Results
   (`outputs/gp_spectral_relax.json`) show the general relaxation admits
   values below θ at d=2 for p∈[.05,.2], so trace/Fan/rank alone cannot
   prove `G_p≥θ`; block structure is essential. (SLSQP nonconvex minima;
   diagnostic only, not a rigorous lower bound.)
4. **Doc integration:** `PHASE1_RESULTS.md`, `PHASE1_BLOCKER.md`,
   `PHASE1_LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, including the
   Pod V correction of w4's invalid G_p counterexample and w3's late
   deliverables.

Run: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.
