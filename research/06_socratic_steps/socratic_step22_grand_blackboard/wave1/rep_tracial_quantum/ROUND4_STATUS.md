# Round 4 status — rep_tracial_quantum (n=4 CLARABEL diagnosis)

**Time:** 2026-12-16 17:54 ET. **Context:** n=4 reduced Tracial_NC SDP (nvar 3,192; 38 blocks; svec 20,072).
Original solver: PID 1034847, still running, 40:54 elapsed, 5h07 CPU, `750% CPU, 15.8 GB RSS.
Log: r3_n4_run.log (still only "blocks built 25.6s").

## Diagnosis (what is it doing?)

- **Alive and computing, inside an interior-point iteration.** Two sudo-gdb stack samples (17:45, 17:50):
  main thread in `faer::sparse::linalg::cholesky::supernodal::factorize_supernodal_numeric_ldlt`
  <- `FaerDirectLDLSolver::refactor` <- `DirectLDLKKTSolver::update` <- `DefaultKKTSystem::update`.
  So the bottleneck is Clarabel's numerical LDL factorisation of its KKT matrix (faer supernodal,
  default direct solver), not stalls/IO.
- **Setup is negligible.** A diagnostic rerun (r4_n4_diag.py, OMP=2, killed after measurement,
  r4_n4_diag.log) timed: orbit_data 3.9 s, build_blocks 30.1 s, vstack 0.1 s, csc 1.5 s (nnz 63,763,667),
  solver created (incl. symbolic setup) 45.2 s. Everything else is inside solve().
- **Per-iteration cost is minutes.** The diagnostic (max_iter=2, verbose) printed the settings header
  but NO iteration line after `6.5 min elapsed (`5.7 min of solve; under CPU contention with the
  original, load average 27). For reference, n=3 with the same code took 21 iterations in 3.4 s
  verbose (0.16 s/iter at svec 2,814). n=4 has 7.1x the svec dimension and 52x the A nonzeros.
- **Interpretation:** the 40 min is consistent with roughly 5-15 factors/iterations (n=3 needed 21),
  so the original is plausibly past halfway but NOT clearly near termination. ETA uncertain:
  order 20-90 more minutes. No signal that it is stuck (CPU steady 750%, memory flat).

## Speedups tried / available

1. **SCS fallback — validated at n=3, launched at n=4.** SCS uses row-major upper-triangle svec
   (cvxpy order); I permute the Clarabel-order block rows and bconst accordingly
   (perm = scs_order_perm(m); verified against cvxpy SCS data). n=3 SCS: 35.24327 (eps 1e-5,
   3350 iters, 35 s) — correct. n=4 SCS launched 17:53 (PID 1169425, after freeing the diagnostic's
   15.6 GB): r4_scs_n4_run.py, logs r4_scs_n4_run.log / r4_scs_n4.log, eps 1e-4, max_iters 30000.
   A_nnz 52x larger than n=3 -> `0.5 s/iter guess; may give an approximate n=4 value in `30-60 min.
   Result files: r4_scs_n4_result.json, r4_scs_n4_x.npy.
2. **Looser tolerance**: n=3 verbose shows the last 4 iterations (18->21) refine gap 2.7e-8 -> 2.3e-11;
   tol 1e-5 would stop around iter 14-15 of 21 (`30% fewer iterations). Not tried at n=4 (same setup cost).
3. **Warm start:** Clarabel v0.11.1 has no warm-start API (default settings only). Equilibration on
   by default (no change). Block-splitting not attempted (would need a new formulation).
4. No change made to the original CLARABEL job: it is still running (not killed); we propose to leave it.

## Bottom line

- Expected? Yes: it is in the expected place (faer numerical LDL inside IPM), just multi-minute per
  iteration at this size; not stuck.
- Likely to finish? Plausibly but no guarantee; 40 min done, ETA maybe 20-90 min more.
- Original left running. SCS fallback running in parallel (4 OMP threads) as an alternative approximate route.
- All files in this seat dir: r4_n4_diag.py/.log, r4_scs_n3_test.py, r4_scs_n4_run.py + logs.
