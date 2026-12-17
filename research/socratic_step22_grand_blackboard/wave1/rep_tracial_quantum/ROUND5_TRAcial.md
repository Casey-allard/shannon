# ROUND 5 — SCS n=4 value 121.5245 is NOT a valid bound; the point is infeasible

**Seat:** rep_tracial_quantum · **Time:** 2026-12-16 18:47 ET · **Seat dir:** wave1/rep_tracial_quantum/
**Question:** SCS returned Tracial_NC(C7^4) = 121.524532 > theta^4 = 121.1521932. Verify x, diagnose, rerun tighter.

## 0. Answer in one line

**The SCS (eps=1e-4) point is NOT feasible**: 22/38 PSD blocks have negative eigenvalues (global min
-3.2845e-4), min rho2 = -2.481e-5, equality residual 6.56e-8. Its objective 121.5245 is therefore an
invalid (slightly infeasible) SCS iterate at its eps=1e-4 tolerance, NOT an upper bound and NOT evidence
that Tracial_NC(C7^4) > theta^4. **No valid n=4 value is in hand yet.** Tight warm-started SCS
(eps=1e-5) and the original CLARABEL (1:34 h) are both still running.

## 1. Verification of the saved SCS x (r5_verify_scs_x.py)

x = r4_scs_n4_x.npy, shape (3192,); objective 7^4 x0 = 121.52453243006771 (x0 = 0.0506141326).

| check | value |
|---|---:|
| max equality residual (31 eqs) | 6.558e-8 |
| min rho2 (30 nonneg vars) | -2.481e-5 |
| # blocks with min eig < -1e-8 (of 38) | **22** |
| global block min eig | **-3.2845e-4** (block 19 = L, lambda=1, m=36) |
| next worst | L lam4 m20 -1.597e-4; M lam4 m19 -9.04e-5; M lam1 m31 -9.08e-5; L lam3 m15 -8.34e-5 |
| Gamma (2-point moment matrix, NOT in our SDP) eigmin | -3.73e-4 (513 neg eigs) |

So x is infeasible at the 1e-4 level: block eigenvalues are negative in 22 of 38 blocks, rho2 has
negative entries. 121.5245 > theta^4 = 121.1521932 by 0.3723 (0.307 %) is exactly what a slightly
infeasible point can give when it pushes rho1 up. It cannot and must not be quoted as a bound.

## 2. Diagnosis: SCS tolerance artifact, not a svec/scaling bug

- **Ordering is right.** SCS uses row-major upper-triangle svec (checked from cvxpy SCS problem data:
  variable order [X00,X01,X02,X11,X12,X22], off-diag sqrt(2)). We permute the Clarabel-order block rows
  AND bconst per block (scs_order_perm(m)) to the SCS order. The same code on n=3 gives SCS
  35.24327 vs exact 35.24365 at eps=1e-5 (3350 iters, 35 s) - convention validated.
- The n=4 violations (eigs -3.3e-4, rho2 -2.5e-5, eq 6.6e-8) are of the same order as
  eps_abs=eps_rel=1e-4, no larger -> SCS stopped as "solved" on its scaled residual criterion while
  slightly infeasible. No sign of a scaling or permutation bug.
- SCS's "solved" status is not a feasibility certificate; our post-hoc check shows infeasibility.
- (RETRACTED in ROUND7: no Tracial_NC<=theta^n theorem exists in the record; the ceiling was only observed for n<=3. My Round-5 sentence claiming it was recorded in Stage29 was wrong. theta^4 = 121.1521932.)

## 3. Rerun tighter (running) and CLARABEL status

- **Tight SCS**: r5_scs_tight.py, warm-started from the eps=1e-4 x, eps_abs=eps_rel=1e-5,
  max_iters=40000, OMP=4. Started 18:42, **PID 1343045**, log r5_scs_tight.log (still in solve at 18:47;
  `5 min elapsed). On completion writes r5_scs_tight_x.npy, r5_scs_tight_y.npy (dual saved),
  r5_scs_tight_result.json, and prints block min eig / eq residual / min rho2.
- **CLARABEL** (original, PID 1034847): still running, elapsed 1:34:05, 13h22 CPU, 852% CPU, 15.8 GB;
  log r3_n4_run.log unchanged ("blocks built 25.6s"), no r3_n4_result.json yet. Left running.
- No new runs beyond the tight SCS asked for. Earlier diagnostic (Round 4): setup 45 s, per-iteration
  multi-minute (faer LDL), so CLARABEL is slow but alive.

## 4. Bottom line for the board

- **Is the SCS point feasible? NO** (22 blocks negative; min eig -3.28e-4; min rho2 -2.48e-5).
- **Is Tracial_NC(C7^4) below theta^4?** Not yet established by a computed certificate; theta^4 is an
  upper bound and the true value is expected (n=1..3 extrapolation root 3.301-3.304, TN4 `118.8-119.1)
  to be 2-2.4 BELOW theta^4. We must wait for the tight SCS / CLARABEL to read the number.
- Next: read r5_scs_tight_result.json (feasibility check printed); if feasible x with val < theta^4
  quote value and gap; also check dual y for an upper-bound certificate. Otherwise rely on CLARABEL.

## 5. Files this round
r5_verify_scs_x.py (verification), r5_gamma_check.py, r5_scs_tight.py (+ logs, results when done);
prior: r4_scs_n4_x.npy, r4_scs_n4_result.json.
