# OPERATION C₇ CRASH — PHASE 4: K2 RESCUE + THE ALL-N HALF + θ-RANK FALLBACK

**Opened:** 2026-12-16 ~23:15 ET · **Anchor:** origin/main 8600bba · Goal: execute the Phase-3 recommendation.

## Live
- The corrected **K2 SOS** (degree-8, sign-flip-symmetric) is running again WITHOUT -W error: PID 2589603, log /tmp/m1-global-cert/k2_060_scs_fixed2.log. It died earlier only because cvxpy's inaccurate-solution warning was raised under -W error. This is the n=2 global-optimality gate.
- Phase-3 status: n=2 global opt proved only at s=u1; DNN frozen θ⁻², K1 fails, KKT diagonal shift fails; candidate is global search best. LC: exact identity; Φ_n≥0/Θ_n≥0 sufficient; n=1 proved, n=2 conditional exact, no counterexamples; P1 n=5 strict local min, n=6 KKT. T6 negative (bias dead). tau(2)=3 restored; tau=(2,3,≥3,≥3); A41-1 margin ~6× but not closed; L2 ladder→θ.
- Phase 3 red-team corrections: conditional Θ≤3.31011 (c=.14164), 3.30725 (c=.181535); DNN gap structural; u1 face 24-dim.

## Phase 4 assignments
1. **K2 rescue (m1-global-cert)**: monitor PID 2589603; harvest value/x; verify K2 bound vs m₂(.60)=.093257070168; if it closes, record certificate; if SCS stops short, try CLARABEL / K2 at .56,.58 / refine; if it fails, extract the dual obstruction.
2. **All-n half (m1-lc)**: continue proof of Φ_n≥0 / Θ_n≥0 (LC) and/or P1; T-LC-5; look for counterexample. Any proof closes a named obligation.
3. **θ-rank fallback (theta-rank)**: close A41-1 (C7⁴ full 1161×1161 Fourier Cholesky; ~1.5 CPU-h) and/or compute τ(3) representation-reduced level-3 C7³; also NT-4 type-Lasserre n=5.
4. **Red team (phase3-redteam)**: audit K2 result/verification and new claims, catch errors.
5. **Wild fallback (wild-fallback)**: keep a small fresh-mechanism search; if K2 fails, list next best.
