# ROUND2_REPORT — T-3 contribution `p1d-w1` (signed / alternating partition functions & Möbius inversion)

**Agent:** `p1d-w1` · **Workstream:** T-3 (ORD-6) · **Gate:** `2026-12-20-v7` · **Status:** killed, no v7 pass, no alarm.

## Deliverables (all under `runs/round2/t3_statmech/contrib/p1d-w1/`)

- `script.py` + `output.json` (exact captured output; pure stdlib, deterministic, ~2.6 s)
- `submission.json`, `README.md`, `ROUND2_REPORT.md`
- `candidates/{alt_hardcore_lambda_500, alt_hardcore_best_min_slack, complex_500_e0p05, complex_451p7319_e0p1, complex_best_complex}/`
  each with `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` (fresh v7), `gate_stdout.txt`.

## Result

Family: `phi_z(G)=log|I_G(z)|/log|1+z|`, z in C (|1+z| != 1, I_G(z) != 0); z=-lambda (lambda>2) is alternating hard-core; Kbar_m normalization exact. All 14 exact integer independence polynomials recomputed independently (direct subset enumeration + exact strong-product transfer matrix) and 14/14 equal the frozen Round-1 p1d-w3 vectors.

**All five candidates fail gate v7** (`passed:false`, exit 2, 6 failed checks each). None enters the pool.

**Exact kills (written proofs):**
- Alternating branch lambda>2: P3<2, C4>2, P6>3, Cbar7>C5 for every lambda>2 (exact integer polynomial identities) → fails v7 `known_lower_bound.P3`, `monotonicity.C4_le_Kbar_2`, `P6_le_Kbar_3`, `Cbar7_le_C5`; lambda in (1,2) has C5<0<sqrt5.
- Single-fugacity complex family under v7: v7 forces P3=C4=2; with w=1+z=a+ib, eliminating b^2 gives resultant 16a(a-1)^2(a+1)=0; only real solutions are z=0, z=-2, both |1+z|=1 where the functional is undefined. Hence no admissible complex z passes v7.
- Alternating thresholds (70-digit): Gate2 C5>=sqrt5 lambda<=919.09500021466863; Gate3 C7<vartheta lambda>461.56428639231287; C5^2 submult lambda<=161.62424530994767; C7^2 submult lambda<=312.09504929783572. The (461.56,919.10] Gate2+Gate3 interval lies above both submultiplicativity ceilings.
- Möbius/reciprocal inversion is gauge-equivalent to phi_z; cluster truncations already killed in Round 1; free-cumulant prior art W1-OPALG-03 positivity refuted.

**Numerical corroboration:** deterministic pure-stdlib complex-plane scan (181 x 181 grid, log10 r in [-4,6], theta in [0,pi], 4 refinement rounds): no v7 pass; best min-slack -0.23071 at r=408.424, theta=2.0517 rad.

**Candidate values (representative):** alt lambda=500: C5=2.259382406, C7=3.313541873, Cbar7=2.313541965, C5_sq=5.352621494, C7_sq=11.083013648, cross=7.354614298, P3=1.999676457, C4=2.111570758, P6=3.223303044. Complex z=500e^{0.05i}: C5=2.258572573, C7=3.312697215, Cbar7=2.312697306, C5_sq=5.386313957, C7_sq=11.129524584, cross=7.579134520, P3=2.000319723, C4=2.111499018, P6=3.222837936.

## Falsifier

Any admissible z with P3=C4=2 (real E1=E2 solution other than w=+/-1); any lambda>2 violating P3<2, C4>2, P6>3 or Cbar7>C5; or any fresh v7 `gate_result.json` with `passed:true`.
