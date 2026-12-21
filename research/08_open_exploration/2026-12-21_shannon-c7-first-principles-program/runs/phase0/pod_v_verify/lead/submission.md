# c7-pod-v submission — Pod V lead

**Status:** phase-0 audit complete. **No complete solution of Theta(C7) accepted; corridor unchanged.**
Headcount 6 (`c7-pod-v` + `c7-v-w1..w5`); task-51; tree-6be26c8968d658d3.

Deliverables (in `pod_v_verify/`): `CLAIM_LEDGER.md/json` (95 entries), `VERIFICATION.md`,
`ROSTER.json`, `POD_REPORT.md/json`; six member dirs with README/submission/scripts/outputs.

## Exact receipts produced by lead
1. `scripts/pod_v_harness.py` → `outputs/calibration_receipt.json` (`ALL_EXACT_SELFTESTS_PASSED`).
   Exact stdlib arithmetic: alpha(C5)=2, alpha(C7)=3, alpha(C7bar)=2, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7;
   C5^2 5-code and C5^4 nonlinear keyed-flat 25-code zero-conflict; G27 = SRG(27,10,1,5):
   alpha=6, omega=3, rank_Q(I-A)=7 → `6 <= Theta(G27) <= 7 < 9 = vartheta(G27)`;
   exact 200-bit brackets for sqrt5 and vartheta(C7) = root in (3,4) of `x^3+7x^2-49x+49`;
   W32.3 window; self-tested candidate screen.
2. `scripts/check_pod_l_constants.py` → `outputs/pod_l_constants_audit.json` (`PASS`).
   Cubic irreducible, discriminant 153664, roots isolated in (-12,-11), (1,2), (3,4);
   non-Perron conjugate |σ(θ)|>11>θ; exact floor(θ^d) for d<=10 = 3,11,36,121,401,1333,4424,14677,48696,161557.
3. `scripts/check_msquad47.py` → `outputs/msquad47_counterexample.json`.
   Exact refutation of MS-QUAD-47 on strong-product submultiplicativity L3: q(C5)=3/7, q(C7)=61/201,
   q(C7bar)=61/140, q(C5[Kbar_2])=1/4 (1023 supports, 0 singular), phi(G)=4, 20-point independent
   set in G boxtimes G gives phi(G^2)>=20>16=phi(G)^2 (violation factor >=5/4).
4. `scripts/archive_fts.py` → `outputs/prior_art_scan.txt`, `prior_art_scan_gp.txt`.

## Programme-level correction (PV-CORR-WC5-01)

Root-requested audit (also found independently by Pod S w1): the inherited Step-19/Step-21 claim that a strict weighted-C5 gap `C(C5,P)<lambda(C5,P)` implies `Theta(C7)<theta` is **reversed / not established**. Primary Step-19 lines: `STEP19_BLACKBOARD_SYNTHESIS.md:56` `Theta(C7)^5 >= Theta_w(H6)` (lower bound on Theta(C7)); `:132-133` / `r3_dual_prover.md:53-54` `Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q)` (weighted-pentagon objects only). Wrong lines: `STEP21_SYNTHESIS.md:77,91` (Bridge A 89-93), `spectral_synth/README.md:120`, W-01 README:103, original DIAGNOSIS 68-70 (root corrected 13:06). A strict weighted-C5 gap yields only `Theta_w(C5[q])<theta_w(C5[q])`, not a C7 bound, without a NEW reduction. Pod S S0 and Pod E weighted-C5 track relabelled **not-a-proof-route**; Pod E TRMI(1/8), EOH(9/20,1/2), C1/SP/G2 calibrations unaffected. Exact-line receipt: `outputs/weighted_c5_reduction_audit.md`/`.json`.

## Audit outcome
89 worker-audited candidate entries + 11 lead-curated entries = 100 ledger entries, 0 solution claims.
Canonical classes: PROVED_FRAGMENT=18, VALID_FRAGMENT=23, CONDITIONAL=20, PRIOR_ART=15, REFUTED=14,
OVERCLAIM=8, MIXED=2 (final numbers in `CLAIM_LEDGER.json.summary.by_verdict_class`).
Every pod was audited independently; missing root docs at snapshot are recorded honestly in `POD_REPORT.json`.
See `../VERIFICATION.md` for methods, receipts and root-failure taxonomy and §8 for the live fragments.'
