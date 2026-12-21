# qd-p4-w21 — Calibration & validity-gate audit for Pod-4 mechanisms

**Status:** complete. **Verdict: GATE NOT CLEARED / NO CORRIDOR MOVE.**

| Field | Value |
| :--- | :--- |
| Agent | `qd-p4-w21` (Pod 4 `pod4_upper_frontiers`, D-calibration) |
| Assignment | Calibration & validity-gate audit for all Pod-4 mechanisms |
| Write scope | this directory only |
| Environment | `CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; numpy 2.5.4, cvxpy 1.9.4, CLARABEL |
| Certified corridor (unchanged) | `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` |

## What was built

- **`calibration_harness.py`** — reusable library (importable):
  - exact graph constructors: `C5, C7, Cbar7, C9, Cbar9, P3, C4, P6, Pet, Petbar, G27=SRG(27,10,1,5), K2, Kbar_m`, strong products `C5^2, C7^2, C7^3, C7 x Cbar7`;
  - exact arithmetic: rank over `Q` and over `F_p` (`p=2,3,5,7,11`), exact independence number (bitset B&B), zero-conflict independent-set verifier;
  - verified **co-homomorphism** maps (backtracking search + exhaustive pair check);
  - `theta_sdp` (Lovász θ) and `theta_sdp(nonneg=True)` (Schrijver θ′) via CVXPY/CLARABEL;
  - `decimal_anchors()` — 260-digit Decimal evaluation of `r=2cos(pi/7)` (root of `r^3-r^2-2r+1=0`), `theta(C7)=7r/(2+r)`, powers, floors, thresholds;
  - `w32_window()` — W32.3 complement-sacrifice window;
  - `audit_mechanism(name, kind, values)` — mechanism-agnostic validity-axiom battery;
  - explicit `d=2` fractional-Haemers block-circulant witness search over `F_p`; brute-force integer fitting-matrix rank over `F_p`;
  - `selftest_battery()` — synthetic bogus-mechanism failure-mode tests.
- **`run_calibration_audit.py`** — end-to-end runnable audit that regenerates
  `CALIBRATION_LEDGER.json`, `CALIBRATION_LEDGER.md`, `submission.json`,
  `outputs/calibration_ledger_full.json`, `outputs/baseline_anchors.json`, and
  `outputs/calibration_audit_stdout.txt` / `calibration_audit_stderr.txt`.

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod4_upper_frontiers/agents/qd-p4-w21
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_calibration_audit.py
```

## Calibration quartet (all PASS)

1. **C5 control.** `theta(C5) = sqrt(5) = 2.23606797749979`; fractional Haemers
   `H_f(C5; F_p) = 5/2` (upper bound `<= 5/2` witnessed by explicit `d=2`
   block-circulant rank-5 matrices over `F_p` for `p in {2,3,5,7,11}`; lower
   bound by Bukh–Cox Prop. 4). `alpha(C5^2)=5` explicit zero-conflict set;
   nonlinear keyed-flat `C5^4` size 25 zero-conflict.
2. **W32.3 complement-sacrifice window.** `theta(C7)*theta(Cbar7) = 7` exactly;
   `theta(Cbar7) = 1 + sec(pi/7) = 2.109916264174742...`. If `phi(C7)<theta(C7)`
   and the co-homomorphisms `Cbar7 <= C5 <= C7` plus complement duality hold,
   then `7/phi(C7) <= phi(Cbar7) <= phi(C5) = sqrt(5)`; at the certified lower
   bound `7/3.2588407547461085 = 2.148003...` (window `(2.109916264, 2.236067977]`).
3. **Haemers G27 positive control.** `G27` is exactly `SRG(27,10,1,5)` (audited);
   `rank_Q(I-A) = 7` is the Haemers bound; `rank_Fp(I-A)` recorded for
   `p=2,3,5,7,11`; `theta(G27)=9` by CLARABEL; hence
   `Theta(G27) <= 7 < 9 = theta(G27)` (separation PASS).
4. **K2 / null / random controls.** `theta(K2)=1=alpha(K2)`, `theta(Kbar_m)=m`;
   on five seeded random graphs `G(8,.5), G(10,.5), G(12,.5), G(10,.75), G(14,.4)`
   exact `alpha(G) <= theta(G)` (SDP); the negative control `alpha` itself is
   caught by the battery (`alpha(C5^2)=5 > 4 = alpha(C5)^2`, and
   `alpha(C7)*alpha(Cbar7)=6 < 7`).

## Baseline numeric anchors (Decimal, 260-digit context)

| Anchor | Value |
| :--- | :--- |
| `theta(C7)` | `3.3176672073940954` (matches float; exact `7cos(pi/7)/(1+cos(pi/7))`) |
| `theta(C7)^2` | `11.006915...` (full 30-digit value in ledger) |
| `theta(C7)^3` | `36.517283269183725...` (true cube; full 30-digit value in ledger) |
| `theta(Cbar7)` | `2.109916264174742...`, product `= 7` exactly |
| certified lower | `3.2588407547461085`; Lean lower `3.258840066218353` |
| `floor(theta^d), d=1..7` | `[3, 11, 36, 121, 401, 1333, 4424]` (matches §6 E3) |
| minimal `M > lower^d`, `d=7..12` | `{7:3904, 8:12721, 9:41455, 10:135093, 11:440246, 12:1434689}` (matches TARGETS.md) |
| `theta_3(C7^3)` (Bucket 27 print / prior CLARABEL re-run) | `35.127881` / `35.127306891554696` |

**Two honest anchor flags.** (i) The true cube is
`theta(C7)^3 = 36.517283269183725...` (prior tournament table
`r2_p3_w13/README.md` lists `36.51728327`). The value `36.517666...` quoted in
the assignment prompt is **wrong by +3.83e-4**; it is NOT the cube of
`theta(C7)=3.3176672073940954`. The audit records the Decimal-computed cube.
(ii) The printed Bucket 27 value
`theta_3(C7^3)=35.127881` is **not** reproduced by the prior exact CLARABEL
re-run saved in the tournament campaign
(`runs/round2_agy/pod3_globald/r2_p3_w13/d123_exact_clarabel.json`), which gives
`35.127306891554696` (difference `5.74e-4`, relative `1.6e-5`, ratios
`0.96200` vs `0.961936` to `theta^3`). Both lie in `[33, theta^3]` and above the
Bucket 27 E1 lower bound `(1-(3/7)^3) theta^3 = 33.642745`; the qualitative
fixed-level-kill conclusion is unaffected. Both are recorded; neither is
fabricated.

## Validity axioms checked (per mechanism, exact numbers)

Battery (see `audit_mechanism`): normalization `phi(Kbar_m) >= m` (`m=2,3,4`);
validity `phi(G) >= alpha(G)`; for spectral points also `phi(G) >= Theta(G)`
lower bounds; co-homomorphism monotonicity on 10 verified pairs
(`Cbar7<=C5, C5<=C7, K2<=Cbar9, Cbar9<=Cbar7, C7<=C9, C7<=Pet, P3<=Kbar2,
C4<=Kbar2, P6<=Kbar3, P6<=C7`); strong-product submultiplicativity on
`C5^2, C7^2, C9^2, C7 x Cbar7, C7^3`; complement duality `>= 7, 9`;
`phi(C5) >= sqrt(5)`; W32.3 window membership; target gate `phi(C7) < theta(C7)`;
G27 separation control.

| Mechanism | Axioms | Target gate |
| :--- | :--- | :--- |
| Lovász `theta` (reference, own SDPs) | PASS | FAIL (`= theta(C7)`) |
| Fractional Haemers `H_f` over `F_p`, all `p` (Bucket 16) | PASS (valid, multiplicative) | FAIL: `3.5 > 3.317667`; `H_f(C7^k)=(7/2)^k` |
| Integer Haemers / minrank `H` | passes submultiplicativity; NOT multiplicative (`H(C5)=3`, `H(C5^2)<=8<9`, diagnostic gap) | FAIL |
| Schrijver `theta'` (Bucket 10) | PASS | FAIL (`theta'=theta` on C5, C7, Cbar7, C7²) |
| Fixed-level Terwilliger/Lasserre `theta_3` (Bucket 27) | finite-d validity PASS; supermultiplicative as point (`10.2593 > 3.0000^2=9`, `35.1273 > 3*10.2593=30.778`) | finite-d only: ratio `0.90425 -> 0.932076 -> 0.961936 -> 1`; no all-d beat |
| Quantum/Rényi functionals (Buckets 2,3,36) | valid upper bounds | FAIL: all `>= theta(C7)` |
| Tensor/polynomial methods (Buckets 8,11,16,24,28,30,31) | floors recorded | FAIL: all floors `>= 3.4310782149 > theta(C7)` |

**Closed-family floor screens** (details in `CALIBRATION_LEDGER.json` →
`family_screens`): fractional Haemers over `F_p` (`p=2,3,5,7,11`) at blowup
`k>=3` is closed by multiplicativity `H_f(C7^k)=(7/2)^k=3.5^k`; fixed-level
Terwilliger is closed as an all-d engine by Bucket 27's conditioning bound
`1-O((3/7)^d) -> 1`; tensor/polynomial floors `Gamma_7(4/5)=3.4310782149`,
`Gamma_7(10/3)=7.0`, `Gamma_7(2)=6.156205`, `Clique3 F=7.0`, `P3 F=6.349`,
`H_f=3.5` all exceed `theta(C7)=3.3176672073940954`.

## Honest overall verdict

- **Calibration quartet and harness self-tests: PASS.**
- **Pod-4 mechanism gate: NOT CLEARED.** No mechanism supplies a valid
  submultiplicative upper bound strictly below `theta(C7)`; no certified
  corridor move. This is a calibration/validity result, not a new Θ(C7) bound.
- **Limitations:** no other Round-1 Pod-4 worker value tables were harvested at
  finalize time (other agent dirs empty); mechanism screens use canonical prior
  record plus own SDPs, and `audit_mechanism()` ingests any worker value dict
  when supplied. `theta'(C7^2)`/`theta'(C7^3)` are quoted from Bucket 10, not
  recomputed at 49×49/343×343. Fractional Haemers lower bounds are cited from
  Bukh–Cox Prop. 4 (upper-bound side verified by explicit `F_p` witnesses).
  `exp168-173` identifiers were not found as a directory in the accessible
  tree. SDP numbers are numerical CLARABEL outputs, not rational certificates.

## Evidence files

- `CALIBRATION_LEDGER.json`, `CALIBRATION_LEDGER.md`
- `calibration_harness.py`, `run_calibration_audit.py`
- `submission.json`, `README.md`
- `outputs/calibration_ledger_full.json`, `outputs/calibration_audit_stdout.txt`,
  `outputs/calibration_audit_stderr.txt`, `outputs/baseline_anchors.json`
