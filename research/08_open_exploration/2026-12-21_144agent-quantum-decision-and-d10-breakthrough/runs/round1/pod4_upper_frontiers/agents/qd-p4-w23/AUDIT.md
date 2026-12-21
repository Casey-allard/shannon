# qd-p4-w23 — Independent audit of Pod-4 outputs and numerical verification

**Verdict:** No Pod-4 claim moves the certified corridor
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`. All Pod-4
mechanisms checked here are **killed/closed**; there is **no live survivor**.
One printed Bucket-27 anchor is **not reproduced**, one prompt anchor
(`theta(C7)^3=36.517666`) is arithmetically wrong, the group-order discrepancy
is resolved, and `exp168-173` are absent from the checkout.

All numbers below were independently recomputed by
[`scripts/verify_pod4_audit.py`](scripts/verify_pod4_audit.py); raw output is in
[`outputs/verify_output.txt`](outputs/verify_output.txt) /
[`outputs/verify_output.json`](outputs/verify_output.json).

## 1. Verified anchors (PASS)

| Quantity | Verified value | Method |
| :--- | :--- | :--- |
| theta(C7) | `3.3176672073940954` | 90-digit decimal cos series; exact `-1+6rho-2rho^2` in Q(rho), rho=2cos(pi/7) |
| theta(C7)^2 | `11.006915699018135` | exact `21-56rho+28rho^2`; decimal 11.0069156990181355709... |
| theta(C7)^3 | `36.517283269183725` | exact `-245+686rho-294rho^2`; **brief's 36.517666 is wrong by 3.827e-4** |
| minimal poly | `x^3+7x^2-49x+49` | `|q(theta)| = 5.9e-85` at 90-digit precision |
| alpha(C7^2)=10 | confirmed | independent HiGHS MILP optimum 10 (gap 0, dual bound 10, 0.6s) + exact 0-conflict 10-point witness |
| alpha(C7^3)=33 | witness confirmed | prior benchmark_kit 33-point witness exact 0-conflict; known/Lean-certified in ShannonC7. My 20s MILP was time-limited (incumbent 27) and does not re-prove the upper bound |

## 2. theta' / Lasserre anchors (PASS)

Independent translation-averaged Fourier LP (`verify_pod4_audit.py`, section 3):

| graph | theta (LP) | theta' (LP) |
| :--- | ---: | ---: |
| C5 | 2.23606797749979 | 2.23606797749979 |
| C5^2 | 5.000000000000001 | 5.0 |
| C7 | 3.3176672073940945 | 3.3176672073940945 |
| C7^2 | 11.006915699018121 | 11.006915699018133 |
| C7^3 | 36.51728326918404 | 36.517283269184155 |

- `theta'(C7^3) = theta(C7)^3` (matches worker w14's independent full-orbit LP
  to 4e-13); level-1 entrywise nonnegativity gives **no** finite-d gap.
- C5, C5^2 calibration exact (5.0).

## 3. Bucket-27 `theta_3(C7^3)=35.127881` — **NOT REPRODUCED**

- The literal value `35.127881` occurs **only** in
  `MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Bucket 27). No script or receipts JSON
  contain it.
- Primary Stage-32 receipts
  (`stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/s32_3_receipts.json`)
  give for the 343-vertex B3-block SDP: `35.12751009` (L0+G),
  `35.12750861` (L0+G+BF), `35.1273093209` (L0+L0bar+BF).
- Worker w12's audit reproduction: `[35.12750681, 35.12730684]`.
- Worker w21's CLARABEL rerun: `35.127306891554696` (Delta `5.74e-4` from the map).
- **Verdict:** `35.127881` is an erroneous/stale printed anchor; true value is
  `~35.12731` (difference 5.7e-4). The qualitative Bucket-27 conclusion
  `33 < theta_3(C7^3) < theta(C7)^3 = 36.517283` is unaffected.
  Workers w11, w19, w22 propagated `35.127881` uncritically; w12 and w21 flag it.

## 4. Group-order discrepancy — resolved

- `|C7 wr S3| = 7^3 * 3! = 2058` ✓
- `|D7 wr S3| = 14^3 * 3! = 16464 = 343*48` ✓
- Brief's "D7 wr S3 (order 2058)" **mislabels** `C7 wr S3` as `D7 wr S3`.
  Task-38/ROSTER already carry the correction (16464).
- Independent orbit counts: stabilizer of 0 is `B3 = {±1}^3 ⋊ S3` of order 48;
  20 B3 vertex orbits; 17 two-point orbits (incl. zero) + 406 three-point orbits
  = **423 SDP variables** (matches Bucket 27 / w09). B3 preserves adjacency;
  D7 wr S3 is transitive (343·48=16464).

## 5. exp168–173 absence — confirmed

- Archive index (`memory/ARCHIVE_INDEX.sqlite`): max exp number = **133**;
  0 chunks match `exp168..exp173`; even labels exp129/exp130 appear only in the
  master map (real sources: stage32 receipts, cycle23 probe).
- Raw grep over `research/ docs/ memory/` for `exp(168|...|173)`: **0 hits**.
- The brief's "not closed by exp168–173" is therefore a dangling/vacuous
  citation. (Cannot exclude external/uncommitted artifacts.)

## 6. Worker claim ledger

| Worker | Claim | Audit status |
| :--- | :--- | :--- |
| w01 (F2) | explicit 14x14 fitting matrix rank_F2=7, H_f=7/2 | PASS as math; closed Bucket 16+28; rank recomputed =7 |
| w03 (F5) | M=B B^T, B^T B=2I mod5, rank_F5 7, H_f=7/2 | PASS as math; all identity/zero blocks independently verified; closed Bucket 16+28 |
| w02,w04,w05 (F3,F7,F11) | H_f=7/2, (7/2)^k>theta^k | CONSISTENT (not recomputed line-by-line); closed prior result |
| w06,w07 | quantum functionals on C7, C7^2: KILL | Screened kill; all values >= theta or closed floors |
| w08 | asymptotic-spectrum survey | no sub-theta spectral point; abstract LP optimum = certified lower |
| w09,w13 | symmetry quotient, orders 2058/16464, 423 vars | PASS on orders and 17+406=423 |
| w12,w14,lead | theta'(C7^3)=theta(C7)^3=36.517283269 | PASS; my independent LP matches to 4e-13 |
| w12 | Las_2^+(C7^3) in [33.968681306, 34.029026734] (prior Stage-41) | PARTIAL/UNVERIFIED here; finite-d only, fresh d=3 run interrupted; no asymptotic gain |
| w16,w18,w19,w20 | tensor/partition/support-rank lifts: KILL | Screened kill; consistent with closed Buckets 8/11/14/16/30; no bound below theta^3 |
| w21 | calibration quartet PASS; flags theta_3 35.127881 discrepancy | PASS; agrees with my anchors and discrepancy |
| w22 | prior-art/screening ledger; exp168-173 absent | PASS on absence; repeats map errata without recalculating |

**Overclaims/errata found:** (i) Bucket-27 `theta_3=35.127881` unreproducible
(true ~35.12731, Δ=5.74e-4); (ii) brief `theta(C7)^3=36.517666` wrong (exact
36.517283269); (iii) brief "D7 wr S3 order 2058" wrong (2058=|C7 wr S3|);
(iv) no Pod-4 worker claims a live mechanism or a float-only certified upper
bound; all honestly label kills/closed families or finite-d numerical ceilings.

**Hygiene (at scan, 190 files):** no `__pycache__`, no compiled binaries. 19/24
dirs had `submission.json` and `README.md`; missing at scan: w10, w13, w14, w15
(and this audit, written now). Zero-byte logs noted for w11/w20/lead/w21/w17/
w15/w09; w11/w12 d=3 Lasserre runs are partial/interrupted.

## 7. Verified kills / live candidates

- **Verified kills (or closed-family confirmations):** fractional Haemers over
  F_p (p=2,3,5,7,11); non-Lovász quantum/CVZ/support functionals on C7, C7^2;
  level-1 Schrijver theta'; polynomial/tensor/slice/subrank lifts on C7^3;
  asymptotic-spectrum dual screening; Las_2^+ finite-d ceiling (supermultiplicative,
  no asymptotic gain).
- **Live candidates:** **none**.

## 8. Limitations

- `theta_3(C7^3)` was not re-solved by my own SDP in this window; the finding
  rests on primary Stage-32 receipts plus two independent worker reruns.
- `alpha(C7^3)=33` upper bound rests on the known Lean-certified result; my
  time-limited MILP only certified an incumbent lower bound and I verified the
  33-point witness directly.
- F3/F7/F11 certificates and exotic tensor workers were not recomputed
  line-by-line; their claims agree with closed prior results.
- All LP/MILP values are float64 solver outputs (HiGHS/CLARABEL) with reported
  residuals; only theta anchors use 90-digit decimal + exact Q(rho).
