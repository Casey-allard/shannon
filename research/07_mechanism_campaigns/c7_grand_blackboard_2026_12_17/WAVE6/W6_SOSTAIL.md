# W6_SOSTAIL — W5 SOSBATCH sample tail: ten SOS-3 leaves re-verified and three SOS-3-negative sample faces closed in the stacked class

**Seat:** w6-sostail · **shared task:** task-60 · **timeline:** tree-bba8c42c2ad1a828 / task w6-sostail · **wave:** 6 · **date:** 2026-12-17.
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_SOSTAIL.md`); no other repo file written; no commit.
**Inputs read:** `WAVE5_INTEGRATION.md` (§2, §3.1, §6.2/W6-07), `WAVE5/W5_SOSBATCH.md` (full), `WAVE5_VERIFY.md` (§1–3), `WAVE4/W4_SOS3.md` (§4 stronger-class table), `WAVE4/W4_FCOVER.md` (§5.2, Appendix B); wick scratch `/tmp/w5-sosbatch`, `/tmp/w4-fcover`, `/tmp/w6-sostail`.
**Truth anchor (unchanged):** `3.258840066218353 <= 3.2588407547461085 < Theta(C7) <= vartheta(C7) = 3.3176672073940954`; both regimes remain open. **No corridor claim.**

---

## 0. Bottom line

1. **The ten pending numeric-positive sample faces are all exact rational SOS-3 leaves.** They were rationalised by the W5 tail worker after the 20:42:59 snapshot (certificate files at 20:45–20:46), not counted in W5's snapshot tables. W6 independently re-verified all ten (`verify_cert.py`: fresh sympy rebuild of Q_I,C_I, fresh exact identity over all 4,960 monomials, exact rational LDL, hash self-check): **10/10 RESULT True**, identity bad 0, all Gram blocks strictly positive definite. Current exact SOS-3 leaf count is therefore **56 = 33 k=5 + 23 sample** (46 at the W5 snapshot); the W5 report's snapshot statement remains correct.
2. **All three SOS-3-negative sample faces are now exact rational leaves in a strictly stronger sound class.** For each, the generalized stacked moment SDP is strictly positive: `sample_39_k10` **+6.50484665e-4**, `sample_56_k13` **+6.75331334e-4**, `sample_77_k15` **+7.80675831e-4** (all `optimal`). Exact rational certificates at D=10^10, 3×10^9, 10^9 with ν=6504843/10^10, 2025991/3×10^9, 780674/10^9 all pass the independent exact verifier (**3/3 RESULT True**). The class is **SOS-3 + DNN-2 + DNN-3 + all cubic-generator cuts + dense–dense CP cuts**, i.e. the W5 k=15 cut family generalized to the larger generator sets of k=10 and k=13. It is **not pure SOS-3 and not full SOS-4**.
3. **Sample bookkeeping only — no exhaustive coverage change.** All 26 W4-FCOVER sampled CP-failure faces (26 orbits / 104 faces) now have exact rational certificates: 23 pure SOS-3 leaves and 3 stacked-class leaves. They remain a sample and are **not** added to exhaustive coverage. Exhaustive merged coverage stays **14,580 / 262,415 orbits = 58,155 / 1,048,575 faces**, open **247,835 orbits / 990,420 faces** (WAVE5_INTEGRATION §2.1). The already-counted W5 k=15 leaf `I_neg` is untouched.
4. **No G2 kill, no corridor move.** Since these exact certificates prove `Q_I >= nu > 0` on `R_I ∩ {tau=1}`, no negative point exists for these faces; this is consistent with W5's numeric counterexample searches (minima ≥ 7.23e-4) and supersedes the SOS-3 class failure. `L-CONIC-1` / G2 remain open globally. Calibration quartet is N/A for finite-face certificates. No admission, ledger row or crossref node was created; no commit.

---

## 1. Certificate form and the generalized stacked class

Notation is exactly W5_SOSBATCH §1. At s=3/5, `S=S_20={0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45}`, `T=[49]\S`, `|T|=29`. For a face `I subset S`, `J=S\I`, `m=29+|J|`, and

    Q_I = (A_{I∪T,I∪T} − A_{I∪T,J} A_JJ^{-1} A_{J,I∪T})_{T,T},   C_I = A_JJ^{-1} A_JT,
    R_I = {x_T ∈ R_+^{29}: C_I x_T <= 0},   L_I = [I_29; −C_I]  (rows l_a, a=1..m).

With `v(x)=(1,x_1,...,x_29)`, `tau(x)=sum_i x_i`, an SOS-3 leaf for `Q_I` is an exact rational tuple `(X0,(X_a)_{a=1}^m,lambda,nu)` satisfying

    Q_I(x) = v^T X0 v + sum_a l_a(x) v^T X_a v + (1−tau(x)) lambda(x) + nu

in all 4,960 monomials `|alpha|<=3`, with `X0,X_a ⪰ 0` by exact rational LDL and `nu>0`. Writing `y` for the 4,960 degree≤3 moment variables (with `y_∅=1`), a stacked certificate additionally has rational `d_t >= 0` and valid linear cuts `q_t(y) >= 0` on `R_I`, so that

    Q_I = v^T X0 v + sum_a l_a v^T X_a v + (1−tau) lambda + nu + sum_t d_t q_t.

For the three negative sample faces we use the **full degree≤3 localizer-product / DNN cut family** (W5_SOSBATCH §5.2), with `nd=|J|=20−k` dense rows (indices 29..m−1 of `L_I`):

- 435 DNN-2 cuts: all quadratic monomial moments `y_{x_i x_j} >= 0` (i<=j);
- 4,495 DNN-3 cuts: all cubic monomial moments `y_{x_i x_j x_k} >= 0` (i<=j<=k);
- cubic generator cuts `<l_a l_b l_c,y> >= 0` for all triples a<=b<=c with at least two dense indices: `C(nd+1,2)*29 + C(nd+2,3)` cuts;
- dense–dense CP cuts `<l_a l_b,y> >= 0` for 29<=a<=b<=m−1: `C(nd+1,2)` cuts.

Every cut is a product of localizer rows `l_a>=0` on `R_I` (or a monomial product of nonnegative coordinates), hence valid. The per-face counts are:

| tag | k | m=29+|J| | nd | DNN2 | DNN3 | cubicgen | cpdd | total cuts |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| sample_39_k10 | 10 | 39 | 10 | 435 | 4,495 | 1,815 | 55 | **6,800** |
| sample_56_k13 | 13 | 36 | 7 | 435 | 4,495 | 896 | 28 | **5,854** |
| sample_77_k15 | 15 | 34 | 5 | 435 | 4,495 | 470 | 15 | **5,415** |

The k=15 row reproduces the W5 `I_neg` cut counts exactly (435+4,495+470+15 = 5,415); the two new rows are its direct generalization. On `R_I ∩ {tau=1}` all `l_a>=0` and all `q_t>=0`, so `Q_I >= nu > 0` proves `F_I` in this stated sound class. It is not pure SOS-3 and not full SOS-4.

---

## 2. The ten tail positive sample leaves (verified exact SOS-3)

**Provenance.** `W5_SOSBATCH` §3.4 lists ten pending tags at its 20:42:59 snapshot. The W5 tail worker then wrote `cert_<tag>.json` and `summary_<tag>.json` at 20:45–20:46; `WAVE5_VERIFY.md:33` first recorded them. W6 did not alter `/tmp/w5-sosbatch`; it re-ran the independent sympy verifier from `/tmp/w6-sostail` on the ten stored certificates and separately recomputed each SHA-256 canonical-JSON self-check and face-roster match.

All ten use `D=10^9`; `nu_int` below is the exact integer numerator (so `nu = nu_int / 10^9`). `min X0` and `min Xa` are the exact rational LDL minimum pivots printed as floats. `numeric` is the batch SOS-3 moment-SDP value from `/tmp/w4-fcover/sos3_results_all.json`.

| tag | k | face I | numeric SOS-3 | nu_int / 10^9 | min X0 pivot | min Xa pivot | sha256[:16] |
|---|---:|---|---:|---:|---:|---:|---|
| sample_50_k12 | 12 | [0,5,7,9,20,22,23,27,33,36,40,44] | 4.6342638e-4 | 462,942 | 1.6601478e-5 | 2.1559300e-4 | ac748736cfd13a46 |
| sample_64_k14 | 14 | [0,4,5,7,9,16,17,18,20,27,31,33,35,44] | 2.0078709e-4 | 200,549 | 5.6770669e-6 | 6.1843174e-5 | 83596e3f6e6a7332 |
| sample_65_k14 | 14 | [4,7,9,16,18,20,22,23,27,31,33,35,40,44] | 3.2313239e-5 | 32,225 | 1.9466670e-6 | 2.5682195e-5 | 2aa680dfd1357125 |
| sample_69_k14 | 14 | [0,7,9,17,18,20,22,24,27,31,33,35,36,44] | 4.1680383e-4 | 416,634 | 4.4781005e-6 | 6.5710034e-5 | 79037826ba05dc89 |
| sample_70_k14 | 14 | [4,5,7,9,16,18,20,22,27,31,33,35,44,45] | 9.1904694e-5 | 91,750 | 5.6328225e-6 | 7.5713242e-5 | d5deea823b4f5d47 |
| sample_72_k15 | 15 | [0,4,7,9,16,17,18,20,22,24,27,31,33,40,44] | 1.5569220e-4 | 155,618 | 2.1971558e-6 | 1.1236597e-5 | 2c291f88586eead8 |
| sample_76_k15 | 15 | [0,5,7,9,17,18,20,22,24,27,31,33,36,44,45] | 1.6749442e-4 | 167,393 | 3.8062809e-6 | 5.3887461e-5 | c2756a2301760b9f |
| sample_78_k15 | 15 | [0,5,7,16,17,18,20,22,24,27,31,33,35,44,45] | 2.8536791e-4 | 285,244 | 3.3133551e-6 | 2.9021546e-5 | 8d21148725b806bc |
| sample_80_k16 | 16 | [0,4,5,7,9,16,17,20,22,24,27,31,35,40,44,45] | 2.2491530e-4 | 224,890 | 5.8868856e-7 | 5.2416168e-6 | 1373a01945de0c50 |
| sample_103_k18 | 18 | [0,4,5,7,9,16,17,18,20,22,24,27,31,33,35,40,44,45] | 3.0287644e-4 | 302,838 | 8.3641705e-7 | 6.5281974e-6 | 2efe15e08408b857 |

**Verification evidence (W6).** For each of the ten: `verify_cert.py /tmp/w5-sosbatch/certs/cert_<tag>.json` returned `RESULT True`, `identity bad 0`, `maxabs 0.0`, `sym True True`, `X0 psd True`, `all Xa psd True`, `nu>0 True` (`/tmp/w6-sostail/logs/v6_<tag>.log`). All ten hash recomputations and face rosters matched (`/tmp/w6-sostail/check_ten.py`). This agrees with WAVE5_VERIFY's all-56 PASS and raises the current verified count from W5's snapshot 46 to **56 exact SOS-3 leaves = 33 k=5 + 23 sample leaves** (23 sample orbits / 92 faces, reported separately, not coverage). Note `final_aggregate.json` is the frozen 47-row snapshot (33 k5 + 13 sample + neg15) and intentionally does not list these ten; the current files are `certs/cert_<tag>.json` plus `summary_<tag>.json`.

---

## 3. The three SOS-3-negative sample faces: exact stacked-class certificates

Starting records (W5_SOSBATCH §4; all three are sampled CP failures of W4_FCOVER Appendix B):

| tag | k | face I | SOS-3 numeric | W5 SLSQP min | W5 vertex min | W5 combo min |
|---|---:|---|---:|---:|---:|---:|
| sample_39_k10 | 10 | [0,4,9,18,20,22,27,31,35,44] | −3.2671056e-4 | 9.73e-4 | 3.9831e-2 | 2.2979e-2 |
| sample_56_k13 | 13 | [0,5,7,16,18,22,24,27,31,33,35,40,44] | −2.7290247e-4 | 7.23e-4 | 8.5980e-2 | 2.8576e-2 |
| sample_77_k15 | 15 | [0,5,7,9,17,18,20,22,23,27,31,33,35,36,44] | −1.3638146e-4 | 8.50e-4 | 1.14545e-1 | 1.7594e-2 |

### 3.1 Numeric stacked SDP result (wick CPU only)

Three independent CLARABEL moment-SDP solves, one per face, with the cut matrices of §1 (4,960 moment variables, 1+m PSD blocks of size 30x30, equality rows and cut inequalities). All three returned `optimal` with strictly positive objective:

| tag | k | m | cuts | stacked optimum | status | solve s | gain over SOS-3 |
|---|---:|---:|---:|---:|---|---:|---:|
| sample_39_k10 | 10 | 39 | 6,800 | +6.504846649653777e-4 | optimal | 308.9 | +9.77195222e-4 |
| sample_56_k13 | 13 | 36 | 5,854 | +6.753313342875641e-4 | optimal | 158.1 | +9.48233806e-4 |
| sample_77_k15 | 15 | 34 | 5,415 | +7.806758310937986e-4 | optimal | 126.4 | +9.17057292e-4 |

The primal constraint duals were saved (`results/stack_<tag>.npz`). Their minimum eigenvalues before exactification were (X0, worst Xa) = (8.09e-12, 1.24e-10), (2.23e-11, 2.46e-10), (2.91e-11, 3.49e-10). Weighted projection onto the exact polynomial identity (weight 10 on the 465 packed X0 entries) followed by the W5 nullspace PSD repair gave final min eigenvalues (X0, Xa) = (1.704e-10, 1.008e-10), (1.885e-10, 1.575e-10), (3.312e-10, 3.331e-10), with all `d_t > 0`; residual norms after projection were ~1e-14. Float diagnostics only; exactness is established by the rational certificates and exact LDL below.

### 3.2 Exact rational certificates

Rationalisation uses the W5 leaf form generalized to the larger cut sets (`ratify_stack_w6.py`), all with strategy `min`:

| tag | D | nu (exact) | identity bad | min X0 pivot | min Xa pivot | min d_t | sha256[:16] |
|---|---:|---:|---:|---:|---:|---:|---|
| sample_39_k10 | 10,000,000,000 | 6504843/10^10 = 6.504843e-4 | 0 | 3.2239384e-9 | 1.8395762e-8 | 11 | 57c94c447150f9d1 |
| sample_56_k13 | 3,000,000,000 | 2025991/3×10^9 = 6.7533033e-4 | 0 | 1.0033309e-8 | 2.5190456e-8 | 7 | e318cf71ec0f810e |
| sample_77_k15 | 1,000,000,000 | 780674/10^9 = 7.806740e-4 | 0 | 1.4200031e-8 | 2.0033494e-8 | 3 | 1f3185c83a7240d0 |

For all three, all `d_int` entries are strictly positive (every cut is active: 6,800/6,800, 5,854/5,854, 5,415/5,415), exact LDL has every pivot >0 on X0 and on all m localizer blocks, and all identity mismatches are 0. Denominator scan: `sample_77_k15` succeeds at D=10^9; `sample_56_k13` fails at D=10^9 (5 localizer blocks negative) and succeeds at D=3e9; `sample_39_k10` fails at D=10^9 (X0 pivot 25 and 12 localizer blocks negative) and D=3e9 (localizer block 29 negative), succeeds at D=10^10. Certificate files: `/tmp/w6-sostail/certs/cert_<tag>.json`; duals: `/tmp/w6-sostail/duals/stackdual_repaired_<tag>.npz`; logs: `/tmp/w6-sostail/logs/ratify_<tag>_D*.log`.

**Independent verification (W6).** `verify_stack_w6.py` rebuilds `Q_I,C_I` from scratch via `exact_face_sym` (sympy), rebuilds the 6,800 / 5,854 / 5,415 cuts from the definition in exact rational arithmetic, expands the full identity over all 4,960 monomials, runs exact rational LDL on X0 and all localizer blocks, checks symmetry, `d_int>=0`, `nu>0`, and the canonical-JSON sha256. Outputs: `identity bad 0 maxdev 0.0`, all blocks LDL-positive with the pivots in the table, `d nonneg True`, `nu>0 True`, `sym True`, hashok True, **`RESULT True` for all three** (`logs/verify_stack_sample_39_k10.log`, `..._sample_56_k13.log`, `..._sample_77_k15.log`). The same generalized verifier reproduces the W5 `cert_neg15.json` exactly (`RESULT True`, sha cd78df49246027f2), as a smoke test.

**Status change.** W5 recorded these three as SOS-3 class failures with no violating point. W6 now proves `F_I` for all three in the stated strictly stronger sound class; they are no longer class failures. They remain **sampled** faces, not exhaustive coverage. Since `Q_I >= nu > 0` on the feasible region is now exact, no certified negative point can exist; W5's positive counterexample-search minima are consistent and are not contradicted.

---

## 4. Bookkeeping and scope

| item | W6 entry | status |
|---|---|---|
| ten pending sample SOS-3 leaves | +10 exact rational SOS-3 leaves (same ten tags as W5 §3.4) | **PASS, verified 10/10** |
| current exact SOS-3 leaves | 56 = 33 k=5 + 23 sample (from W5 snapshot 46 = 33 + 13) | 10 tail leaves re-verified by W6; all 56 by WAVE5_VERIFY |
| three SOS-3-negative sample faces | three exact stacked-class leaves, D=10^10/3e9/1e9 | **PASS, verified 3/3** |
| sampled CP-failure orbits | 26/26 exact: 23 pure SOS-3 + 3 stacked class; 26 orbits / 104 faces | sampled; separate, not coverage |
| exhaustive merged coverage | **14,580 / 262,415 orbits = 58,155 / 1,048,575 faces**; open 247,835 / 990,420 | unchanged from WAVE5_INTEGRATION §2.1 |
| k=5 stratum | 3,876 / 3,876 exact orbits | unchanged |
| W5 k=15 `I_neg` stacked leaf | +1 orbit / +4 faces, already in 14,580 | unchanged |
| L-CONIC-1 / G2 global | open; these are finite-face certificates only | no change |
| corridor | unchanged | no corridor claim |

**Sample convention.** Following W4/W5, sampled leaves are reported separately and never added to exhaustive coverage. With the ten tail leaves and the three stacked leaves, the sample count is 23 SOS-3 orbits / 92 faces + 3 stacked orbits / 12 faces = 26 orbits / 104 faces, all sampled; the 14,580-orbit exhaustive block is untouched. All 59 W4-FCOVER SOS-3 batch tasks are now accounted for: 33 k=5 exhaustive SOS-3 leaves (already counted), 23 sample SOS-3 leaves and 3 sample stacked-class leaves (all separate).

---

## 5. Calibration, prior art, limits

- **Calibration quartet (C5, G27, W32.3, G0/A38-3): N/A** for finite-face F_I certificates; no multiplicative functional or all-n bound is claimed.
- **Vacuity:** all three faces (and all 59 batch faces) were LP-feasible with no vacuous case (W5 §1; WAVE5_VERIFY §1). No vacuous face added or removed.
- **Prior art / linkage:** W4_SOS3 §4 tried stronger classes only on the k=15 W2-failing face (`I_neg`: SOS-3+DNN, +CP, Handelman-3, stacked); W5_SOSBATCH §5.2–5.3 closed that face with the 5,415-cut class. W6 transfers the same sound cut family to the three W5 sample negatives, generalizing its cut counts to `m=39` and `m=36`. No other prior source for these three faces' stronger-class certificates was found in the blackboard corpus (grep across the wave reports shows them only in W5 snapshot/verify).
- **What this does not show.** It does not prove L-CONIC-1 or G2, does not exhaust any sampled stratum, does not move the corridor, and does not make the stacked-class certificates pure SOS-3 or full SOS-4. The exact claims are author-exact plus in-session independent sympy verification; independent grader verdict is still the needed promotion step. No status promotion, admission, ledger row or crossref node was created; no commit.

---

## 6. Reproduction (wick, CPU only)

All scratch is in `/tmp/w6-sostail/`; interpreter `/home/callard/shannon/.venv/bin/python`; `CUDA_VISIBLE_DEVICES=` (empty), `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` for solves/repair. No repository script was added; only this report was written.

- **Ten tail SOS-3 leaves:** from `/tmp/w6-sostail`, `verify_cert.py /tmp/w5-sosbatch/certs/cert_<tag>.json` for the ten tags of §2 (logs `logs/v6_<tag>.log`, all `RESULT True`); `check_ten.py` recomputes hashes/rosters; W5's `cert_<tag>.json` and `summary_<tag>.json` remain the sources.
- **Three stacked SDPs:** `gen_stack.py sample_39_k10|sample_56_k13|sample_77_k15` → `results/stack_<tag>.npz` (primal value, y, dual blocks) and `logs/gen_stack_<tag>.log`; times 308.9 s, 158.1 s, 126.4 s. Cut definitions/codes are in `gen_stack.py`; cached exact cut polynomials are `cutpolys_<tag>.pkl`.
- **Repair:** `repair_stack_w6.py <tag> results/stack_<tag>.npz` → `duals/stackdual_repaired_<tag>.npz` (weighted projection + nullspace PSD repair; generalized W5 `repair_stack.py`). Logs `logs/repair_<tag>.log`.
- **Rationalisation:** `ratify_stack_w6.py <tag> duals/stackdual_repaired_<tag>.npz <D> min` at D=10^10 (sample_39), 3e9 (sample_56), 1e9 (sample_77) → `certs/cert_<tag>.json`; logs `logs/ratify_sample_39_k10_D10.log`, `logs/ratify_sample_56_k13_D3e9.log`, `logs/ratify_sample_77_k15_D9.log`.
- **Exact verification:** `verify_stack_w6.py certs/cert_<tag>.json` → logs `logs/verify_stack_<tag>.log` (all `RESULT True`); smoke test on W5 `/tmp/w5-sosbatch/certs/cert_neg15.json` → `logs/smoke_verify_w5neg15.log` (`RESULT True`).
- **Aggregated metadata:** `summarize_w6.py` → `results/w6_summary.json` (all hashes, exact/numeric values, pivots); hash self-checks all true.

---

## 7. Backlinks

| source | locator | content |
|---|---|---|
| W6-07 brief | `WAVE5_INTEGRATION.md:306` | W6-07 Finish W5 SOSBATCH sample tail: rationalise 10 pending positives; search stronger classes for 3 negatives; samples stay separate |
| W5 pre-W6 negative summary | `WAVE5_INTEGRATION.md:125,139` | 3 SOS-3-negative sample faces were class failures only; no certified negative point |
| W5 sample snapshot | `WAVE5/W5_SOSBATCH.md:148-154` | ten pending tags (exact list matched by §2 here) |
| W5 negative table | `WAVE5/W5_SOSBATCH.md:170-180` | tags, SOS-3 values, extended SLSQP/vertex/combo minima |
| W5 5,415-cut class | `WAVE5/W5_SOSBATCH.md:202-219` | cut definitions, order, exact `neg15` certificate at D=3e9 |
| W5 SOS-3 leaf method | `WAVE5/W5_SOSBATCH.md:82-90` | rationalisation/projection/LDL procedure |
| W5 verification | `WAVE5_VERIFY.md:33,45-56` | tail ten certified; current 56/56 SOS-3 leaves PASS |
| W5 k=15 verify | `WAVE5_VERIFY.md:58-69` | 5,415 cuts rebuilt; exact stacked certificate PASS |
| W4 stronger-class precedent | `WAVE4/W4_SOS3.md:94-101` | SOS-3+CP/DNN/Handelman on `I_neg`; negative values |
| W4 sample roster | `WAVE4/W4_FCOVER.md:95,99,178` | 26 sampled CP-failing orbits (Appendix B), all LP-feasible |
| W5 merged coverage | `WAVE5_INTEGRATION.md:20-21` | authoritative 14,580/58,155; open 247,835/990,420; use SOSBATCH deltas only |

*End of W6_SOSTAIL.md — task-60, w6-sostail, tree-bba8c42c2ad1a828. No commit, no corridor claim.*
