# c7-e-w1 (p93-w1) — Phase 93: direct n27 structural / exhaustive single-column / mixing / order search

**Status: FINALIZED promptly on parent instruction after the first deep SA wave. NO strict lower n27 found (`R_phi < 1.239113990876739144262741841359…` not attained); NO `R_phi <= 0`; baseline retained; NO propagation triggered (n48/n51/n57/n60 unchanged).**

Pinned Python for every run:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

All work is only under `runs/phase93/pod_e_entropy/members/c7-e-w1/`. Corridor unchanged; no all-n proof; EOH out of scope.

## 1. Headline and result

- **Best n27 remains the Phase-90/91 record**
  `K27 = blockdiag(K18_D2069, KORDER_D47)`, rank 9, pivots `[0,1,2,3,5,9,18,20,22]`,
  `D18=2069`, `D9=47`, `D27=97243`, hitting bad `0 / 40,353,606`.
- **Independent baseline verification PASS 29/29** (`outputs/01_verify_baseline.json`, `outputs/01_verify_baseline.log`, 21.9 s): rank9, RREF self, pivots, full D via factor MITM 3^9×3^9 equals Cartesian `D18×D9`, D digest
  `35dff0d76adae190742ae3452e53f1c47e86fc30afeaaae93be3be86ba601b86` (lex+1),
  weight-histogram convolution, full direct hitting scan of all 40,353,606 nonzero coefficient vectors bad=0, float additivity, 24 random interleavings additive-neutral (max dev `1.54e-12`), Decimal180 exact match to brief tokens:
  `R_phi = 1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221466891811088800612212873447956408262223999060622003075792366434546213464…`,
  `R2 = 0.663764922297322901380576199142177579844694974763353388748992… > 0`.
- **No candidate strictly below baseline** in any completed search; `R2` stayed positive; no `R_phi <= 0` found; no new best to validate or propagate.
- **New exact structural theorem/reduction** (verified numerically below) explains why pure F1/F2 triangular mixing cannot improve the baseline in the fixed block coordinate orders: hitting implies equal weighted coset masses (Fourier/hitting identity), and the n9 coset spectrum over all 343 syndromes has its unique minimum at syndrome 0 (the baseline `D9`). Full details in §4.

## 2. Completed searches (all counts below)

Fresh RNG seeds are `930000`/`9301xx`/`9302xx`/`930501`, distinct from prior phases.

### 2.1 F1 exhaustive structural families around n27 (fast exact factor-aware evaluator)

`K = [[K18,0],[W,K9]]`, hitting/rank9 guaranteed by triangularity; exact `D'={(dA,dB): dA∈D18, K9 dB=W dA}`. After quotienting the 6 pivot columns of A, canonical `W` lives on A's 12 free columns (`P∈F7^{3×12}`); further, because `d_free9 == d_free5` for every row of D18, the effective parameter is `Q∈F7^{3×11}` (33 dims). The factor-aware evaluator (fast93.py) was verified against direct full-D trie on 51 checks (`outputs/01_fast_verify93.json`, all PASS, max diff ~1.9e-12) and evaluates in ~1.5–2.3 ms.

| completed exhaustive search | file | evals | below baseline | near (within bands) | best |
|---|---|---:|---:|---:|---|
| F1 single-entry, canonical 36 params (all 6 nonzero values; includes 18 redundant entries in free column 9) | `outputs/02_f1_02_f1_single_entry.json` | 216 | **0** | 0 | `R=1.2666891472577744`, Δ`+0.027575`, `P[0,5]=5`, D=100479 |
| F1 single-column, canonical 12 free columns × all 342 nonzero 3-vectors | `outputs/02_f1_02_f1_single_column.json` | 4,104 | **0** | 0 | `R=1.2576287983422478`, Δ`+0.018515`, col `c=5`, `w=[6,1,4]` |
| F1 two-entry, all `C(36,2)×36` | `outputs/02_f1_02_f1_two_entry.json` | 22,680 | **0** | 18 | `R=baseline` (Δ0.0) exact tie; also `R=1.266689…` family; 3 exact baseline ties from invisible gauge directions |
| F1 single-entry, effective 33-dim Q11 (198 distinct) | `outputs/02_f1_q11_single_entry.json` | 198 | **0** | 0 | same `1.2666891472577744` |

The two-entry tie (`P[0,5]=4, P[0,9]=3`, same pattern in any row) satisfies `W dA=0` for every `dA∈D18`, hence `D' = D18×D9` **exactly** (verified: identical 97,243-row signed kernel set and weight histogram). It is a gauge redundancy, not a new code. In fact the effective mixing map is `W ↦ (dA↦W dA)` with a 3-dimensional kernel; the effective F1 parameter space is 33-dimensional.

### 2.2 F1 deep fresh SA wave (completed before finalize)

`scripts/03_f1_deep93.py sa 4 240 930201 sa93`; 4 workers, fresh seeds **930201–930204**, 240 s each.

- **357,082 exact factor-aware F1 evaluations** (89,591 / 89,604 / 89,504 / 88,383), **0 strictly below baseline**, **0 improving steps** (the best-ever observed state never dropped below baseline; top recorded states are baseline ties at Δ0.0).
- Restarts: 119 / 115 / 124 / 112 (single-entry, column, multi-entry moves with annealing/restarts from baseline and sparse random states).
- Outputs: `outputs/03_f1_sa93.log`, `outputs/03_f1_sa93_summary.json`, `outputs/03_f1_sa93_w{0..3}.json`.

## 3. n27 baseline retained

| metric | value |
|---|---|
| rank / pivots | 9 / `[0,1,2,3,5,9,18,20,22]` |
| D18 / D9 / D27 | 2069 / 47 / 97243 |
| hitting | bad 0 / 40,353,606 |
| R_phi Decimal (brief length) | `1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221` |
| R_phi float (direct) | 1.2391139908766453 (additive 1.2391139908767392; fast evaluator 1.2391139908767492) |
| R2 (Decimal60) | `0.663764922297322901380576199142177579844694974763353388748992` > 0 |
| R_J / R_full | 0.458759679785… / −0.490657790070… |
| D digest | `35dff0d76adae190742ae3452e53f1c47e86fc30afeaaae93be3be86ba601b86` |

No strict lower means no new-best validation was triggered, and no propagation: **n48, n51, n57, n60 and all other product records remain unchanged**.

## 4. Exact F1/F2 mixing reduction and coset-spectrum evidence (`06_f1f2_theorem93.py`)

**Hitting/Fourier identity.** For `u=1/(2cos(π/7))`, the Fourier factor of the ternary weight `u^{|x|}` on F7 is `F(s)=1+2u cos(2πs/7)`, with `F(3)=F(4)=0`. Hitting of `K` means that for every nonzero `ξ∈F7^r` some column has `(ξ^T K)_j∈{3,4}`, so every nontrivial Fourier coefficient of `d↦Kd` on the weighted ternary cube vanishes. Hence **every coset of `K` has the same weighted mass `Z(K)/7^r`**. Numerically verified:
- n9: all 343 syndromes, `Z9` relative spread `5.5e-16`.
- n18: all 117,649 targets via 6-dimensional FFT convolution, `Z_A(t)` relative range `4.6e-16` (all equal to 5.83694656835274).

**Reduction formulas** (order A18-then-B9 for F1; B9-then-A18 for F2), verified against full fast evaluators on 9 random/gauge cases (all PASS, max diff `1.5e-14`):
- F1: `R_phi(W) = R_phi18 + Σ_s P_W(s) R_phi9(s)`, where `P_W(s)` is the normalized `u^{wt}`-mass of `{dA∈D18: W dA=s}`.
- F2: `R_phi(U) = R_phi9 + Σ_{dB∈D9} p9(dB) R_phi18(-U dB)`.

**Complete n9 coset spectrum (all 343 syndromes, exact float):**
- `min_s R_phi9(s) = R_phi9(0) = 0.4189652872167111` **uniquely at s=0**; second smallest `0.4916438222963624` (s=190,209), max `0.8617907307099268`.
- Therefore for F1, `R_phi(W) ≥ R_phi18 + R_phi9(0) = baseline`, with equality iff `W dA=0` for all `dA∈D18` (the invisible gauge directions, which give `D'=D18×D9` identically); every non-gauge W is strictly worse. This matches all F1 exhaustive/SA results above.

**n18 coset spectrum:** all 117,649 coset masses equal (above); a fresh-seed sample of 400 nonzero targets gives `R_phi18(t)` min `1.0657958`, max `1.6927891`, mean `1.4869281`, **0 below** baseline `R_phi18(0)=0.8201487` (an earlier exploratory 1500-sample also had min `1.01777`, 0 below). Thus every tested F2 mixing candidate is worse; full 117,649-target n18 `R_phi` enumeration was not completed before finalize (listed as remaining work, not claimed).

Evidence: `outputs/06_f1f2_theorem93.json/.log`.

## 5. Scripts and outputs

Scripts under `scripts/`:
- `n27_lib91.py`, `lib91.py`, `mix91.py` — reused Phase-91 exact n27 baseline/mixing libraries.
- `fast93.py` — factor-aware F1/F2 evaluators, `TriePlan`, `F1Engine`, `F1Engine11`, `F2Engine`, effective 11-dim reduction.
- `01_fast_verify93.py` — 51-check fast-vs-full-D verification.
- `01_verify_baseline91.py` — independent baseline 29-check audit (run; writes `01_verify_baseline.json`).
- `f1_runner93.py`, `f1q_runner93.py` — multiprocessing exhaustive F1 runners (P12 and Q11).
- `03_f1_deep93.py` — deep fresh SA/ILS/beam/evolution framework (SA executed; other strategies prepared but not run to budget).
- `n18lib93.py`, `04_n18_runner93.py` — fast exact n18 evaluator + hitting-feasibility + exhaustive/deep n18 runner (prepared and smoke-tested; exhaustive 72,455 single-column and deep waves NOT run after finalize).
- `05_coset_spectrum93.py` — full coset spectrum script (n9 part/identity used; full n18 enumeration prepared, not completed).
- `06_f1f2_theorem93.py` — coset-mass/F1/F2 reduction numeric verification (run, all pass).

Outputs under `outputs/`: baseline audit, fast-evaluator verification, exhaustive F1 JSON/logs, deep SA worker/summary JSONs, theorem JSON/log, and `07_final_summary93.json` (machine-readable roll-up). `submission.json` duplicates the roll-up; `submission.md` is the human summary.

## 6. Honest limitations / not completed before FINALIZE

- Only the first deep SA wave completed (357,082 evals). ILS/beam/evolution waves and F2 exhaustive/deep searches were prepared but not executed after parent FINALIZE request.
- n18 exhaustive single-column (72,455 feasible reps), n18 pair/SA/evolution/beam waves, and full n18 coset enumeration were not run to completion (scripts ready).
- General non-triangular single-column replacement feasibility/formula was derived conceptually but no candidate wave was evaluated.
- Joint mixing + coordinate-order optimization for mixed matrices was not run; baseline interleaving neutrality was verified in the baseline audit.
- All claims are finite/search-local except the verified F1 reduction (which uses the fully computed n9 343-coset spectrum); F2 full-coset lower bound and global optimality are not proven. No all-n proof, no unconditional Θ(C7); corridor unchanged; EOH out of scope.
