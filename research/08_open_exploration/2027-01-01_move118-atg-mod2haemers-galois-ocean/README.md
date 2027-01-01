# Move 118 — Strategic Reset from *Arithmetic tensor geometry*: Mod-$2^q$ Haemers & Clique 3-Tensors, Galois $\sigma_3$ / Cut-MI / `Band`, & `Ocean` Two-Phase $\mathbb{R}^{81}$ Hull

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Strategic reset from *Arithmetic tensor geometry*: mod-$2^q$ Haemers & clique 3-tensors, additive Galois $\sigma_3$ / Cut-MI / `Band` consistency, and two-phase $\mathbb{R}^5$/$\mathbb{R}^{81}$ `Ocean` hull |
| Builds on | [`move117`](../2027-01-01_move117-opusa-685-k3excl-sep16/README.md), [`OCEAN_HULL.md`](../2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md), [`calibration_suite.py`](../../../scripts/calibration_suite.py) |
| Assumption it breaks | Drops Move 114–117 side-graph/finite-$d$/linear-LP drift (`Opus Thm A [6,85]`, linear `(C1)–(C6)`, `d=6 SEP16`) and tests three direct corridor mechanisms: (1) `Thm 2.1`/`Thm 8.1` two-error dyadic/mod-2 clique tensors, (2) additive Galois $\sigma_3$ trace transfer, `Cut-MI`/`(C7)` exclusion, and bitwise `Band` AC-3, and (3) `Ocean` free-`q` discrete Pareto + cross-round BPTT + full $\mathbb{R}^{81}$ public-completion hull. |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Execution:** Fast mode (`3` parallel workers, zero-matmul local single-threaded kernels, `0%` `wick` CPU protecting `r4`) + independent adversarial audit (`PASS` after fixing `σ_3(U_7^umbrella)` vs dual `M_7`, `w_3=0` idempotence / `I_{π_IS}` caveats, `R>=11-k` phrasing, and Track 3 external-scratch reproducibility caveat).
- **Strategic choice for Move 119:** Decide whether to spend 1 track certifying Track 3's sound `Ocean` margin jump (`+1.819e-5` rnd 1250 / `+2.242e-5` `K=15` BPTT+`ℝ^{81}`, heuristic `~+1.58e-14` in `t`, exact `2^{-192}` replay + committed standalone script) OR skip `10^{-14}` polishing and spend all 3 tracks on big-gap breakthroughs: (i) actual **primal `σ_3(U_7^umbrella)`** (`PSD`, `op = 2.8629 < 3.3177`) trace-transfer test, (ii) optimal complex-phase `w_3=0` bilinear idempotence at `d>=2` + density-coupled `Band` AC-3 / `H_0=2` hinge floor, and (iii) genuinely new nonlinear base atoms for `Ocean`.

### Independent question

Following Move 118's audited closures (finite `b=0` `H_{2,app}` on `C_7^2`, general `<a,b,c>` mod-2 3-tensors on `C_7^2` and single-wire `n<=5`, `(C1)–(C7) + d_⊥ >= 2 + O(1)` Cut-MI via `B_2+C_2`, plain `Band` AC-3 at `eps=0` via `I_3^n`, and `Ocean` `rot_helps=0/601` collapse at private splits): (1) does **primal** `σ_3(U_7^umbrella)` (`PSD`, `op = 2.8629 < 3.3177`) admit an additive `Thm 16.4` trace-transfer tensor family separating `C_7` from `C_5`; (2) does optimal complex-phase `w_3=0` bilinear idempotence (or density-coupled `Band` AC-3 at rate `> 3.0`) force `H_2^{fiber} >= c > 0` on true `{0,1}` codes; and (3) should we commit a standalone `2^{-192}` `Ocean` replay to certify `t > 3.258858884021` (`~+1.58e-14`) or hunt new nonlinear base atoms for `Ocean`?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | Move 118 status, Current decision, Evidence, Claims, Reproduction | yes |
| `phase1_moves/TRACK1_MOD2_HAEMERS_3TENSOR.md` | Track 1 (`S1/S3`): `H_{2,app}` `200|B|=980k` closure & mod-2 3-tensor Tao/flattening closure | yes |
| `phase1_moves/TRACK2_GALOIS_SIGMA3_CUTMI_BAND.md` | Track 2 (`S1`): `σ_3(U_7^umbrella)` vs `M_7`, `B_2+C_2`, `w_3=0` idempotence, `Band` AC-3, `H_0=2` | yes |
| `phase1_moves/TRACK3_OCEAN_TWOPHASE_R5HULL.md` | Track 3 (`S4`): `Ocean` zero-default, `R^5->R^2` collapse, BPTT + `R^81` gains, `H_5` typo | yes |
| `checks/check_track*.py` | Standalone single-threaded zero-matmul verifiers (`PASS`) | yes |

## Evidence

1. **M118.T1 — `S1/S3` Upper (`checks/check_track1.py`, `PASS`, `0.54s`):** `G_27` calibration passes (`I-A`: `rk_Q=rk_F2=7<9`; `I+A`: `rk_Q=27, rk_F2=7`). Proves Lemma 1 (`rk_F(I_a+E) >= a-m-floor(s/2)`) and exact `b=0` closure on `C_7^2` (`980` max 10-ISs, `vdeg=200`, `200|B|=980k` impossible for `1<=k<=9`, `UB_{2.1} >= 11.1111 > 11.0069` for all `q>=1`). Proves flattening + Tao slice-rank bound closing all single-wire mod-2 clique 3-tensors for `n=1..5` (`C_7^2`: `13.2403 > 11.0069`; window opens at `n=6: 1294.48 < 1333.51`) and all general `<a_s,b_s,c_s>` wire-sums on `C_7^2` (`sum_cuts <= 33 < 42`).
2. **M118.T2 — `S1` Upper (`checks/check_track2.py`, `PASS`, `7.35s`):** Audit resolves `σ_3` discrepancy: **primal** `U_7^umbrella = I + d_2 A_2 + d_3 A_3` IS PSD at `σ_3` (`(+1.274127, 0, 0, +2.862937 x 2)`, `op=2.862937 < 3.317667`, `σ_3(d_2)=-0.554958`), while **dual** `M_7 = I + u_1 A_1` is indefinite (`min eig=-3.048917`, `op=5.493959`). Dual `M_7` wake `erank_s3/s1` stays `0.70–0.85`; `Z[u_1]` quantization holds to `1.6e-15` (`min|N|=1`, `A_1: -1.74->-0.37`). Exact closed-form **`B_2 + C_2`** counter-model passes `7^4` FFT and closes `(C1)–(C7) + d_⊥ >= 2 + O(1)` Cut-MI (`H_2 = 0.313000/n -> 0`, `C_{2,L}` floor `0.004592`). Plain & `req_adj` `Band` AC-3 stay `SAT` down to `eps = 0.00` (since `I_3^n` achieves `eps = 0` at rate `3.0`). Live leads flagged with exact audit caveats: `w_3=0` bilinear idempotence (`0.0` vs exact `d=1` `0.121310`, `d>=2` optimal complex phases open), `I_{π_IS}/n` (`0.098–0.192` vs `0.0` on `C_5`, `p_mix`, and `I_3^n`), and `H_0=2` hinge drops (`0.024–0.128`, `0.50->13.60` vs `0.0` on `C_5`).
3. **M118.T3 — `S4` Lower (`checks/check_track3.py`, `PASS`, `0.90s`):** Audits `ocean_slots.json.xz` (`96/98` active terminal pairs `0` at `active=1149`, `98/98` `0` at `1181`), verifies `d6_M1120` `ACT16` (`ax0: 364`, `ax1..5: 322..324`, non-edge common max clique `357` at `(10,14)`), verifies `Sec 17` Laurent carry margins (`100%` `Z_49`, `20.4–100%` `Z_343`), and verifies `REPORT_LINEAR_UB.md` `H_5` typo (`(0,4): 2` gives `2` conflicts, `3` gives `0` conflicts / `343` words; file left untouched). External scratch `float64` run against SHA-256-verified `atoms.json` (sound per `OCEAN_AUDIT.md`, not yet re-executed inside `check_track3.py`) finds `rot_helps=0/601` (`R^5 -> R^2` collapse) and strict excess jumps at `t=3.258858884021`: `+2.071985e-05 -> +3.891026e-05` (`+1.819041e-05`, `22.44x` hull gain) at round `1250`, and `+5.377509e-05 -> +7.619816e-05` (`+2.242307e-05`) on `K=15` BPTT + full `ℝ^{81}` public completions (heuristic `~+1.58e-14` in `t`, pending `2^{-192}` replay).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M118.T1.1` (`G_27` `I-A` `7<9`, Lemma 1, & `b=0` `C_7^2` `200|B|=980k` Closure)** | `proved (written proof, independently reviewed)` | `TRACK1_MOD2_HAEMERS_3TENSOR.md` | `checks/check_track1.py` | `G_27`, `C_5`, `C_5^2`, `C_7`, `C_7^2` (`980` ISs) |
| **`M118.T1.2` (Mod-2 Clique 3-Tensor Flattening+Tao Closure `n<=5` & All `<a,b,c>` `C_7^2`)** | `proved (written proof, independently reviewed)` | `TRACK1_MOD2_HAEMERS_3TENSOR.md` | `checks/check_track1.py` | `C_5`, `C_5^2`, `C_7`, `C_7^2` (`13.2403`), `G_27` |
| **`M118.T2.1` (`σ_3(U_7^umbrella)⪰0` `op=2.8629` vs Dual `σ_3(M_7)` `op=5.4940` & `Z[u_1]` Quantization)** | `computer-assisted (exact arithmetic)` | `TRACK2_GALOIS_SIGMA3_CUTMI_BAND.md` | `checks/check_track2.py` | `I_3..d6_M1120`, `C_5^2`, `C_5^4` KF |
| **`M118.T2.2` (Exact `B_2+C_2` Counter-Model Closing `(C1)–(C7) + d_⊥>=2 + O(1)` Cut-MI)** | `proved (written proof, independently reviewed)` | `TRACK2_GALOIS_SIGMA3_CUTMI_BAND.md` | `checks/check_track2.py` | `7^4` FFT (`5.1e-17`), `H_2=0.313/n` |
| **`M118.T2.3` (`Band` AC-3 `SAT` at `eps=0` & `H_0=2` Hinge / `w_3=0` Idempotence Audit)** | `computer-assisted (exact arithmetic)` | `TRACK2_GALOIS_SIGMA3_CUTMI_BAND.md` | `checks/check_track2.py` | `C_5^2`, `C_5^4` KF, `I_3..d6_M1120`, `p_mix` |
| **`M118.T3.1` (`ocean_slots.json.xz` Zero-Default `96/98` / `98/98`, `ACT16`, `H_5` Typo)** | `computer-assisted (exact arithmetic)` | `TRACK3_OCEAN_TWOPHASE_R5HULL.md` | `checks/check_track3.py` | Pinned SHA-256, `d6_M1120`, `H_5` (`343`) |
| **`M118.T3.2` (`Ocean` `rot_helps=0/601` & Free-`q` Discrete `+1.819e-5` Rnd-1250 Gain)** | `numerical` | `TRACK3_OCEAN_TWOPHASE_R5HULL.md` | External scratch (`OCEAN_AUDIT`-sound; replay pending) | `cur_1249`, `t=3.258858884021` |
| **`M118.T3.3` (`Ocean` `K=15` BPTT + Full `ℝ^{81}` Completions `+2.242e-5` Gain)** | `numerical` | `TRACK3_OCEAN_TWOPHASE_R5HULL.md` | External scratch (`OCEAN_AUDIT`-sound; replay pending) | `cur_1249`, `K=15`, `~+1.58e-14` in `t` |

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/checks/check_track1.py && \
  python3 -B -W error research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/checks/check_track2.py && \
  python3 -B -W error research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/checks/check_track3.py
```
