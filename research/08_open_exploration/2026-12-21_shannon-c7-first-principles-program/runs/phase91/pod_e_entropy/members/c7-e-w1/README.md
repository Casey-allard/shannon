# c7-e-w1 (p91-w1) — Phase 91: n27 baseline verified exact; hitting-preserving triangular shear landscape explored; NO strict lower n27; finalized on parent FINALIZE NOW

**Status: FINALIZED (parent c7-pod-e issued FINALIZE NOW during the first deep wave). No strict lower n27 found. Current record remains `K27 = K18_D2069 ⊕ KORDER_D47`, rank 9, `D=97243`, pivots `[0,1,2,3,5,9,18,20,22]`, hitting bad `0/40353606`, `R_phi = 1.239113990876739144262741841359932888204363689366666…`. No `R_phi ≤ 0`, no new `D`, no propagation to n48/n51/n57/n60 (none triggered). Corridor unchanged; EOH out of scope.**

Pinned Python used for every run:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 1. Baseline verification — PASS 24/24 (`outputs/01_baseline.json`, `outputs/01_baseline.log`)

Script `scripts/01_verify_baseline27.py`, library `scripts/n27_lib.py` (self-contained; generalized Phase-90 w1 n9 fast evaluator to n=27, r=9).

- `K27 = blockdiag(K18, KORDER)` from the brief is already canonical RREF: rank **9**, pivots **`[0,1,2,3,5,9,18,20,22]`**, `rref_equals_input=True`.
- Factors: `K18` rank 6, pivots `[0,1,2,3,5,9]`, exact signed kernel `D18 = 2069`; `KORDER` rank 3, pivots `[0,2,4]`, `D9 = 47`.
- `D27 = D18 × D9` exact Cartesian product: **97243** distinct rows, all satisfy `K27 d^T = 0 mod 7`; weight histogram equals convolution of factor histograms; `D27` digest `205c020c8fc9070e5dd0b4d381f900b6e9fd3f79d182bb55204fe5e3d8ed20a6`.
  Weight histogram: `{0:1,3:4,4:6,5:16,6:30,7:68,8:118,9:192,10:384,11:672,12:1178,13:1976,14:3010,15:4390,16:6212,17:8348,18:10574,19:13280,20:15600,21:14660,22:9996,23:4740,24:1492,25:276,26:20}`.
- **Hitting all 40,353,606 nonzero coefficient vectors**: brute force over all `7^6` coefficient vectors of `K18` (`bad_rank6 = 0 / 117648`) and all `7^3` of `K9` (`bad_rank3 = 0 / 342`), plus explicit outer-OR enumeration of every one of the `7^9 = 40,353,607` pairs: `outer_bad_all = 1` (only the zero codeword), `n_covered_nonzero = 40,353,606`, `all_hit = True`. Independent bitset check agrees (`bad = 0,0`).
- Float metrics: direct n27 trie `R_phi = 1.2391139908769722`, `R2 = 0.6637649222975561`, `R_J = 0.45875967978490717`, `R_full = -0.4906577900703484`; additive factor sum `R_phi = 1.2391139908767357` (diff `2.36e-13`, floating-order rounding; w5's full trie float `1.2391139908767528`).
- Decimal (prec 80/160/230, independent additive component tries over `D18`, `D9`):
  - `R_phi = 1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621346368408035…`
    Matches the Phase-90 Decimal180 record token to 178 decimals; the last recorded digit is a carry from the factor Decimals; our higher-precision recomputation agrees with Pod V w1's independent value `…213463684080357…`.
  - `R2 = 0.66376492229732290138057619914217757984469497476335338874899238088768703048239967527634930868396302576676180607230223890919692263… > 0`.
- **Interleaving neutrality verified directly**: 5 random interleavings of the 18- and 9-coordinate blocks give `R_phi` difference `[0.0, 0.0, 0.0, 0.0, 0.0]` from the block-ordered trie (additivity of the two factor tuples for any interleaving preserving within-block order).

## 2. Hitting-preserving triangular shear families (fresh seed 910211)

A triangular matrix `[[A,B],[0,C]]` or `[[A,0],[Dblock,C]]` with diagonal blocks `A=K18`, `C=KORDER` hitting is hitting for every off-diagonal block: for any nonzero coefficient pair `(c1,c2)`, if `c1≠0` the first diagonal codeword hits, otherwise `c2≠0` and the second diagonal block hits. Rank 9 is preserved; `D` changes freely.

- **Lower family** `K=[[A,0],[Dblock,C]]`: `Dblock` canonical modulo `row(A)` has 36 free parameters `P∈F7^{3×12}` on the 12 free columns of `A` (`scripts/n27_lib.py: LowerShear`).
- **Upper family** `K=[[A,B],[0,C]]`: 36 free parameters `P∈F7^{6×6}` on the 6 free columns of `C` (`UpperShear`).
- `P=0` recovers the baseline D set exactly for both families (`same rows True`, `D=97243`, `R_phi` same within 1e-13).

### Completed exact probe results (`outputs/02_probe_shear_summary.json`)

1. **Exhaustive single-entry shears, both families, all 6 nonzero values per parameter = 432 exact evaluations** (`outputs/02_probe_shear.log`):
   - Lower: 216 evaluations, best `R_phi = 1.266689147257991` at `P[0,5]=2` (`D=100479`, `R2=0.6968974944499493`); all strictly above baseline.
   - Upper: 216 evaluations, best `R_phi = 1.3642360206375068` at `P[4,0]=2` (`D=96971`); all strictly above baseline.
   - **0 below baseline.**
2. **Coordinate descent from the best lower single-entry shear** (all 216 single-coordinate neighbor values screened per sweep): the only improving move sets `P[0,5]` back to 0, returning to `P=0` baseline; next sweep has no improving move. Hence `P=0` is a strict coordinate-wise local minimum of the lower shear family (consistent with exhaustive single-entry scan: every single-coordinate neighbor of `P=0` is worse).
3. **Random shear smoke probes** (dense/sparse): lower dense `R_phi=1.510766304` (`D=118807`), lower sparse `1.445102946` (`D=120813`), upper dense `2.211563504` (`D=155143`), upper sparse `1.67242111` (`D=100759`) — all far above baseline. Mechanism: any nonzero shear destroys the Cartesian-product trie determinism that gives zero conditional-`phi` levels in the additive baseline, inflating `R_phi`.

### Not completed (finalize instruction)

The multi-start random-sparsity sample + coordinate-descent **deep wave** (`scripts/02_probe_shear.py`, pool of 6, seed 910211) was stopped in step B when the parent issued `FINALIZE NOW`. No full-budget SA/ILS/beam/evolution deep search, no exhaustive two-entry/column-surrogate sweep, and no joint shear+order optimization were completed. `scripts/02_probe_shear.py` and `scripts/shear_worker.py` are the ready-to-run framework for that continuation; they are not claimed as completed results. `02_probe_shear.log` contains only the completed step-A line plus worker BrokenPipe tracebacks from the stop.

## 3. Deliverables / files

- `scripts/n27_lib.py` — exact n27 library: RREF/rank/pivots over F7, `D18`/`D9`/`D27` builders, exact float trie stats, Decimal trie stats, rank-6/rank-3 hitting masks & exhaustive coefficient-vector checks, `LowerShear`, `UpperShear`.
- `scripts/01_verify_baseline27.py` — baseline audit (24/24 PASS).
- `scripts/shear_worker.py`, `scripts/02_probe_shear.py` — multiprocessing shear-family evaluator / landscape probe framework.
- `outputs/01_baseline.json`, `outputs/01_baseline.log` — full baseline evidence.
- `outputs/02_probe_shear_summary.json`, `outputs/02_probe_shear.log` — completed shear probe evidence.
- `submission.json`, `submission.md` — machine/human summary.

## 4. Verdict and limitations

- **NO strict lower n27**, **NO `R_phi ≤ 0`**, **NO new record**, **NO propagation** (n48/n51/n57/n60 unchanged; n27 baseline retained).
- Finite verified baseline audit + exhaustive single-entry shear probes (432 evals) + one coordinate-descent confirmation only; deep multi-start full-budget search was not completed before the parent-issued finalize. No global optimality proof, no all-n proof, no unconditional Theta; corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged.
- `PHASE90_SYNTHESIS.md` was not present in the runs tree; used `phase90/pod_e_entropy/PHASE90_RESULTS.md`, Phase-90 w1/w2 READMEs/scripts and Phase-91 Pod S results for context.
