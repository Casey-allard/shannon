# Pod 4 Upper — Round 2 (R2-5) coordination

Tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod4`, `lq-reallocate`; shared task
**`task-32`**; order **SYNC_01.md §R2-5**.
Lead: `lq-pod4-upper`. Existing 12-seat roster: lead + `lq-p4u-w01` …
`lq-p4u-w11` (no new workers, no further spawning).

## R2-5 order (verbatim intent)

Continue targeted degree-4: solve the minimal explicit `2×2` clique-localizer
lift (**4,957 vars / doubled blocks**) with **CLARABEL** on unloaded CPU, or a
sector reduction; emit an **`npa_degree4` manifest** with `threshold=11`,
positive margin `>= 1e-6`, primal+dual residuals, PSD block receipt hashes,
claimed objective/min eigenvalue. Alternative exact/interval dual. Gap Lemma:
prove the strip inequality `Tr V_{P_a} <= 3` / `S_a >= 1` or find an exact
counterexample; do not claim `alpha*(C7^2) <= 10` without a verified receipt.

## Hard rules (Round 2)

- **Write ONLY under**
  `runs/round2/pod4_upper_round2/agents/<your-name>/`.
  Never modify Round-1 files or any other path. No git operations.
  Round 2 may **read** all Round-1 artifacts (read-only) and the shared
  verifier; do not write outside your Round-2 directory.
- Environment: prefix every Python run with `CUDA_VISIBLE_DEVICES=""`; use
  exactly `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; add
  `PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`.
  Do not install packages. No GPU/wick. No OR-Tools.
- **CLARABEL is required** for any SDP certificate; SCS is diagnostic only and
  **no SCS-only claims**. No claim of `alpha*<=10` without a verified
  `npa_degree4` manifest / exact certificate.
- Save artifacts continuously: scripts, captured outputs, `README.md`,
  `submission.json` (agent, pod `pod4_upper_r2`, seat, task, claim, status,
  scripts, outputs, files, falsifier, closed_bucket_check, evidence,
  verified_by). Raw primal/dual vectors and dual slack matrices from any solve
  must be saved (`.npz`/`.json` + sha256) so independent receipts and the
  manifest can be built.
- Work fast and targeted; no new broad searches. Report honestly success or
  failure.

## Round-1 assets to reuse (read-only)

- `runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w05/`:
  `direct_sdp.py` (direct CLARABEL conic layer, realification, receipts),
  `npa3_data.py`, `clique_data.py` (builds old degree-3 + modes
  `X,E,HE,HmB,K`; `K` = full w06 master localizer SDP, 4,957 vars),
  `d4_conditioning.py` (`--stage deg4 --mode K --m 11 --tasks maxp` etc.).
- `runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06/`:
  `clique_localizers.py` (exact definitions, `solve_m`, direct assembly
  `assemble_direct_model`, `solve_direct_clarabel`, orbit counts 20/1463/3082),
  `notes/DEFINITIONS.md`, `outputs/clique.json`.
- `runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w02/scripts/run_clique_lift.py`
  (wrapper around w06 solve_m).
- `runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w04/`:
  `explicit_sdp.py`, `exact_rational.py`, `npa2_explicit.py`,
  `dual_receipt.py`.
- `runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w11/`:
  `receipt_checker.py`, `baseline_clarabel_rerun.py`.
- `runs/round1/pod4_quantum_alpha/upper/ROUPER_REPORT.md/json`.
- Shared Pod-6 verifier:
  `checks/verify_lower_and_quantum.py --schema` (npa_degree4 format), do not
  edit it.

## The minimal explicit lift (target)

From Round 1 (w06/w02/w05), for `Q0={(0,0),(0,1),(1,0),(1,1)}`,
`B_i=A_i(Q0)=sum_{u in Q0} A_i^u`:

- Old degree-3 blocks: 392 variables, ten localizer blocks
  `[21,10,6,3,12,6,12,6,24,12]` + degree-2 blocks `[50,49]`.
- New master localizer
  `K_i(Q0) = [[L_{H^2}, L_{H B_i}], [L_{B_i H}, L_{B_i^2}]] >= 0`
  (equiv. `L_{(cH+dB_i)^2}>=0` for all real c,d); new functionals
  `X[b,c]=tau(A_b H^2 A_c)`, `T[b,c]=tau(A_b H B_0(Q0) A_c)`,
  `E[b,c]=tau(A_b B_0(Q0)^2 A_c)`.
- Symmetry `H0=S_{m-1} x D4(Q0)`; doubled blocks (realified)
  `[42,20,12,6,24,12,24,12,48,24]`; new parameters: X 20 real, E 1463 real,
  T 3082 real; **total 4,957 variables**.
- Normalization: `tau=Tr/d, tau(1)=1, tau(H)=1/d`; `tau(HX)=tau(X)` is NOT
  valid; `Sigma_i A_i(Q) <= H` is FALSE; use only valid facts and
  `R_Q^2>=0` (not `R_Q>=0`).
- `m=10` is the feasible calibration (`p~1/49`); `m=11` is the decision
  (exclude `m=11` requires dual objective `< 11` with margin `>=1e-6`).

## Seat assignments (Round 2, distinct)

| seat | agent | R2 task |
|---:|---|---|
| 1 | `lq-p4u-w01` | Equality/rank elimination + exact structural validation of the 4,957-var K lift; export reduced sparse model data + exact counts; support tractability. |
| 2 | `lq-p4u-w02` | Run the smaller valid lifts (mode `X`, `E`, `HE`, `HmB` if possible) with direct CLARABEL at m=10/m=11 to get a first upper bound / calibration; bisection/fixed-p at m=11; write receipts. |
| 3 | `lq-p4u-w03` | Independent verification of the Round-2 K-lift SDP structure and any solution/receipt; verify block spectra/equalities/objectives/residuals from saved arrays; cross-check manifest. |
| 4 | `lq-p4u-w04` | Exact/interval dual certificate from the Round-2 CLARABEL dual: rational rounding/PSD shift, interval eigenvalue margin, exact primal if m=11 feasible. |
| 5 | `lq-p4u-w05` | **PRIMARY solver**: copy Round-1 direct_sdp/clique_data/d4_conditioning into Round-2 dir; solve full K lift with direct CLARABEL: m=10 calibration then m=11 `maxp` (plus phase-I/fixed-p/scaled as needed); save primal/dual vectors, dual slack matrices, status/objectives/residuals/min-eigs/hashes. |
| 6 | `lq-p4u-w06` | Independent direct-CLARABEL assembly of the full K model (sparse, scaled) + parallel m=11 attempt; export exact SDP block/equality matrices (`share/` or own outputs) for manifest/verification; compare with w05. |
| 7 | `lq-p4u-w07` | Gap strip inequality: continue proof of `Tr V_{P_a}<=3` / `S_a>=1`, or exact counterexample; refine/prove operator inequalities valid for indefinite `R_Q`. |
| 8 | `lq-p4u-w08` | Strip/Gap exact counterexample search and projection-family sharpening; check whether any strip-local/global operator configuration gives `>3` (exact matrices), or prove restricted impossibility; also test low-dim GNS polishing only if quick. |
| 9 | `lq-p4u-w09` | Round-2 audit + prior-art check: verify R2-5 claims against outputs; align K-lift formulation with `npa_degree4` schema; produce evidence ledger and no-overclaim audit. |
| 10 | `lq-p4u-w10` | Analytic/operator route for strip inequality (e.g. prove `sum rank P_b <= 3d` for cyclic orthogonal projections or derive a global inequality); alternative restricted dual ansatz for the degree-4 SDP. |
| 11 | `lq-p4u-w11` | Receipt check + `npa_degree4` manifest builder: run `receipt_checker.py`, construct manifest with threshold=11/margin/residuals/PSD hashes from w05/w06 data, run Pod-6 `checks/verify_lower_and_quantum.py`; final red-team audit. |
| 12 | `lq-pod4-upper` | Lead: independent run of minimal K lift in own dir, integration, R2 report, scope/status ledger. |

## Deliverables

`runs/round2/pod4_upper_round2/`:
`ROSTER.json` (12), `ROUPER_REPORT_R2.md/json` (or `ROUND2_REPORT`),
12 agent dirs each with `submission.json`, `README.md`, runnable scripts,
captured outputs. If a CLARABEL `npa_degree4` certificate is obtained, include
the manifest + raw matrix files + sha256 and the Pod-6 verifier result.
