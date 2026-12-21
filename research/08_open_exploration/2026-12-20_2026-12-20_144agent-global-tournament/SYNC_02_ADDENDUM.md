# SYNC_02_ADDENDUM — late targeted audit of `P3-W23-EDGE-SHELL-GIBBS-KL`

**Timeline:** tree `c5f2cc0dd3e255de`; tasks `r2-late-audit,r2-sync`; shared task `task-21` (reopened and completed after this addendum).  
**Gate:** `checks/verify_candidate.py` `2026-12-20-v7`, sha256 `428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`, selftest 17/17 (unchanged).  
**Trigger:** Pod 3 lead's late audit landed 19:46 at `runs/round1/pod3_globald/POD3_SUMMARY.md`, `p3_lead/README.md`, `p3_lead/submission.json`, `p3_lead/output.json`, reporting unrostered backup worker `p3_w23` candidate `P3-W23-EDGE-SHELL-GIBBS-KL` under `runs/round1/pod3_globald/p3_w23/`.

## Verdict

**EXCLUDED from official survivor counts — unrostered backup, gate-only, no Θ(C₇) bound, not a proof-verified survivor.** All official Round-1 and Round-2 verdicts are unchanged; this candidate is outside both official counts. No addendum to the master obstruction map is proposed.

## 1. Candidate identity and evidence

| Field | Value |
|---|---|
| Candidate ID | `P3-W23-EDGE-SHELL-GIBBS-KL` |
| Species | `species1` (metric `edge_shell_gibbs_kl_b1_nats`, higher-is-better) |
| Directory | `runs/round1/pod3_globald/p3_w23/` (top-level backup dir; `quarantine_backup/p3_w23/` also exists as an empty placeholder) |
| `manifest.json` sha256 | `4f8e822a8fe69285607bdd4e896d1ca3ffba5bc51ea8b0c3db785ede52cd9d14` |
| `evaluate.py` sha256 | `79988ad593937a42aaa4d4c87f5d14bb42de8e5d01a75f9370ce70957ede117b` |
| `output.json` sha256 | `1ba59564296866c9bd22e74f5ac33a8364990989c01fa26224b0c83d51da9702` |
| Shipped `gate_result.json` | gate `2026-12-20-v6`, `passed:true`, `failed_checks:[]`, 21 checks |
| Pod 3 lead classification | `UNROSTERED:P3-W23-EDGE-SHELL-GIBBS-KL`; `class: certified_necessary_condition_not_theta_obstruction`; `official:false` |

## 2. Independent gate and evaluator verification (Pod 6)

- **Fresh gate v7 rerun (new process, `python3 -B -W error`, env locked):** exit `0`, wall `0.550 s`, verifier run `0.493 s`, `gate_version:"2026-12-20-v7"`, **`passed:true`, `failed_checks:[]`, 21/21 checks**. The shipped record is v6 and therefore stale by version, but the fresh v7 rerun confirms the pass.
- **Evaluator determinism/evidence:** two fresh `evaluate.py` runs both exit 0, are byte/JSON-identical, match shipped `output.json`, and match `gate_result.raw_output`; the independent Pod-6 v7 Species-1 check agrees (`passed:true`).
- **Exact fresh values:** `d4=0.04754345952532635`, `d5=0.04071166243376645`, `d6=0.03209266518359222`, `d7=0.02394670807700905`.
- **Baselines / ratios:** vs exact `(3/7)^d` = 81/2401, 243/16807, 729/117649, 2187/823543 → ratios **1.4093×, 2.8158×, 5.1792×, 9.0174×**; all four pass the v7 exact-rational `> (3/7)^d(1+1e-9)` headroom check.

This confirms the numeric gate pass; **a formal gate pass is not a proof of a Θ bound.**

## 3. Roster-exclusion and disqualification audit (independently confirmed)

- **Unrostered/quarantined backup:** `ROSTER.json` has headcount 24 and 24 members; `p3_w23` (underscore) is **not** a member; the official `p3-w23` (hyphen) is a different worker (`workers_lead/p3-w23`, artifact validation) with no candidate under `candidates_lead/`; `P3-W23-EDGE-SHELL-GIBBS-KL` is **not** among the 17 official `candidates_lead/*` manifests; the candidate directory is a top-level backup `p3_w23/` (not under `workers_lead/`), with an empty `quarantine_backup/p3_w23/` entry. Pod 3 lead's `POD3_SUMMARY.md` / `p3_lead/README.md` explicitly exclude it from the official 24-member roster.
- **Assumes irrational `|I| = vartheta(C₇)^d`:** `evaluate.py` sets `m_val = VARTHETA_C7 ** d` (`denom = 7^d/M − 1`). At 60 digits, `vartheta(C₇)^d` is non-integer for all d=4..7: `121.152193205291892…`, `401.942658501070650…`, `1333.511977361805620…`, `4424.148957960519807…` (fractional parts `0.152193…`, `0.942659…`, `0.511977…`, `0.148958…`). Hence the hypothesis “0–1 independent set of size `vartheta(C₇)^d`” is vacuous for literal finite sets at d=4..7; the candidate conditions on a non-integer cardinality.
- **Positive on tight C₅ @ √5 (not C₇-specific):** reproduced by executing the candidate's own dual solver for q=5, ρ=√5: **0.01542131905028743, 0.012018850384110102, 0.008649760608193446, 0.005916471505230447** at d=4..7, matching `analysis_output.json` and the shipped diagnostics. A functional strictly positive on the tight C₅ calibration (Θ(C₅)=√5) does not obstruct Θ(C₇)=ϑ(C₇).
- **Flat minimizer / slack Fourier cap:** fresh output diagnostics give `max q*/cap = 0.0298124865, 0.0128215136, 0.0060429169, 0.0031797439` for d=4..7 — the pointwise Fourier cap is completely slack.
- **Bucket-25 dual, no Θ claim:** the manifest/submission state the constraints are the exact Fourier dual of S_d-averaged degree-2 edge-zero equations on B≥1 (closest buckets `[3,7,9,21,25]`), relaxing Booleanity to P_d(ϑ) removes the equalities, and the candidate itself sets `proves_theta_c7_below_vartheta: false` and says it “does NOT prove Θ(C₇)<ϑ(C₇).” Its certification is at most a necessary spectral non-uniformity condition, with float64 `log-sum-exp`/`exp` (not interval/Lean certified).
- **No Θ(C₇) upper bound:** Pod 3 lead reports `0` Θ(C₇) upper bounds among official and unrostered Pod 3 outputs; this audit agrees.

## 4. Official verdicts unchanged

- `SYNC_01` and `SYNC_02` official counts are **unchanged**: Round-1 135 manifests / 34 formal v6 passes / **0 proof-verified survivors**; Round-2 50 manifests / 5 formal v7 passes (T4 3 + `P3-BOHR-LINF` recheck + `POD1C-FINITE-POSET-ANSATZ` recheck) / **0 proof-verified survivors**.
- `P3-W23-EDGE-SHELL-GIBBS-KL` is **not** added to T-4, `candidates_lead/`, official candidate counts, survivor counts, or `MASTER_OBSTRUCTION_MAP_APPEND_02.md`.
- No new Lean files; Pod 5 remains on standby; master map and all other pods' files were not modified; repo `scratch/` remains `.gitkeep` only; no commits/pushes.
- `SYNC_02.json` is updated only by appending a `late_addendum` object recording this excluded candidate; all original official fields/counts remain intact.

## 5. Evidence / reproduction

- Pod 6 script: `runs/round1/pod6_redteam/late_audit_p3w23.py` → `late_audit_p3w23_results.json` (8/8 assertions pass), exact stdout `late_audit_p3w23.stdout.txt`.
- Candidate files: `runs/round1/pod3_globald/p3_w23/{manifest.json,evaluate.py,output.json,gate_result.json,analysis_output.json,README.md}`.
- Pod 3 lead evidence: `runs/round1/pod3_globald/POD3_SUMMARY.md`, `p3_lead/{README.md,submission.json,output.json,gate_reruns/}`, `ROSTER.json`.
- Gate: `checks/verify_candidate.py` v7 sha256 `428ac551…`, selftest 17/17.
