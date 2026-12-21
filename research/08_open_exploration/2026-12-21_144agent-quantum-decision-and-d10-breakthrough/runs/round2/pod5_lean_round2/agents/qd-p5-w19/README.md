# qd-p5-w19 — Round 2: `rational_farkas` SDP Farkas semantics + corrected C7⊠² V_Q model-binding readiness

**Agent:** `qd-p5-w19` (Pod 5, Round 2, task-45). **Tree:** `tree-a7e8c2de89848c9d`.
**Primary Lean file:** `qd-p5-w19.lean` (Lean 4.32.2, `Init` only, exit `0`).
**Source sha256:** `47020f1438059dc53f39ce71352e4782bde67827999132f1592b31987bb95d9b`.
**Compile:** `cd <this dir> && /opt/homebrew/bin/lean qd-p5-w19.lean > compile.log 2>&1`.
**Audit:** `model_binding_audit.py` → `model_binding_audit.json` (50/50 checks ok).
**Status: READINESS DELIVERED; NO certificate exists; no pre-fix or exclusion claim.**

## What is new in Round 2

Round 1's generic SDP Farkas semantics is retained verbatim (32 declarations:
`fsum`, `tracePair`, `IsPSD`, `IsGramPSD`, `affine_psd_contraction`,
`sdp_infeasible_of_farkas`, `linear_farkas_elimination`, 2×2 rational toy, ...).
Round 2 adds the **`rational_farkas` system form** matching
`checks/verify_rational_farkas.py` v1.1.0 (`manifest_kind: rational_farkas`,
`system.psd_blocks` / `free_variables` / `rhs`, three Farkas conditions):

* `Pod5.RFSystem` — system record: `B` PSD blocks of sizes `n b`, `V` free
  variables, `L` equations:
  `Σ_b <C b k, X b> + Σ_v F v k * z v = rhs k`.
* `Pod5.RFSystem.slack P y b` — `S_b(y) = Σ_k y_k C_{b,k}`.
* `Pod5.RFSystem.FarkasCert P y` — (i) `∀ b, IsGramPSD (slack y b)`,
  (ii) `∀ v, Σ_k y_k F v k = 0`, (iii) `Σ_k y_k rhs k < 0`.
* `Pod5.RFSystem.Feasible P X z` — `∀ b, IsPSD (X b)` and all equations hold.
* `Pod5.tracePair_slack_eq` — `<S_b(y), X_b> = Σ_k y_k <C_{b,k}, X_b>`.
* `Pod5.farkas_sum_identity` — on feasible `(X, z)` and stationary `y`,
  `Σ_b <S_b(y), X_b> = Σ_k y_k rhs_k`.
* **`Pod5.rational_farkas_infeasible`** — a Farkas certificate for `P` implies
  `¬ ∃ X z, P.Feasible X z` (native `infeasibility_farkas` semantics).
* `Pod5.not_feasible_and_farkas` — feasible point and Farkas certificate cannot coexist.

Scalar field remains generic (arbitrary linearly ordered field via
`Lean.Grind.Field` + `Std.IsLinearOrder`/`LawfulOrderLT` + `Lean.Grind.OrderedRing`;
`Rat` instantiated in the Round-1 toy).

## C7⊠² V_Q degree-4 model binding (audit)

Audited (read-only) Pod 1 package:
`runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w10/outputs/vq_exact_package/`.
`MODEL_BINDING_AUDIT.md` + `model_binding_audit.py/json` verify, from exact on-disk
bytes and canonical objects:

* `vq_system.json` raw/canonical sha256 `8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3`;
  `blocks_sha256 = c305aea9eb7361ae3b61ff0ad1267979a258655536c8f41cf0076dd06460d73e`;
  `equations_sha256 = 1e51b08769a6729f8e19e9b3e39dc11cdf1e067988189d78da3b0170406d8d3a`.
* `model/VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a` (corrected
  float model, prefix `ab7f1a54…`, erratum sign convention recorded inside);
  `model/VQ_exact_rational_SHA256.json` sha256 `784c7ece86cfe7ac0e9f6a327c8b9e5e88b4871d65ad4f284433dd889a59e17a`.
* Shape: **76 PSD blocks** = **32 dual slack blocks `Y_k`** (sizes
  `[42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48, 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]`, max **96**) + **44 1×1 `lambda_j` blocks**;
  **749 sparse free `y_eq` variables** (nnz 12864);
  **L = 4958 equations** = 4957 stationarity + 1 normalisation.
  These match Pod 1's `VQ_BINDING.md`/`binding.json` and the corrected
  `VQ_MODEL_INTERFACE.md` (do NOT use pre-fix `+R` exports).
* Pre-fix hash prefixes `d31132f7…`, `e856cdd3…`, `ff7e1246…` are rejected by the
  audit (none is an accepted system/model hash).
* The shipped `rational_farkas_manifest.json` is `claim_type: diagnostic`,
  `certificate.kind: feasibility_primal` with empty blocks, `rhs_last = "1"`
  placeholder; `pod6_verifier_report.json` is `null`. **No exclusion certificate
  exists**; the audit records that honestly (`certificate_status`).

Encoding note: Pod 1's system is the **dual-feasibility** encoding
(`feasibility_primal` / `feasibility_certificate`): a feasible point `(Y, λ, y_eq)`
with `λ ≥ 0` (1×1 PSD blocks), stationarity and `rhs_last = −D > 0` is a Farkas
witness proving the primal V_Q SDP infeasible. Native `infeasibility_farkas`
(`RFSystem.FarkasCert` + `rational_farkas_infeasible`) is the other verifier
encoding; both are supported by the Lean system-form semantics. Details in
`MODEL_BINDING_AUDIT.md`.

## Verification evidence

* Fresh `/opt/homebrew/bin/lean qd-p5-w19.lean`: exit `0`; `compile.log` =
  all 39 `#print axioms` lines; `axioms.log` identical; `exit_code.txt` = `0`.
* Axiom union: `{propext, Classical.choice, Quot.sound}`; no `sorry`, no
  `native_decide`, no `#eval`, no custom axiom; static scan clean; imports `Init` only.
* Strict verifier v1.1.0 `--manifest lean_manifest.json --rerun-lean`:
  `ok: true`, `accepted: true`, `status: "verified"` for claim
  `pod5r2-qd-p5-w19`, 39 declarations, 0 failed checks (`verifier_result.json`,
  `verifier.log`).
* `model_binding_audit.py`: 50/50 checks ok (exit 0).
* Declaration count: 32 Round-1 declarations + 7 Round-2 = 39
  (`RFSystem.slack`, `RFSystem.FarkasCert`, `RFSystem.Feasible`,
  `tracePair_slack_eq`, `farkas_sum_identity`, `rational_farkas_infeasible`,
  `not_feasible_and_farkas`).

## Honest status / blockers

* **No certificate exists yet** for the corrected V_Q strengthened m=11 model
  (Pod 1's system ships as a diagnostic template; SCS is diagnostic only).
  The Lean module is ready to certify a rational `rational_farkas` manifest the
  moment a valid rational dual is supplied; any future claim must rerun the
  Pod-6 verifier and discharge `IsGramPSD` factors + exact stationarity in Lean.
* No `α*(C7⊠2) ≤ 10` claim is made here; no pre-fix (+R) exports are used.
* Blockers: none (readiness deliverable complete).

## Files

`qd-p5-w19.lean`, `compile.log`, `axioms.log`, `exit_code.txt`,
`lean_manifest.json` (`claim_id: pod5r2-qd-p5-w19`), `README.md`,
`MODEL_BINDING_AUDIT.md`, `model_binding_audit.py`, `model_binding_audit.json`,
`verifier_result.json`, `verifier.log`, `submission.json`.

## 5. Open caveat for any future certificate (w06 vs w10 RHS/normalisation convention)

The audit above pins the exact bytes/hashes and shape of `qd-p1-w10`'s
**diagnostic** package as shipped. It does not assert that this template is
already the right normalised system for a real certificate. `qd-p1-w06`
(`agents/qd-p1-w06/outputs/ALIGNMENT_NOTE_w10.md`) flags that the packaged
stationarity rows have RHS `0` and the last (tau) row has `rhs_last > 0`,
requiring `D < 0`; yet for the corrected VQ model `b_ineq >= 0` (only
`b_ineq[1]=1`), `S0 >= 0` (only `old:M2_triv (0,0)=1`), `lambda >= 0`,
`Y_k >= 0`, so `D >= 0` always — the packaged dual-feasibility system would
be infeasible for every PSD certificate and can never yield
`accepted=true`. The homogenised exclusion needs the normalisation
`p = x_0 = 1` coupled via `y_N = -1`: stationarity RHS `c = e_p` (i.e.
`rhs = [1,0,...,0]`), last row RHS `0`, objective carried by `y_N < 0`.
Any future `rational_farkas` package must reconcile this convention and
recompute its canonical hashes before a Lean certificate is instantiated.
`Pod5.RFSystem` is convention-agnostic (arbitrary `rhs`, `L`), so the Lean
system-form semantics covers the reconciled system unchanged; the hash
pinning and 50/50 audit in this directory refer to the existing diagnostic
w10 package only.
