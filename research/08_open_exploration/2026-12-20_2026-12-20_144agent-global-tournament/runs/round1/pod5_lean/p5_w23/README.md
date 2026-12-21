# `p5_w23` — Master Lean 4 Staging Library Index & Verification Audit

**Pod:** `pod5_lean`  
**Role:** Verify every top-level `.lean` file in `runs/round1/pod5_lean/staging/`, audit imports/axioms/suspect tokens, document exact theorem names, cross-dependencies, and `ShannonC7/` integration mapping once Mathlib is cached.  
**Toolchain:** Lean 4.32.2 (`arm64-apple-darwin24.6.0`, commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`), core/`Init` only.  
**Deliverables:** [`STAGING_INDEX.md`](STAGING_INDEX.md), [`staging_index.json`](staging_index.json), [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json).

## Exact Verification Outcome (Snapshot `2026-12-21T01:17:00Z` / local `2026-12-20`)

*(See [`output.json`](output.json) for exact `generated_at_utc` and full compiler logs.)*

- **21 / 21** top-level `.lean` files in `pod5_lean/staging/` passed `/opt/homebrew/bin/lean <file>` with exit code 0 (`20` substantive standalone modules across Waves 1–4 + `1` comment-only placeholder `ShannonC7.lean`).
- **24,793 lines** (`1,113,200` bytes), **1,993 theorems/lemmas** (**1,872 public**), **784 defs/abbrevs**, **52 structures/classes/inductives**.
- **0 external imports** (0 cross-file import edges; standalone `Init` only).
- **0** `sorry`, `admit`, `axiom`, `unsafe`, `partial`, `native_decide`, `ofReduceBool`, `ofTrustCompiler`, `trustCompiler`, `sorryAx`, `implemented_by`, `extern`, or `opaque` tokens in stripped code.
- **433** in-file `#print axioms` checks parsed (plus **8** read-only `--stdin` probes on `Base.lean` and `DualSubspaceMul3.lean`, which omit in-file `#print axioms`), all strictly within standard kernel axioms `[Classical.choice, Quot.sound, propext]`.
- **0** top-level namespace collisions (nested sub-namespaces `SimpleGraph`, `QRat`, `Q`, `RatQ` are reused inside distinct outer namespaces and documented in [`STAGING_INDEX.md`](STAGING_INDEX.md) §3.2–3.3).
- Read-only `staging/ShannonC7/` mirror has 59 `.lean` files matching root `ShannonC7/` (74 `.lean` files) identically except `ShannonC7/Tests/`.

## Status Breakdown: Proved vs. Conditional/Arithmetic vs. Killed

- **Proved (Lean 4.32.2, standalone `Init` only):**
  - Core graph/product/power infrastructure (`Base.lean`, `DualSubspaceMul3.lean`, `DiscreteParsevalZ7.lean`).
  - Target (b) Vrana axioms 1–3 & pyramid cap (`VranaValidity.lean`, `VranaKronecker.lean`, `VranaCohom.lean`, `PyramidCapC7.lean`).
  - Target (a) exact all-`d` `Ψ_d = Φ_d + E_edge` decomposition (`OptimalFacePsi.lean`) and conditional soundness reduction `uniform Φ_d(ρ) < 1 ⇒ Θ(G) ≤ ρ` (`UniformPhiImpliesTheta.lean`).
  - Calibration witnesses & exact arithmetic (`CalibrationCodes.lean`, `ComplementDualityW32.lean`, `ZrhoRing.lean`, `Species1CertVerifier.lean`, `Species2CertVerifier.lean`).
  - Formal obstruction/kill certificates (`Bucket15Biorthogonal.lean`, `Bucket16HaemersSubmod.lean`, `Bucket19HoleCounting.lean`, `Bucket23SchattenLock.lean`, `Bucket26SchurRep.lean`, `LocalConditioningDecay.lean`).
- **Only numerical / unproved (NOT in staging):**
  - The open hypothesis `Φ_d(ρ) < 1` for all `d` at some `ρ < ϑ(C_7)`, and the existence of a global Vrana corner achieving `c(C_7) > 1/ϑ(C_7)` with `c(C_7bar) ≤ 1/(7 c(C_7))`.
- **Killed (confirmed formally in staging, matching `MASTER_OBSTRUCTION_MAP_2026-12-20.md`):**
  - Bucket 15 biorthogonal Lovász handles (`Bucket15Biorthogonal.lean`).
  - Bucket 16 fractional/submodular Haemers rank lock at `7/2` (`Bucket16HaemersSubmod.lean`).
  - Bucket 19 `2^d`-cube hole-counting / parity defect (`Bucket19HoleCounting.lean`).
  - Bucket 23 Weyl + Haemers Schatten-`p` quasi-norm lock at `≥ n/2` (`Bucket23SchattenLock.lean`, with explicit counterexample showing un-squared `∑ σ_j^{1/2} ≥ n/2` fails without a spectral cap or unit lower bound).
  - Bucket 26 Schur-product degree-4 frame superoperator (`Bucket26SchurRep.lean`).
  - Bucket 27 fixed-level Terwilliger/Lasserre-`k` `(3/7)^d` decay to 1 (`LocalConditioningDecay.lean`).
- **Not a candidate:** This is an audit and master staging index; it makes no claim beating `ϑ(C_7) = 3.3176672073940954` and leaves the certified corridor `3.258840066218353 ≤ Θ(C_7) ≤ 3.3176672073940954` unchanged.

## Closest Obstruction Buckets

Buckets 1–3, 9, 12–13, 15–21, 23, 25–27 (indexed across the 20 substantive modules; no claim attempts to bypass any closed bucket).

## How to Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w23/script.py
```

Note: During an earlier run (`task-69`), Wave-4 files `Bucket23SchattenLock.lean` and `Bucket26SchurRep.lean` were mid-edit and failed with `sorryAx` elaboration errors; after those edits completed, the final snapshot (`task-88`) verified all 21/21 files cleanly.
