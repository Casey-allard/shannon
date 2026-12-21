# qd-p5-w18 — Round-2 rational LDL/Gram checker bridge (`rational_farkas`)

**Status: compiled and kernel-verified primary shipped.** `qd-p5-w18.lean`
(Lean 4.32.2, `Init`/`Init.Omega` only) extends the Round-1 exact rational
LDL/Gram PSD checkers with a Frobenius pairing and a kernel-checked Farkas
exclusion theorem for `rational_farkas` systems.

## Kernel-certified content
- `checkLDL`, `checkGram`, `checkLDL_sound`, `checkGram_sound` (Round-1 core).
- `frobDot`, `frob_ldl`, `frob_gram`: exact Frobenius pairing identities
  `<L D Lᵀ, X> = Σₖ Dₖ (uₖᵀ X uₖ)` and `<Bᵀ B, X> = Σₖ (vₖᵀ X vₖ)`.
- `BilinNonneg`, `checkLDL_bilinNonneg`, `checkGram_bilinNonneg`.
- `Feasible blocks L V size C F rhs`: exact rational SDP feasibility
  `∃ X_b ≽ 0, z, ∀k, Σ_b <C_{b,k},X_b> + Σ_v F_{v,k} z_v = rhs_k`.
- `farkas_infeasible`: `S_b = Σ_k y_k C_{b,k}` bilinear-nonnegative on PSD
  matrices, free-variable stationarity `Σ_k y_k F_{v,k}=0`, and `y·rhs<0`
  imply `¬ Feasible`.
- `farkas_infeasible_of_ldl` / `farkas_infeasible_of_gram`: plug the executable
  `checkLDL = true` / `checkGram = true` certificates directly into Farkas.
- **Concrete deterministic multi-block fixture** matching `fixture_manifest.json`
  (claim `pod5r2-qd-p5-w18-fixture`): 3 equations `L=3`, 3 PSD blocks
  `B0,B1,B2` of sizes `2,2,1`, 2 free variables `z0,z1`, multipliers
  `y=(1,-1/2,1/3)`, `y·rhs=-1/2<0`.  `fixture_block0_check`,
  `fixture_block1_check`, `fixture_block2_check`, `fixture_free_zero`,
  `fixture_objective` are closed kernel facts by `decide +kernel`;
  `fixture_infeasible : ¬ Feasible fblocks 3 2 fsize fC fF fRhs` is the
  end-to-end theorem via `farkas_infeasible_of_ldl`.
- `fixture_manifest.json` is accepted by pinned
  `checks/verify_rational_farkas.py` v1.0.1 (evidence `fixture_verify.json`).

## Tooling
- `make_fixture.py` — deterministic fixture generator (exact `fractions.Fraction`).
- `bridge.py` — reads an accepted `rational_farkas` manifest, reconstructs
  `y = map @ reduced_y`, computes exact rational LDL `(L,D)` for every
  `S_b = Σ y_k C_{b,k}`, verifies `L D Lᵀ = S_b`, `D≥0`, free-variable zeros
  and `y·rhs<0`; writes `bridge_report.json` and emits Lean obligation
  statements (`--emit-lean`).
- Kernel cost plan for 32 blocks up to 96 is documented in
  `KERNEL_COST_PLAN.md`.

## Evidence
- `/opt/homebrew/bin/lean qd-p5-w18.lean`: exit 0, ~2.9 s, 111 `#print axioms`
  lines; axioms union subset `{propext, Classical.choice, Quot.sound}`.
- Strict v1.1.0 `lean_manifest.json` with all 111 declarations; verifier result
  `verifier_result.json`.
- Zero `sorry`/`admit`/`native_decide`/`#eval`; imports only `Init`,
  `Init.Omega`.

## Honest readiness / blockers
Round-2 wrap-up arrived during completion; primary module, fixture, logs,
manifest, fixture manifest and bridge tooling are shipped. The full 32-block
corrected exact-rational VQ system was not yet present on disk during Round 2,
so the bridge was tested on the deterministic multi-block fixture and complete
kernel certification of a 32-block system up to size 96 is planned (see
`KERNEL_COST_PLAN.md`) rather than claimed.

## Additional Round-2 artifacts
- `bridge_report.json`: exact LDL factors for all fixture blocks (B0 D=[2,3/2], B1 D=[1,0], B2 D=[1]), objective -1/2, free-variable checks zero; `ok: true`.
- `emitted_fragment.lean` / `emitted_fixture.lean`: Lean obligations emitted by `bridge.py --emit-lean`; `emitted_fixture.lean` compiles with exit 0.
- `KERNEL_COST_PLAN.md`: measured baselines and staged plan for 32 blocks up to size 96.
- `fixture_verify.json`: pinned `verify_rational_farkas.py` report, ok/accepted true.
