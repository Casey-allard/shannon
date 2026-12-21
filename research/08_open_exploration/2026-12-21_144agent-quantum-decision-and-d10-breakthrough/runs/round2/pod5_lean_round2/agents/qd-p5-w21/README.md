# qd-p5-w21 — Round 2: cyclic Q(zeta7) arithmetic / Gram-readiness fixture

**Status: compiled Lean 4.32.2 module, exit 0, axiom subset allowed. Honest scope: readiness fixture, no m=11 claim.**

This round-2 module (`qd-p5-w21.lean`, standalone `import Init`) formalizes the exact
rational cyclotomic arithmetic core for `Q(zeta7)` in the sum-zero 7-vector model:
elements of `Q[C7]` with `Σ a_i = 0` represent `Q[z]/(1+z+...+z^6)`, with cyclic
convolution multiplication. Proved in the kernel:

- `kmulVec_comm`, `kmulVec_assoc`, `kmulVec_add_left`, `kmulVec_add_right`:
  commutative ring laws for cyclic convolution;
- `rsum_kmulVec`: `Σ (a*b) = (Σ a)(Σ b)`, so `K7 := {a : Fin 7 → Rat // rsum 7 a = 0}`
  is closed under convolution (definitions `K7`, `Kadd`, `Kzero` included);
- `kmulVec_vone`: the sum-zero identity vector is a multiplicative identity on
  sum-zero vectors (`rsum_vone`, `kmulVec_vone`);
- `kconjVec_mul`, `kconjVec_add`, `kconjVec_invol`, `rsum_kconjVec`: conjugation
  `z ↦ z⁻¹` (coefficient index negation) is an involutive ring homomorphism;
- all 49 + 49 cyclic index-table lemmas are kernel-checked by `decide`.

**What is not claimed / not completed:** no exact m=11 POVM or residual <1e-12
certificate exists in Pod 2 Round 1 (`qd-p2-w17`: `ready_for_m11_claim=false`,
`any_exact_m11_pass=false`; best prior numeric gns_r36 residual 8.60e-6). The full
K7 Gram/trace checker and Q(zeta7) `povm_code` bridge are **not** in this fast
fixture; this module supplies the verified cyclic arithmetic substrate plus the
readiness/integration audit. Any future exact Q(zeta7) POVM must pass exact
Fraction arithmetic in Pod 2 and then be bridged to a K7 Gram checker before a claim.

## Pod 2 Round-1 exact-cell audit (read-only)

Audited `runs/round1/pod2_quantum_lower/agents/qd-p2-w17/` (read-only; no edits):
- exact Q(zeta7) arithmetic/PSD/lifting pipeline implemented in Python Fraction;
- 13 exact covariant-family tests: 6 PASS, 7 FAIL; **no m=11 exact pass**;
  full-orbit m=1 passes, m=7/8/11 fail zero products; classical m=10 control passes;
- synthetic m=3, r=2 cyclotomic control clean lift verifies exactly (592/592 entries,
  residual 0.0); packaged as `povm_control` only (shared verifier `accepted=false`);
- prior m=11 gns_r36 readiness probe residual 8.6006e-6 (>1e-12), `ready_for_m11_claim=false`.
- Therefore there is no exact m=11 cell to import; the cell is a verified arithmetic
  and lifting-readiness fixture, not an m=11 certificate.

## Files / evidence

- `qd-p5-w21.lean`: primary compiled module (127 theorems, `#print axioms`).
- `compile.log`, `axioms.log`: kernel receipts; axiom union `{propext, Classical.choice, Quot.sound}`.
- `exit_code.txt`: `0`.
- `lean_manifest.json`: strict v1.1.0 manifest (see `verifier_result.json` for status).
- `verifier.log`, `verifier_result.json`: shared verifier run with `--rerun-lean`.
- `submission.json`: machine-readable summary.
- `qtest*.lean`: local development scratch for the arithmetic proofs (not part of manifest).
