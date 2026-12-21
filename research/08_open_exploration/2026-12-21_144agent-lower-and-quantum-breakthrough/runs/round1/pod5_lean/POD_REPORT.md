# Pod 5 report — pure Lean 4.32.2 lower-bound and continuous-torus blow-up formalizer

Timeline `tree-cf3b9aaf4be9b9c1` · tasks `lq-pod5` · shared team task `task-27`

## Headcount and deliverables

- Agents: **24** = 1 lead (`lq-pod5`) + 23 workers (`lq-p5-w01` … `lq-p5-w23`).
- Complete agent deliverables: **24/24**.
- Primary compiled Lean modules: **24** (Lean 4.32.2, `Init` + `Init.Omega` only).
- Declarations with `#print axioms`: **391**; axiom union `['Classical.choice', 'Quot.sound', 'propext']` ⊂ allowed `['propext', 'Classical.choice', 'Quot.sound']`; forbidden static hits **0**.
- Files: `ROSTER.json`, `LEAN_INVENTORY.json`, `LEAN_INVENTORY.md`, `POD_REPORT.json`, `POD_REPORT.md`; one directory per agent with `submission.json`, `README.md`, `<agent>.lean`, `compile.log`, `axioms.log`, `lean_manifest.json`.
- Shared verifier (`checks/verify_lower_and_quantum.py`) on all 24 `lean_module` manifests: {"accepted_as_certificate": 24, "checked": 24, "failed": 0, "passed": 24}.

## Main scientific result — formalized torus blow-up theorem

Lean 4.32.2 (`Init` only, no Mathlib/Std), zero `sorry`, zero declared axioms, zero `native_decide`.

A rational point of `(R/(7/2)Z)^d` with common even denominator `2q` is represented
by `Fin d → Fin (7*q)` (coordinate `u` means `u/(2q) mod 7/2`). Its cyclic `L∞`
distance is `p5Cyc (7*q) u v / (2*q)`. A resolution-`q` torus packing is a `Nodup`
list in which every distinct pair has some coordinate with `p5Cyc (7*q) ≥ 2*q`.

Pure-integer conclusion vocabulary:

```lean
def Pod5.ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k
def Pod5.ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length
```

**Lead master theorem** (`agents/lq-pod5/Pod5Master.lean`):

```lean
theorem Pod5.p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :
    ThetaGe S.length d

theorem Pod5.p5Master_torus_to_thetaGeRat {q a b d : Nat} (hq : 0 < q) (hb : 0 < b)
    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S)
    (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d
```

Independent second and third proofs: `lq-p5-w11` proves the same four headline
theorems from scratch (`p5Master_torus_to_thetaGe`, `p5Master_z7_to_thetaGe`,
`p5Master_torus_to_thetaGeRat`, `p5Master_z7_to_thetaGeRat`); `lq-p5-w20` proves
`p5TorusCertificate_thetaGe` directly from raw `List (Fin d → Nat)` numerators.

### Proof chain (agent-by-agent)

1. `lq-p5-w01` — cyclic distance `p5Cyc n a b = min |a-b| (n-|a-b|)` on `Fin n`; C7 adjacency facts.
2. `lq-p5-w02` — torus/discrete packing predicates and base lemmas (`q=1` is C7 conflict).
3. `lq-p5-w03` / `lq-p5-w23` — independent proofs of the key floor arithmetic:
   `p5Cyc 7 (u/q) (v/q) < 2 → p5Cyc (7q) u v < 2q` (w23 sharpness: `2q-1` attained).
4. `lq-p5-w04` — floor map sends torus packing injectively to a Z7 packing of equal size.
5. `lq-p5-w05`, `lq-p5-w06` — discrete packings embed at every resolution q and grid refinement preserves packings.
6. `lq-p5-w07`, `lq-p5-w08`, `lq-p5-w09` — append/product infrastructure; `Z7` packing product; powers and `ThetaGe`.
7. `lq-p5-w10`, `lq-p5-w21` — `ThetaGe`/`ThetaGeRat` calculus and exact decimal certificates for seed records.
8. `lq-p5-w11`, `lq-p5-w20` — independent end-to-end master proofs (redundancy of the lead master).
9. `lq-p5-w19` — supermultiplicativity at the torus packing level (`p5TorusPacking_product`).
10. `lq-p5-w14`, `lq-p5-w15` — kernel-sound Bool checkers for raw Z7 and rational-torus witness rows.
11. `lq-p5-w16`, `lq-p5-w17` — kernel-certified explicit packings: d=1 M=3, d=2 M=7/M=10, d=3 M=33; full d=4 M=108 seed with `ThetaGe 108 4`.
12. `lq-p5-w13` — exact corrected threshold arithmetic table for d=5..16.
13. `lq-p5-w22` — graph-theoretic C7/strong-product adjacency characterization.

## How a Pod-2 rational witness becomes a Lean-certified lower bound

1. Read the exact `Fraction` witnesses in `runs/round1/pod2_torus_highd/` (after sync). Clear denominators to an even common `D = 2q`; numerators `U_i ∈ [0, 7q)`.
2. Prove `p5TorusPacking q d S` for the list `S` (w15's `p5CheckTorus_sound` turns a Bool evaluation into this; w12's `p5EvenRatPacking_iff_torusPacking` bridges the rational formulation; or prove directly).
3. Apply `Pod5.p5Master_torus_to_thetaGe` (lead master) or w11/w20 independent version: get `ThetaGe M d`, i.e. `α(C7^⊠(d*k)) ≥ M^k` for all `k`, the pure-integer form of `Θ(C7) ≥ M^(1/d)`.
4. For a decimal target `a/b`, apply `Pod5.p5Master_torus_to_thetaGeRat` with the exact inequality `a^d ≤ M·b^d` proved by `decide`. For d=5 and M=368 the ready corollary is `Pod5.p5TorusD5_368_baseline : ThetaGeRat 32588407547461085 (10^16) 5`.
5. Package the compiled module + compile log + `#print axioms` log as a `lean_module` manifest (already done for every agent at `agents/<agent>/lean_manifest.json`) and run `checks/verify_lower_and_quantum.py --manifest … --rerun-lean`.

## Round-1 certified concrete facts

- **Torus blow-up theorem proved** in three independent modules (lead `Pod5Master.lean`, w11, w20).
- **d=4 M=108 seed** kernel-certified by `decide` in w17 (~59 s compile), giving `ThetaGe 108 4` (validation bound `108^(1/4) ≈ 3.2237`, not a new record).
- **Small witnesses** (w16): d=1 M=3, d=2 M=7, d=2 M=10, d=3 M=33 with `ThetaGe` corollaries (`ThetaGe 10 2` gives `Θ(C7) ≥ √10 > 3.1622`).
- **Threshold table** (w13): 24 `decide`-checked exact inequalities for d=5..16 with all 32 theorems axiom-free.
- **Decimal seed certificates** (w21): exact floor-1000 lower bounds `A4=3223, A5=3257, A6=3221, A7=3232, A8=3239`, plus `ThetaGe 368 5 → ThetaGeRat 3259 1000 5` and the 16-digit baseline.
- **Checkers** (w14, w15): Bool verifiers for raw Z7 and rational-torus witness rows with kernel soundness (and completeness) proofs.

## Errata and scope adjustments

- **lq-p5-w13** — Assignment's displayed threshold inequalities carried an extra ^d on M_d. Correct statement: (M_d-1)*10^(16d) < 32588407547461085^d < M_d*10^(16d). Corrected forms kernel-proved for d=5..16; literal false forms kernel-refuted as p5Threshold_literal_d5_lower_refuted / p5Threshold_literal_d4_refuted.
- **lq-p5-w22** — Hypothesis-free p5TorusConflict 1 d x y <-> p5PowAdj d x y is false at x=y; proved the correct envelope p5TorusConflict_one_iff_eq_or_powAdj and the distinct-point equivalence with hne : x != y.
- **lq-p5-w05, lq-p5-w06** — Positivity side conditions hq : 0 < q (resp. hr : 0 < r) are required for the embeddings/scaling because TorusPoint 0 d = Fin d -> Fin 0 is empty for d > 0.
- **lq-p5-w16** — Kernel decide on 108 points ~59 s; larger seed d=5 M=367 is being assessed row-wise (see blockers if not fully kernel-certified).

## Blockers / open items

- `lq-p5-w18`: Full 367-point kernel decide (67,161 pairs) not completed within the timebox. Default-option full attempt hit 'maximum recursion depth has been reached' after 9.16 s at p5SeedD5_check and at the 367-element list rfl; lq-p5-w18.lean now sets maxRecDepth 1000000 and maxHeartbeats 0, so that syntactic limit is lifted, but the rerun was cancelled for timebox.
- `lq-p5-w18`: Observed cost: 100-point kernel certificate (4,950 pairs) compiled in exit 0 with real 102.94 s / user 8.84 s / sys 1.11 s under shared-machine load average ~91-145. Quadratic extrapolation to 67,161 pairs is ~120 s CPU / ~23 min wall at that contention.
- `lq-p5-w18`: Fallback delivered: kernel-certified 100-point subset theorem Pod5.p5SeedD5Sub_packing, plus #eval receipt true and length 367 on the exact full 367-point data (compile.log lines 1-3; eval-only run in 7.34 s real).
- `lq-p5-w18`: Full kernel theorem Pod5.p5SeedD5_packing (∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 367) remains unproved as of this submission.

## Round-2 plan

1. After the Round-1 hard sync, receive verified Pod-1/2/3 witnesses and exact rational torus data.
2. Discrete record witness: parse explicit Z7 coordinates, run checks/verify_lower_and_quantum.py and the Lean Bool checker (lq-p5-w14 p5CheckZ7_sound / lq-p5-w17 p5Z7PackingCheck_sound), prove the checker evaluates true (kernel decide where feasible; split/structured certificates for large M), instantiate Pod5.p5Master_z7_to_thetaGe / p5Master_z7_to_thetaGeRat (or w11/w20 independent versions).
3. Continuous rational witness: clear exact Fractions to common even denominator 2q, verify p5TorusPacking (lq-p5-w15 p5CheckTorus_sound; lq-p5-w12 rational bridge), instantiate Pod5.p5Master_torus_to_thetaGeRat with the exact decimal numerator a and denominator b, or p5TorusD5_368_baseline for d=5 size 368.
4. Record the new lower bound in pure-integer ThetaGe/ThetaGeRat form, compile freshly, #print axioms, and package a lean_module manifest for Pod 6's verifier.
5. For large witnesses where kernel decide is too slow, split the data into kernel-checked row/block certificates (w18 benchmarks quantify the cost) or formalize algebraic/structured witness families; do not use native_decide (forbidden axiom Lean.ofReduceBool).

## Member table

| agent | role | task | status | decls | axioms |
|---|---|---|---|---:|---|
| `lq-p5-w01` | worker | cycdist | proved (Lean) | 10 | Classical.choice, Quot.sound, propext |
| `lq-p5-w02` | worker | torus_defs | proved (Lean) | 17 | Quot.sound, propext |
| `lq-p5-w03` | worker | floor_coord | proved (Lean) | 13 | Classical.choice, Quot.sound, propext |
| `lq-p5-w04` | worker | floor_transfer | proved (Lean) | 13 | Classical.choice, Quot.sound, propext |
| `lq-p5-w05` | worker | discrete_embed | proved (Lean) | 10 | Classical.choice, Quot.sound, propext |
| `lq-p5-w06` | worker | scale_grid | proved (Lean) | 6 | Classical.choice, Quot.sound, propext |
| `lq-p5-w07` | worker | prod_append | proved (Lean) | 6 | Quot.sound, propext |
| `lq-p5-w08` | worker | z7_product | proved (Lean) | 11 | Classical.choice, Quot.sound, propext |
| `lq-p5-w09` | worker | z7_power | proved (Lean) | 12 | Classical.choice, Quot.sound, propext |
| `lq-p5-w10` | worker | theta_def | proved (Lean) | 12 | Quot.sound, propext |
| `lq-p5-w11` | worker | master_blowup | proved (Lean) | 19 | Classical.choice, Quot.sound, propext |
| `lq-p5-w12` | worker | rat_torus | proved (Lean) | 36 | Classical.choice, Quot.sound, propext |
| `lq-p5-w13` | worker | thresholds | proved (Lean) | 32 | none |
| `lq-p5-w14` | worker | z7_checker | proved (Lean) | 14 | Classical.choice, Quot.sound, propext |
| `lq-p5-w15` | worker | torus_checker | proved (Lean) | 2 | Classical.choice, Quot.sound, propext |
| `lq-p5-w16` | worker | small_witnesses | proved (Lean) | 17 | Quot.sound, propext |
| `lq-p5-w17` | worker | seed_d4 | proved (Lean) | 24 | Classical.choice, Quot.sound, propext |
| `lq-p5-w18` | worker | seed_d5 | proved (Lean) | 10 | Quot.sound, propext |
| `lq-p5-w19` | worker | torus_product | proved (Lean) | 16 | Classical.choice, Quot.sound, propext |
| `lq-p5-w20` | worker | headline_independent | proved (Lean) | 21 | Classical.choice, Quot.sound, propext |
| `lq-p5-w21` | worker | rational_bound_implications | proved (Lean) | 25 | propext |
| `lq-p5-w22` | worker | graph_equiv | proved (Lean) | 20 | Quot.sound, propext |
| `lq-p5-w23` | worker | independent_floor_verification | proved (Lean) | 13 | Quot.sound, propext |
| `lq-pod5` | lead | lead_integrated_master | proved (Lean) | 32 | Classical.choice, Quot.sound, propext |

Per-declaration details, files and sha256 hashes are in `LEAN_INVENTORY.json` / `LEAN_INVENTORY.md`. Independent verifier output is in `tools/verify_final.json`.
