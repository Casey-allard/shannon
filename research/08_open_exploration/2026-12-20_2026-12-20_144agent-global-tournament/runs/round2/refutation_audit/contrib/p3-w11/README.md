# p3-w11 — Gate v7 regression / over-kill audit

**Workstream:** `refutation_audit` (root gate v7, `checks/verify_candidate.py`).
**Agent:** p3-w11 / pod3_globald. **Status:** computer-assisted (exact arithmetic), finite audit only. `is_candidate: false`.
**Gate source SHA-256:** `428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8` (`2026-12-20-v7`).

## Files

- `script.py` — deterministic audit (stdlib only); imports the gate read-only via importlib,
  builds synthetic tables in a self-cleaning temp directory under this contribution dir,
  and writes `output.json`.
- `output.json` — exact captured findings (full 42-check list, selftest lines, tables, maps).
- `submission.json` — evidence-contract record.
- `README.md` — this file.

Reproduce:
```
cd runs/round2/refutation_audit/contrib/p3-w11
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

## 1. Bundled selftest

`python3 -B -W error checks/verify_candidate.py --selftest` → exit 0,
**`GATE SELFTEST: 17/17 PASS`** (all 17 PASS lines captured in `output.json` →
`selftest.stdout_lines`).

## 2. v6 → v7 differences from the gate code

Compared the frozen Round-1 v6 `gate_result.json` of
`runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/gate_result.json` (version
`2026-12-20-v6`, **38 check ids**) with a fresh v7 Species-2 run on a synthetic fully-valid
table (version `2026-12-20-v7`, **42 check ids**):

- **Added exactly four checks, removed none:**
  - `gate0.monotonicity.P3_le_Kbar_2`
  - `gate0.monotonicity.C4_le_Kbar_2`
  - `gate0.monotonicity.P6_le_Kbar_3`
  - `gate0.monotonicity.P6_le_C7`
- Implemented as one loop in `_checks_species2` over pairs
  `("P3","Kbar_2"), ("C4","Kbar_2"), ("P6","Kbar_3"), ("P6","C7")` with
  `lower <= upper + 1e-12`.
- `GATE_VERSION` bumped `2026-12-20-v6` → `2026-12-20-v7`. Gate constants
  (`SQRT5`, `VARTHETA_C7`, `THETA_LOWER_LEAN`, alpha anchors, `STRICT_MARGIN=1e-9`,
  `LOWER_BOUND_EPS=1e-14`) and all prior checks are unchanged. Species-1
  `(3/7)^d` rational-margin logic is unchanged (verified by a synthetic pass and a
  d7-equality rejection).
- `checks/test_verify_candidate.py` grew from 16 to 17 tests (adds a joint
  `P3<=Kbar2` and `P6<=Kbar3` rejection). The bundled selftest does **not** isolate
  `C4<=Kbar2` or `P6<=C7`; this audit adds isolated triggers for all four.
- `COMMON_BRIEF.md` adds the gate-v7 paragraph; `checks/README.md` updates the version
  and selftest count. These are documentation only.

## 3. The four new checks are valid monotonicity implications

Vrana co-homomorphism contravariance makes the scalar functional of every genuine
spectral point monotone under co-homomorphisms: a graph homomorphism
$\bar G\to\bar H$ (i.e. $G\le H$) forces $\varphi(G)\le\varphi(H)$. The four witnesses
were independently checked edge-preserving on complements (all pass, `bad_pairs=[]`):

| check | map $V(G)\to V(H)$ | verified complement edges |
|---|---|---|
| `P3<=Kbar_2` | `[0,0,1]` | $\bar{P3}$ edge {0,2} → {0,1} edge of $K_2$ |
| `C4<=Kbar_2` | `[0,0,1,1]` | $\bar{C4}$ edges {0,2},{1,3} → {0,1} |
| `P6<=Kbar_3` | `[0,0,2,2,1,1]` | all 10 non-edges of P6 map to distinct pairs ($K_3$ complete) |
| `P6<=C7` | `[0,0,4,4,2,2]` | all 10 non-edges of P6 map to non-edges of C7 (differences 2/4 mod 7) |

They are consistent with the independent-set lower bounds:
$\alpha(P3)=\alpha(Kbar_2)=2$, $\alpha(C4)=\alpha(Kbar_2)=2$,
$\alpha(P6)=\alpha(Kbar_3)=\alpha(C7)=3$. Each synthetic single-check violation triggers
**only** its expected check id (`triggers_only_expected_check: true` for all four):

| synthetic violation (all other values valid) | failed check |
|---|---|
| P3=2.1 | `gate0.monotonicity.P3_le_Kbar_2` |
| C4=2.1 | `gate0.monotonicity.C4_le_Kbar_2` |
| P6=3.05 | `gate0.monotonicity.P6_le_Kbar_3` |
| P6=3.3, C7=3.26, Kbar_3=3.4 | `gate0.monotonicity.P6_le_C7` |

## 4. Over-kill / calibration controls

### Lovász $\vartheta$ table (all 14 keys; genuine spectral point)
Values: `Kbar_2=2, Kbar_3=3, Kbar_4=4, P3=2, C4=2, P6=3, C9=4.360089581434065, Pet=4,
C5=2.23606797749979, C7=3.317667207394096, Cbar7=2.109916264174742, C5_sq=5,
C7_sq=11.006915699018139, C7_x_Cbar7=7` (multiplicative on strong products; equals
$\alpha$ on the perfect graphs; $C_9$ and Petersen by the vertex-transitive /
Hoffman formula; $\vartheta(C_5)=\sqrt5$).

Gate v7 outcome: `passed: false`, failed **only**
`['gate3.C7_below_vartheta', 'gate3.Cbar7_above_vartheta']` — the two intentional strict
Gate-3 separations at the boundary $C_7=\vartheta(C_7)$.
- **All four new co-hom checks pass** (equalities P3=Kbar2=2, C4=Kbar2=2, P6=Kbar3=3, P6=3≤C7).
- All 9 `gate0.known_lower_bound.*` checks pass; all `gate1.*`, `gate2.C5`,
  `complement_duality.C7_Cbar7` pass; prior monotonicity `Cbar7<=C5<=C7` passes.
No v7 check over-kills the canonical genuine spectral point.

### Independent-set / $\alpha$ table (minimal poset + products)
Values: `Kbar_m=m; P3=2, C4=2, P6=3, C9=4, Pet=4; C5=2, C7=3, Cbar7=2;
C5_sq=5, C7_sq=10, C7_x_Cbar7=7`.
- **All four new co-hom checks pass with equalities** (see above) — no over-kill.
- As a lower-bound family (not an upper bound) it is correctly rejected on
  `gate0.known_lower_bound.C7` (3 < Lean floor 3.258840066218353),
  the three supermultiplicative products, `gate2.C5`,
  `gate3.Cbar7_above_vartheta`, and `complement_duality.C7_Cbar7`.

### C5 = √5 calibration
Gate-2 requires `φ(C5) >= sqrt(5) = 2.23606797749979 - 1e-12`; unchanged in v7. The θ
table gives `θ(C5)=2.23606797749979` (abs diff 0.0) and **passes `gate2.C5`**; the
bundled selftest's valid table also passes with C5=√5. Unaffected.

### G27 positive control
`Theta(G27) <= 7 < 9 = vartheta(G27)` is outside the Species-2 14-key table. Gate
source contains **no** `G27`/`G_27`/`G_{27}` identifier or check, and the v7 diff adds
only four fixed Species-2 monotonicity checks. Augmenting the θ table with an extra
`G27=7.0` key yields the identical failed-check list (extra keys ignored). Unaffected.

## 5. v7 on the two frozen Round-1 provisional tables (read-only rerun)

- **`P2-W04-CLOSEDWALK-FCC`**: `passed: false`; failed exactly the four new checks
  `P3_le_Kbar_2` (2.436977 > 2), `C4_le_Kbar_2` (2.068510 > 2),
  `P6_le_Kbar_3` (3.373721 > 3), `P6_le_C7` (3.373721 > 3.278602). Evaluator exit 0,
  0.886 s, 42 checks.
- **`P2-W22-MS-QUAD-47`**: `passed: false`; failed exactly `P6_le_Kbar_3`
  (3.295082 > 3). Evaluator exit 0, 2.520 s, 42 checks.

## 6. Residual risk / limits

- The new checks use absolute tolerance `+1e-12` on candidate-reported floats. Any
  genuine spectral point satisfies them exactly, but a numerical evaluator with solver
  noise above `1e-12` could in principle be falsely rejected on an equality case; this
  is a tight-tolerance caution, not an observed over-kill (θ and α pass cleanly).
- The gate remains a necessary-condition filter; a v7 pass is not a proof. This audit
  checks the verifier's logic/calibration, not any Θ(C₇) bound.
