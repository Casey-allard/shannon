# p1a-w3 — independent refutation audit for `P2-W04-CLOSEDWALK-FCC`

Workstream: `runs/round2/refutation_audit/p1a-w3/` (stand-down audit; no further
counterexample search).

## Verdict

`P2-W04-CLOSEDWALK-FCC` is **refuted** (not a candidate, not a Vrana spectral
point, not a proof-verified survivor).

### 1. Gate v7 monotonicity refutation (rerun, read-only on Round-1 manifest)

Command executed from the campaign root:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/manifest.json \
  --json-out runs/round2/refutation_audit/p1a-w3/P2-W04-CLOSEDWALK-FCC_gate_v7_result.json
```
Result: `gate_version 2026-12-20-v7`, `passed: false`, exit code 2. The four
failing checks are exactly:
- `gate0.monotonicity.P3_le_Kbar_2`: `P3=2.4369773604518072 > 2.0=Kbar_2`
- `gate0.monotonicity.C4_le_Kbar_2`: `C4=2.068510089292281 > 2.0=Kbar_2`
- `gate0.monotonicity.P6_le_Kbar_3`: `P6=3.373720863910995 > 3.0=Kbar_3`
- `gate0.monotonicity.P6_le_C7`: `P6=3.373720863910995 > 3.278602262107158=C7`

### 2. Explicit co-homomorphism witnesses (complements; exact)

Convention: `G <= H` iff there is a graph homomorphism `bar(G) -> bar(H)`, i.e.
a map `f:V(G)->V(H)` sending every non-edge of `G` to a non-edge of `H`.
Verified edge-by-edge in `script.py`; all checks in `output.json` are true.

| relation | map `f` | complement edges checked |
|---|---|---:|
| `P3 <= Kbar_2` | `[0,0,1]` | 1 |
| `C4 <= Kbar_2` | `[0,0,1,1]` | 2 |
| `P6 <= Kbar_3` | `[0,0,1,1,2,2]` | 10 |
| `P6 <= C7` | `[0,0,2,2,4,4]` | 10 |

For example `P6 <= Kbar_3`: the non-edges of `P6` are mapped into `{0,1,2}`
with distinct images, i.e. edges of `K3=bar(Kbar_3)`. `P6 <= C7`: every non-edge
of `P6` maps to a pair among `{0,2,4}`, none of which is adjacent in `C7`.

### 3. Recomputed `phi` values (exact integer closed walks + LP)

`phi(P3)=2.436977360451807`, `phi(C4)=2.068510089292281`,
`phi(P6)=3.373720863910995`, `phi(C7)=3.278602262107158`,
`phi(Kbar_2)=2`, `phi(Kbar_3)=3`. Violation excesses:
`P3-Kbar2 = 0.4369773605`, `C4-Kbar2 = 0.0685100893`,
`P6-Kbar3 = 0.3737208639`, `P6-C7 = 0.0951186018`.
All four are exact consequences of the monotonicity axiom and the displayed
co-homomorphisms; they independently reproduce the gate-v7 failures.

### 4. Additional independent tensor-closure refutation (our own exact witness)

In `runs/round2/po1_closedwalk_fcc/contrib/p1a-w3/` we independently derived an
exact rational tensor-closure counterexample on `C7 x C7`:
`b=(27/200 repeated 5, 73/100 repeated 2)`, `c` its shift by 2, and the
independent 10-set
`J={(0,1),(1,3),(1,5),(2,0),(3,2),(3,5),(4,0),(5,2),(5,4),(6,6)}`
give exact mass `40729/40000 = 1.018225 > 1` (functional `4w0^2-8w0+5` with
exact lower bound `w0=427/400 < w(C7)`, certified by
`19^300*400^100 > 427^100*51^223`). This matches the `p1a-addcomb` finding
`4W^2-8W+5=1.01824>1`; our certificate and independent verifier are in the
PO-1 folder (`witness_C7xC7.json`, `verify_output.json`). `script.py` here
re-reads and re-verifies the exact mass. We also have an exact
co-hom-contravariance counterexample `Cbar7 <= C5` (pullback mass `979/500>1`).

## Status

- **Proved / exact:** four co-homomorphisms of complements verified; monotonicity
  violations follow from LP values whose weights are exact algebraic numbers;
  our tensor-closure witness is exact rational with exact integer power checks.
- **Stand-down:** no further PO-1 search performed.

## Files

- `script.py` — self-contained audit script; writes `output.json`.
- `output.json` — exact captured output (hom checks, phi values, violations, gate summary, extra witness check).
- `P2-W04-CLOSEDWALK-FCC_gate_v7_result.json` — fresh shared verifier v7 result.
- `submission.json` — machine-readable audit submission.
