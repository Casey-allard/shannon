# p3-w10 — co-homomorphism refutation audit (Round 2 `refutation_audit`)

**Agent:** p3-w10 · **Pod:** pod3_globald · **Workstream:** `refutation_audit`  
**Status:** proved (written proof); `is_candidate: false`  
**Date:** 2026-12-20 (Round 2, gate v7 `2026-12-20-v7`)

## Task and result

Logical audit of the gate-v7 co-homomorphism refutation argument for the two
Round-1 provisional Species-2 tables `P2-W04-CLOSEDWALK-FCC` and
`P2-W22-MS-QUAD-47`, using the updated `COMMON_BRIEF.md`, `SYNC_01.md`,
`checks/verify_candidate.py`, and both Round-1 manifests/outputs.

**Result:** both candidates are **refuted as Vrana-type spectral points**.
From the four exhaustively verified complement homomorphisms (co-homomorphisms)
`P3 <= Kbar_2`, `C4 <= Kbar_2`, `P6 <= Kbar_3`, `P6 <= C7`, any Vrana-type
spectral point must satisfy `φ(P3) <= φ(Kbar_2)`, `φ(C4) <= φ(Kbar_2)`,
`φ(P6) <= φ(Kbar_3)`, `φ(P6) <= φ(C7)`. The reported tables violate:

| candidate | violated forced inequality | left − right |
|---|---|---:|
| `P2-W04-CLOSEDWALK-FCC` | `φ(P3)<=φ(Kbar_2)` | +0.4369773604518072 |
| `P2-W04-CLOSEDWALK-FCC` | `φ(C4)<=φ(Kbar_2)` | +0.068510089292281 |
| `P2-W04-CLOSEDWALK-FCC` | `φ(P6)<=φ(Kbar_3)` | +0.373720863910995 |
| `P2-W04-CLOSEDWALK-FCC` | `φ(P6)<=φ(C7)` | +0.095118601803837 |
| `P2-W22-MS-QUAD-47` | `φ(P6)<=φ(Kbar_3)` | +18/61 = +0.29508196721311475 (exact) |

For `P2-W22`, the other three forced inequalities hold (`2=2`, `2=2`,
`201/61=201/61`); one failure is sufficient. For `P2-W04`, all four fail.

Shared verifier rerun under gate v7 (read-only on Round-1 files; JSON saved
here): `P2-W04-CLOSEDWALK-FCC` fails exactly
`gate0.monotonicity.{P3_le_Kbar_2, C4_le_Kbar_2, P6_le_Kbar_3, P6_le_C7}`;
`P2-W22-MS-QUAD-47` fails exactly `gate0.monotonicity.P6_le_Kbar_3`.

## What is proved / numerical / killed

- **Proved (written proof):** the four explicit maps are complement
  homomorphisms (checked on every complement edge); co-hom monotonicity forces
  the four inequalities; the reported values violate them, with margins far
  above the `1e-12` gate tolerance and exact rational `18/61` for W22.
- **Numerical only:** `P2-W04` values are reported as float64; its violations
  are ≥0.0685, so rounding cannot affect the conclusion. `P2-W22` exact
  rationals match its float output to `1.8e-15`.
- **Killed as spectral points:** both `P2-W04-CLOSEDWALK-FCC` and
  `P2-W22-MS-QUAD-47` (no Vrana-type spectral point can restrict to either
  reported table).
- **Not claimed / no new bound:** neither is a new `Θ(C_7)` upper or lower
  bound; the corridor is unchanged. Any repair changing the offending values
  would be a different candidate.

## Loopholes recorded

1. Round-1 candidates were only gate-only finite numeric tables, never proved
   global spectral points. The audit kills them as spectral points; it does
   not assert anything about the existence of some other spectral point.
2. As raw 14-key finite vectors, both still pass the remaining gate-v7 checks;
   nothing survives as an all-graph certificate or as a spectral point.
3. The underlying formulas themselves violate monotonicity on concrete small
   graphs (`P6 <= Kbar_3`, plus `P3/C4<=Kbar_2` and `P6<=C7` for W04), so the
   failure is not just missing data or an artifact of a partial table.
4. Validity alone does not imply co-hom monotonicity; a valid multiplicative
   upper bound that violates (C) is not a Vrana spectral point.
5. Direction/normalization checked: complement-hom order gives
   `φ(lower) <= φ(upper)` on raw `φ`; log scaling would preserve order; no
   `|V|` normalization; all `α(lower) <= α(upper)` anchors are consistent.
6. No tolerance escape: minimum violation `0.0685` (W04) / exact `18/61` (W22)
   versus `1e-12`.

Full argument and details: [`proof_note.md`](./proof_note.md).

## Files

- `script.py` — standalone audit: verifies the four complement homomorphisms,
  gate direction/source, exact/float inequality checks; prints one JSON object.
- `output.json` — exact captured `script.py` stdout.
- `proof_note.md` — rigorous short proof note, substitution tables, loopholes.
- `README.md` — this file.
- `submission.json` — evidence-contract submission (`is_candidate: false`).
- `gate_v7_P2-W04-CLOSEDWALK-FCC.json`, `gate_v7_P2-W22-MS-QUAD-47.json` —
  shared gate-v7 verifier rerun outputs (read-only on Round-1 manifests;
  writes confined to this contribution directory).

## Reproduce

From the repository root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p3-w10/script.py
```

Shared verifier corroboration (already saved alongside this README):

```bash
C=research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
D=$C/runs/round2/refutation_audit/contrib/p3-w10
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  "$C/checks/verify_candidate.py" \
  --manifest "$C/runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/manifest.json" \
  --json-out "$D/gate_v7_P2-W04-CLOSEDWALK-FCC.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  "$C/checks/verify_candidate.py" \
  --manifest "$C/runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json" \
  --json-out "$D/gate_v7_P2-W22-MS-QUAD-47.json"
```

## Falsifier

A single Vrana-type spectral point that restricts to either reported table, or
an error in one of the four explicit complement homomorphisms in
`proof_note.md` §2 / `output.json`, would refute this audit.
