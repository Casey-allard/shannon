# p2-w03 — Round-2 refutation audit (gate v7 reproduction)

**Task (ROUND2_REDIRECT):** copy the two frozen Round-1 candidate directories into this
contribution directory, rerun the shared gate v7 verifier on the copies with `--json-out`
inside this directory, and record the exact failed checks (P2-W04 four co-homomorphism
failures; P2-W22-MS-QUAD-47 only `P6_le_Kbar_3`).

**Status:** `computer-assisted (exact arithmetic)` for the integer co-hom map checks and
`refuted` (gate v7 failure) for both Round-1 provisional tables. No Round-1 file was modified;
only copies under this directory were written.

## Paths

Campaign root: `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`
Contribution: `runs/round2/refutation_audit/contrib/p2-w03/`

- `script.py` — copies the two Round-1 candidate dirs, runs
  `checks/verify_candidate.py` (GATE_VERSION `2026-12-20-v7`), writes v7
  `gate_result.json` into each copy and top-level
  `P2-W04-CLOSEDWALK-FCC_gate_result.json`, `P2-W22-MS-QUAD-47_gate_result.json`;
  also verifies all four co-hom maps with exact integer adjacency checks.
- `output.json` — exact captured stdout of `script.py`.
- `P2-W04-CLOSEDWALK-FCC/` — copy of frozen Round-1 candidate, with refreshed v7
  `gate_result.json`.
- `P2-W22-MS-QUAD-47/` — copy of frozen Round-1 candidate, with refreshed v7
  `gate_result.json`.
- `P2-W04-CLOSEDWALK-FCC_gate_result.json`, `P2-W22-MS-QUAD-47_gate_result.json` —
  top-level copies of the v7 results (`--json-out` was inside this dir).

## Shared gate v7 reproduction (exact)

Command executed by `script.py` for each copy:

```bash
cd <campaign root>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round2/refutation_audit/contrib/p2-w03/<cid>/manifest.json \
  --json-out runs/round2/refutation_audit/contrib/p2-w03/<cid>/gate_result.json
```

| Copied candidate | Gate version | passed | exit code | failed checks (exactly) |
|---|---|---:|---:|---|
| `P2-W04-CLOSEDWALK-FCC` | `2026-12-20-v7` | **False** | 2 | `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`, `gate0.monotonicity.P6_le_Kbar_3`, `gate0.monotonicity.P6_le_C7` |
| `P2-W22-MS-QUAD-47` | `2026-12-20-v7` | **False** | 2 | `gate0.monotonicity.P6_le_Kbar_3` |

Observed check values (from `gate_result.json`):

- W04 `P3_le_Kbar_2`: P3 = `2.4369773604518072` > Kbar_2 = `2.0` (excess `0.4369773604518072`).
- W04 `C4_le_Kbar_2`: C4 = `2.068510089292281` > Kbar_2 = `2.0` (excess `0.068510089292281`).
- W04 `P6_le_Kbar_3`: P6 = `3.373720863910995` > Kbar_3 = `3.0` (excess `0.373720863910995`).
- W04 `P6_le_C7`: P6 = `3.373720863910995` > C7 = `3.278602262107158`
  (excess `0.095118601803837`).
- W22 `P6_le_Kbar_3`: P6 = `3.295081967213115` > Kbar_3 = `3.0`
  (exact excess `201/61 − 3 = 18/61 = 0.29508196721311475`).
- All other v7 checks pass for both candidates (each result lists only the failures above).
- Runtime: W04 2.06 s, W22 3.27 s (60 s limit).

## Exact integer co-homomorphism verification

`script.py` builds the complement adjacency matrices with integers and checks every edge map:

| Relation | hom verified | explicit map |
|---|---|---|
| `P3 <= Kbar_2` | `bar(P3) -> bar(Kbar_2)=K2` | `0->0, 1->0, 2->1` (map `[0,0,1]`) |
| `C4 <= Kbar_2` | `bar(C4)=2K2 -> K2` | `0->0, 1->0, 2->1, 3->1` (map `[0,0,1,1]`) |
| `P6 <= Kbar_3` | `bar(P6) -> K3` | colour classes `{0,1}->0, {2,3}->1, {4,5}->2` (map `[0,0,1,1,2,2]`) |
| `P6 <= C7` | `bar(P6) -> bar(C7)` | classes `{0,1}->0, {2,3}->2, {4,5}->4` (map `[0,0,2,2,4,4]`); images form a triangle in `bar(C7)` |

All four integer checks return `verified: true` in `output.json`.

## Exact rational check for W22

`phi(P6)=201/61` and `phi(Kbar_3)=3`, so `phi(P6) > phi(Kbar_3)` strictly with exact margin
`18/61 = 0.29508196721311475` (`Fraction(201,61) > Fraction(3,1)` verified in `script.py`).
This violates Vrana monotonicity along the co-homomorphism `P6 <= Kbar_3`.
For W04 the failed-check values are LP outputs (floating point); exact rational certificates
for W04 are assigned to other workers (p2-w07/w15/w21); this contribution records the
gate-v7 failures and verifies the co-hom maps exactly.

## SHA-256 of refreshed files

- `P2-W04-CLOSEDWALK-FCC/gate_result.json`: see `output.json` field
  `verifications.P2-W04-CLOSEDWALK-FCC.gate_result_sha256`.
- `P2-W22-MS-QUAD-47/gate_result.json`: see `output.json` field
  `verifications.P2-W22-MS-QUAD-47.gate_result_sha256`.
- Manifest/evaluator hashes of the copied files are recorded in `output.json` under
  `copied_candidates`.

## Reproduction

```bash
cd runs/round2/refutation_audit/contrib/p2-w03
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

No `__pycache__` is produced; the script exits 0 only when both candidates reproduce the
expected v7 failed-check lists and all four integer co-hom checks pass.
