# p3-w13 — Gate-v7 impact audit (`refutation_audit`)

**Agent:** `p3-w13` · **Pod:** `pod3_globald` · **Workstream:** `refutation_audit`
**Audit:** gate-v7 impact on Species-1 and Species-2 gate-only passers
**Status:** `numerical` (finite value/gate audit; no proof claim, no Θ(C₇) bound)

## Inputs (read-only)

- `checks/verify_candidate.py` — gate version `2026-12-20-v7`
- `SYNC_01.json` / `SYNC_01.md` — Round-1 audit summary, candidate verdicts,
  gate-only passer values and classifications
- Round-1 candidate directories (frozen; only copied into `recheck/` here)

No Round-1 artifact was modified. All new files are inside
`runs/round2/refutation_audit/contrib/p3-w13/`.

## Method

`script.py` (standalone, stdlib only, run with `-B -W error`):

1. Parses `checks/verify_candidate.py` with `ast` to locate the four new
   check ids and the functions that emit them.
2. Copies the representative Species-1 candidate `P3-BOHR-LINF` into
   `recheck/P3-BOHR-LINF/` and runs gate v7 on the copy; compares pass status
   and values with the frozen Round-1 record.
3. Reads all Species-2 entries of `SYNC_01.json` `gate_only_passers`, checks
   the reported values against each candidate's Round-1 `output.json`, and
   evaluates the four new v7 inequalities with the verifier's verbatim rule
   `lower_value <= upper_value + 1e-12`.
4. For every violator, copies the candidate into
   `recheck/affected_species2/<id>/` and runs gate v7 on the copy to confirm
   the formal `failed_checks` equal the predicted violations.

## (1) Species-1 impact: none

Static AST inspection of v7:

- monotonicity check-id prefix `gate0.monotonicity.` is emitted inside
  `_checks_species2`: **yes**; inside `_checks_species1`: **no**;
- the pair tokens `P3,C4,P6,Kbar_2,Kbar_3` of the four new checks occur in
  `_checks_species2`: **yes**; in `_checks_species1`: **none**;
- `four_new_checks_species2_only = true`.

`_checks_species1` is unchanged: it checks only the d-indexed margin map,
finite values at d=4,5,6,7, and the exact rational `(3/7)^d` beats at d=5,6,7.
The four new graph-pair inequalities cannot be applied to Species-1 outputs
(they are not graph-value maps). SYNC_01 lists 14 Species-1 gate-only passers
(1 from pod1, 13 from pod3); **0 are affected** by the four new checks.

Representative re-run — `P3-BOHR-LINF` (copied to `recheck/P3-BOHR-LINF/`):

| field | value |
|---|---|
| gate version | `2026-12-20-v7` |
| passed | **true** |
| checks | 21/21 passed, `failed_checks: []` |
| evaluator exit / runtime | 0 / 0.583 s |
| values d4,d5,d6,d7 | 0.6846130347527161, 0.6740633834483571, 0.6791843032152293, 0.6924822313683227 |
| equal to Round-1 `output.json` values | **true** (bit-for-bit floats) |
| Round-1 stored gate | v5, passed true, 20 checks |
| checks added vs stored v5 record | only `metadata.script_path_contained` (a v6 metadata check; no co-hom check) |

Conclusion: **gate v7 adds no Species-1 semantic change; the representative
Species-1 candidate passes identically.** Full gate output:
`recheck/P3-BOHR-LINF/gate_result_v7.json`.

## (2) Species-2 gate-only passers: 3 additionally refuted, 17 unaffected

SYNC_01 has **20 Species-2 gate-only passers** (pod1: 2, pod2: 18). For all 20
the SYNC_01 reported values equal the frozen Round-1 `output.json` values
(max absolute difference 0.0 for every one of the 14 keys).

Three candidates violate at least one of the four new v7 co-hom inequalities
(`P3<=Kbar_2`, `C4<=Kbar_2`, `P6<=Kbar_3`, `P6<=C7`):

| candidate | violated new checks | excess (lower − upper) | actual v7 rerun |
|---|---|---|---|
| `P2-W04-CLOSEDWALK-FCC` | all four | P3: +0.43697736045180724; C4: +0.06851008929228097; P6−Kbar_3: +0.3737208639109948; P6−C7: +0.0951186018038368 | passed **false**, exit 2, exactly these 4 failed |
| `P2-W06-LOOPED-HOM-MONOMIAL-V6-04` | all four | P3: +4.551984749375764; C4: +0.08154010225679853; P6−Kbar_3: +2.958862592491297; P6−C7: +2.6513917718268143 | passed **false**, exit 2, exactly these 4 failed |
| `P2-W22-MS-QUAD-47` | `P6<=Kbar_3` only | +0.2950819672131151 (P6=3.295081967213115 > 3) | passed **false**, exit 2, exactly this 1 failed |

Values used: P2-W04 P3=2.4369773604518072, C4=2.068510089292281,
P6=3.373720863910995, Kbar_2=2, Kbar_3=3, C7=3.278602262107158.
P2-W06 P3=6.551984749375764, C4=2.0815401022567985, P6=5.958862592491297,
Kbar_2=2, Kbar_3=3, C7=3.3074708206644825.
P2-W22 P3=C4=2 (pass), P6=3.295081967213115, Kbar_3=3,
C7=3.295081967213115 (P6<=C7 holds at equality).

Interpretation:

- **P2-W04-CLOSEDWALK-FCC** and **P2-W22-MS-QUAD-47** were the two Round-1
  provisional gate-only passers (PO-1 and PO-2). Both are **additionally
  refuted by v7** from their own reported values; the actual copied manifests
  fail gate v7 with exactly the predicted checks.
- **P2-W06-LOOPED-HOM-MONOMIAL-V6-04** was already refuted in Round 1 by the
  global validity failure φ(C6) < α(C6). Its reported values also violate all
  four new checks, so v7 now additionally rejects it at the gate; this is not
  a newly found mathematical kill.
- **17 candidates are unaffected by the four new checks** (values satisfy all
  four inequalities), with their Round-1 proof-level classifications
  unchanged:
  - pod1 (2): `P1A-W2-AP-RADIAL-01`, `POD1C-FINITE-POSET-ANSATZ`
  - pod2 (15): `P2-W01-BUDGETRAY`, `P2-W01-DIAGTWIST`,
    `P2-W02-POSET-CLOSURE-01`, `P2-W03-CLIQUE-OH-CUTS`,
    `P2-W03-THETA-GEOM-CAP`, `P2-W09-GATE-MIRAGE-ALPHAOMEGA`,
    `P2-W10-004`, `P2-W15-CHIBARF-RATIO-T016`,
    `P2-W15-THETA-RATIO-T004`, `P2-W15-THETA-REFLECT-T097`,
    `P2-W17-BULGE-THRESH`, `P2-W17-RAW-UNION`, `P2-W18-POSET-FEAS-01`,
    `P2-W19-WINDOW-POINT`, `P2-W21-ENTROPY-MIXTURE-T0081`
- Consequence for the pool: the two provisional passers are removed; the
  only remaining formal gate-only passers are the 17 already-classified
  non-provisional tables, so **no proof-verified survivor exists and the
  v7 co-hom addition creates no new survivor**.

Counts by pod: pod1 2 total / 0 fail / 2 unaffected; pod2 18 total / 3 fail /
15 unaffected.

## Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p3-w13
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

The script re-copies the candidates from the frozen Round-1 tree and rewrites
the `recheck/*/gate_result_v7.json` files deterministically.

## Falsifier

Re-run `script.py`, or run gate v7 directly on the copied manifests. The audit
is refuted if: any of the four new check ids appears in `_checks_species1` /
a Species-1 candidate check list; the P3-BOHR-LINF copy fails v7 or its values
differ from the Round-1 output; any victim's actual v7 `failed_checks` differs
from the predicted set; or any of the 20 SYNC_01 reported values differs from
the candidate's Round-1 `output.json`.

## Files

- `script.py`, `output.json`, `submission.json`, `README.md`
- `recheck/P3-BOHR-LINF/` — copied `manifest.json`, `evaluate.py`,
  `output.json`, and generated `gate_result_v7.json`
- `recheck/affected_species2/<candidate>/` — copied `manifest.json`,
  `evaluate.py`, `output.json`, and generated `gate_result_v7.json` for
  P2-W04-CLOSEDWALK-FCC, P2-W06-LOOPED-HOM-MONOMIAL-V6-04, P2-W22-MS-QUAD-47
