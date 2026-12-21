# P2-W10 — Round-2 refutation audit

- **Agent:** `p2-w10` (pod `pod2_vrana`), workstream `refutation_audit`
- **Redirected assignment:** stop PO-1 search; copy both Round-1 provisional candidate directories into this
  contrib dir, independently rerun the shared v7 verifier on the copies, record exact failed checks/margins, and
  verify the co-homomorphism `P6 <= Kbar_3` (hom `bar(P6) -> K3`, colour classes `{0,1}`, `{2,3}`, `{4,5}`).
- **Status:** both Round-1 candidates are **refuted** as Vrana spectral points by shared gate
  `GATE_VERSION = 2026-12-20-v7`; the hom is verified exactly. No Round-1 or protected files were modified.
- **Deliverables:** `submission.json`, `script.py`, `output.json`, `README.md`, bit-identical candidate copies
  under `copies/`, `po1_tensor_counterexample.py` + `po1_tensor_counterexample_output.json` (supporting note).

## 1. Independent v7 replay on copied candidates

Both Round-1 directories were copied byte-for-byte into `copies/`; the copied `manifest.json`, `evaluate.py`,
`output.json`, `gate_result.json`, `pod_classification.json` hashes match the frozen originals
(`copies_integrity` in `output.json` is all `true`). The shared verifier was run from the campaign root on the
copies only:

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round2/refutation_audit/contrib/p2-w10/copies/P2-W04-CLOSEDWALK-FCC/manifest.json \
  --json-out runs/round2/refutation_audit/contrib/p2-w10/copies/P2-W04-CLOSEDWALK-FCC/gate_result_v7.json
# same for P2-W22-MS-QUAD-47
```

Both runs returned evaluator exit code 0 and verifier exit code 2 (`passed: false`), `gate_version` `2026-12-20-v7`.

### P2-W04-CLOSEDWALK-FCC — 4 failed checks (all co-homomorphism monotonicity)

| failed check | observed | exact margin (lower − upper) |
|---|---|---:|
| `gate0.monotonicity.P3_le_Kbar_2` | P3=2.4369773604518072, Kbar_2=2.0 | **+0.43697736045180724** |
| `gate0.monotonicity.C4_le_Kbar_2` | C4=2.068510089292281, Kbar_2=2.0 | **+0.06851008929228097** |
| `gate0.monotonicity.P6_le_Kbar_3` | P6=3.373720863910995, Kbar_3=3.0 | **+0.3737208639109948** |
| `gate0.monotonicity.P6_le_C7` | P6=3.373720863910995, C7=3.278602262107158 | **+0.0951186018038368** |

The two other monotonicity checks pass: `Cbar7<=C5` (2.4062548822006633 ≤ 2.5516105845956156) and
`C5<=C7` (2.5516105845956156 ≤ 3.278602262107158). All 14-key values (from `gate_result_v7.json`):
`Kbar_2=2`, `Kbar_3=3`, `Kbar_4=4`, `P3=2.4369773604518072`, `C4=2.068510089292281`,
`P6=3.373720863910995`, `C9=4.2153457655663455`, `Pet=5.306768340168354`, `C5=2.5516105845956156`,
`C7=3.278602262107158`, `Cbar7=2.4062548822006633`, `C5_sq=6.510716575420379`,
`C7_sq=10.749232793094174`, `C7_x_Cbar7=7.889152699989488`.

### P2-W22-MS-QUAD-47 — 1 failed check

| failed check | observed | exact margin (lower − upper) |
|---|---|---:|
| `gate0.monotonicity.P6_le_Kbar_3` | P6=3.295081967213115 (=201/61), Kbar_3=3.0 | **+18/61 = +0.29508196721311475** |

All five other monotonicity checks pass, including equalities `P6<=C7` (both 3.295081967213115),
`P3<=Kbar_2` (2≤2), `C4<=Kbar_2` (2≤2), and `Cbar7<=C5` (2.295081967213115 ≤ 2.333333333333334),
`C5<=C7`. The exact rational P6 value is `201/61 = 3.2950819672131147... > 3 = Kbar_3`, so the strict violation
margin is `18/61`. Other values: `Kbar_2=2`, `Kbar_4=4`, `C9=4.2950819672131155`,
`Pet=4.000000000000001`, `C5=2.333333333333334`, `Cbar7=2.295081967213115`,
`C5_sq=5.090909090909093`, `C7_sq=10.703427719821162`, `C7_x_Cbar7=7.385991058122205`.

Both results are reproducible with `script.py` (it re-invokes the shared v7 verifier on the copies and writes
`gate_result_v7.json` under each copy directory).

## 2. Explicit verification of the hom `bar(P6) -> K3` (co-hom `P6 <= Kbar_3`)

Label `P6` vertices `0-1-2-3-4-5`. Its complement `bar(P6)` has the 10 nonconsecutive edges
`(0,2),(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,4),(2,5),(3,5)`. Define
$$f:\bar{P6}\to K_3,\qquad f=[0,0,1,1,2,2],$$
i.e. colour classes `{0,1}`, `{2,3}`, `{4,5}`. The script checks, using integer arithmetic only:

- each class is an independent set in `bar(P6)` (equivalently each pair is an edge of `P6`);
- every one of the 10 edges of `bar(P6)` joins two different classes, hence maps to an edge of the complete
  graph `K3` (`f` has no same-colour edge; `K3` includes all distinct-colour pairs);
- all three target colours and all 10 edges are accounted for.

Therefore `f` is a graph homomorphism `bar(P6) -> K3 = bar(Kbar_3)`, equivalently the co-homomorphism
`P6 <= Kbar_3`. Under Vrana's P4 co-homomorphism monotonicity every spectral point must satisfy
`f(P6) <= f(Kbar_3)`. `P2-W22-MS-QUAD-47` violates this with `201/61 > 3` (margin `18/61`); the same hom is one
of the four failures of `P2-W04-CLOSEDWALK-FCC` (`P6=3.373720863910995 > 3=Kbar_3`). The hom verification is
recorded in `output.json` under `p6bar_to_k3_hom` with `all_barP6_edges_map_to_K3_edges = true` and all
`is_independent_in_barP6 = true`.

## 3. Supporting note: PO-1 tensor-closure counterexample (from our redirected PO-1 task)

Before the redirect we produced an exact rational counterexample to `C(C7) ⊗ C(C7) ⊆ C(C7 ⊠ C7)` for the
`P2-W04-CLOSEDWALK-FCC` corner, independently of the co-homomorphism kill. It is included here only as a
supporting reproduction note (`po1_tensor_counterexample.py`, exact stdlib `fractions`/integer-root arithmetic):

- `w(C7)=19^3·51^(-223/100)=1.0675280867251489...` (`c4=19`, `c5=51`), with certified rational lower bound
  `w_lo=1714750000000000/1606280922556643`.
- `b=c=(L,H,H,L,L,L,L)` on vertices `0..6`, with `H=7298876531/10000000000=0.7298876531`,
  `L=2701123469/20000000000=0.13505617345` (`H+2L=1`). Exact certificate: all independent-set weights ≤1;
  explicit rational fractional edge cover `y` of `b/w_lo` has total
  `3609999999999496836271293/3610000000000000000000000 < 1` and `w_lo·coverage(v) = b_v` at every vertex.
  Thus `b=c∈C(C7)`.
- Independent set `S=[(0,6),(1,4),(2,1),(2,6),(3,4),(4,0),(4,2),(5,5),(6,1),(6,3)]` in `C7⊠C7` (pairwise
  nonadjacent) has `(b⊗c)(S)=407296067994782593961/400000000000000000000=1.0182401699869565 > 1`, violating
  `STAB(C7⊠C7)^o`; hence `b⊗c ∉ C(C7⊠C7)`. At the exact vertex `H=5-4w`, `L=2(w-1)`, the weight is
  `H²+4HL+5L² = 1+4(w-1)² > 1`.

This does not affect the audit verdicts above (both candidates are killed by v7 co-homomorphisms); it is an
independent exact refutation of the PO-1 global tensor-closure axiom.

## 4. Files

- `script.py` — reruns v7 on copies, computes margins, verifies the hom, writes `output.json`.
- `output.json` — exact captured output (`v7_results`, `p6bar_to_k3_hom`, `copies_integrity`,
  `msquad_exact_rational_margin`, `po1_tensor_closure_counterexample_note`).
- `copies/P2-W04-CLOSEDWALK-FCC/` and `copies/P2-W22-MS-QUAD-47/` — bit-identical copies plus our
  `gate_result_v7.json` and `verify_stdout_v7.txt`.
- `po1_tensor_counterexample.py`, `po1_tensor_counterexample_output.json` — exact PO-1 note (stdlib only).
- `submission.json` — machine-readable summary.

Reproduce from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
