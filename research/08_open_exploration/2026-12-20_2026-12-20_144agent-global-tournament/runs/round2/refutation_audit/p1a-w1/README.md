# p1a-w1 — independent refutation audit of PO-2 candidate `P2-W22-MS-QUAD-47`

**Round 2 / refutation_audit** · agent `p1a-w1` · pod `pod1_transplant` · subteam `additive_combinatorics`
**Status of candidate `P2-W22-MS-QUAD-47`: REFUTED** by Vrana co-homomorphism monotonicity under gate v7. This is an independent verification/stand-down note; no PO-2 search continues and no new Θ(C₇) bound is claimed.

## Verdict

The Round-1 functional φ(G)=1/q_{4/7}(G), q_t(G)=min_{x∈Δ} xᵀ(I+tA_G)x, is **not** co-homomorphism-monotone. Gate v7 (`GATE_VERSION = 2026-12-20-v7`, `checks/verify_candidate.py`, SHA-256 `428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`) fails the Round-1 manifest with **exit code 2, `passed: false`, 42 checks, exactly one failed check**:

- `gate0.monotonicity.P6_le_Kbar_3`
- observed `{"Kbar_3": 3.0, "P6": 3.295081967213115}`
- required `P6 <= Kbar_3 (verified co-homomorphism)`

Round-1 had passed gate v6 (which did not include this co-homomorphism check).

## (a) Explicit co-homomorphism `P6 <= Kbar_3`

The order `P6 <= Kbar_3` is a graph homomorphism `bar(P6) -> bar(Kbar_3) = K3`. Take

```
f: {0,1,2,3,4,5} -> {0,1,2},   f = (0,0,1,1,2,2)
```

i.e. colour classes `{0,1}`, `{2,3}`, `{4,5}`. The edges of `bar(P6)` are the 10 pairs at distance ≥2 in P6:

```
02, 03, 04, 05, 13, 14, 15, 24, 25, 35.
```

Every one maps to a pair of distinct colours in `{0,1,2}`, hence to an edge of K3: `02,03,13 -> 01`; `04,05,14,15 -> 02`; `24,25 -> 12`; `35 -> 02`. There is no `bar(P6)` edge inside a colour class (pairs `01,23,45` are edges of P6, hence non-edges of `bar(P6)`). Therefore `f` is a valid homomorphism and `P6 <= Kbar_3` in the co-homomorphism order. Full edge-by-edge map: `cohomomorphism_witness.json`; verified in `output.json → cohomomorphism_witness`.

## (b) Shared gate v7 re-run (Round-1 files read-only)

Run from the campaign root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json \
  --json-out runs/round2/refutation_audit/p1a-w1/gate_v7_result.json
```

Observed: **exit code 2**; `gate_version = 2026-12-20-v7`; `passed = false`; 42 checks; failed checks `["gate0.monotonicity.P6_le_Kbar_3"]`. The saved `gate_v7_result.json` is the captured run (`evaluated_at_utc = 2026-12-21T00:26:06.420429+00:00`, SHA-256 `80d1468dc8a70e2b17c5c638b14f418b900340978d1b7d223a6bcd216c7f49c0`). `script.py` performs a fresh v7 re-run to a temporary JSON file and confirms the same static result (exit 2, same single failing check and observed values), so the ledger does not depend on a stale gate file. Read-only Round-1 manifest/evaluate/output were not modified.

Read-only Round-1 reported values (`runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/output.json`): `P6 = 3.295081967213115`, `Kbar_3 = 3.0`; reported difference `0.295081967213115`.

## (c) Exact rational confirmation

Independent exact KKT support enumeration over `Fraction` (`script.py`):

| graph | exact q_{4/7} | exact φ=1/q | supports checked | singular KKT supports |
|---|---|---|---|---|
| `P6` | `61/201` | `201/61 = 3.2950819672131146…` | 63 (all nonempty) | 0 |
| `Kbar_3` (empty graph on 3 vertices) | `1/3` | `3` | 7 (all nonempty) | 0 |

P6 minimizer: `x = (49/201, 7/67, 7/67, 49/201, 0, 61/201)` on support `{0,1,2,3,5}`; Kbar₃ minimizer uniform `(1/3,1/3,1/3)`. Hence exactly

```
φ(P6) = 201/61 > 3 = φ(Kbar_3)        (201 > 183; excess = 18/61 ≈ 0.2950819672)
```

which violates the required `φ(P6) <= φ(Kbar_3)`. Together with `P6 <= Kbar_3`, this refutes `P2-W22-MS-QUAD-47` as a Vrana spectral point/upper-bound functional. (The candidate's validity inequality `φ ≥ α` is not the issue; the failure is monotonicity.)

## Artifacts

Directory `runs/round2/refutation_audit/p1a-w1/`:

| File | Contents |
|---|---|
| `script.py` | offline deterministic audit: homomorphism check, exact rational q-values via KKT enumeration, fresh gate v7 rerun, comparison to Round-1 values |
| `output.json` | exact captured stdout of `script.py` (full evidence ledger, hashes, all edge maps, gate checks) |
| `gate_v7_result.json` | captured shared-gate v7 result for the read-only Round-1 manifest (42 checks, 1 failed) |
| `cohomomorphism_witness.json` | explicit `bar(P6) -> K3` homomorphism witness with every mapped edge |
| `README.md` | this note |
| `submission.json` | submission contract (status `refuted`, `is_candidate=false`) |

Reproduce:

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/p1a-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.check.json
cmp output.json output.check.json && echo reproduced
```

`script.py` exits 0 deterministically (it prints the ledger; the refuted gate rerun's exit code 2 is recorded inside the ledger). Input hashes: manifest `6a0af067c5aa6903d2028f97d8d9eee9908b9ecc30d5bc6f0f818a9d9107c5d4`, gate script `428ac551…`, Round-1 output `round1_output_sha256` in `output.json`.

## Partial PO-2 artifacts (search stopped per lead)

Before the stop order, partial PO-2 search artifacts were left in `runs/round2/po2_msquad/contrib/p1a-w1/` (`probe_exact.py`, `explore_small.py`, `explore_small_out.txt`, `probe_n6.py`, `probe_n6_out.txt`, `probe_tight_pairs.py`, `probe_tight_pairs_out.txt`, plus `README_PARTIAL.md`). No proof is claimed from them. One already-verified side observation is recorded there for completeness: an exact rational point on `G ⊠ G` for `G = C5[\bar K_2]` gives `q_t(G⊠G) ≤ 1/20 < 1/16 = q_t(G)^2`, so the candidate's global strong-product submultiplicativity also fails independently of the monotonicity refutation. Search was not continued after the stop message.
