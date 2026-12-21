# p2-w22 — Round-2 refutation audit reproduction (MS-QUAD-47)

**Status: `refuted` / `killed` as a Vrana spectral point.** Independent exact
reproduction of the gate-v7 kill of `P2-W22-MS-QUAD-47`.

## Exact result

Object: `phi(G)=1/q(G)`, `q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x`.

- Exact exhaustive KKT/support enumeration over all `2^n-1` supports with
  `fractions.Fraction` arithmetic:
  - `q(P6)=61/201`, `phi(P6)=201/61=3.2950819672131146...`
  - `q(Kbar_3)=1/3`, `phi(Kbar_3)=3`
  - also `q(C7)=61/201` (`phi=201/61`), `q(Cbar7)=61/140`
    (`phi=140/61`), `q(C5)=3/7` (`phi=7/3`).
- Explicit witness `x=(61,0,49,21,21,49)/201` has `sum x=1`,
  `x>=0`, and `x^T(I+(4/7)A_{P6})x=61/201`, hence `phi(P6)>=201/61`.
- Co-homomorphism order: `G <= H` iff there is a graph homomorphism
  `bar(G) -> bar(H)`; monotonicity requires `phi(G) <= phi(H)`.
  - `P6 <= Kbar_3`: `bar(P6) -> K3 = bar(Kbar_3)` via vertex map
    `0->0, 1->0, 2->1, 3->1, 4->2, 5->2` (colour classes
    `{0,1},{2,3},{4,5}`). All 10 edges of `bar(P6)` join different colours.
  - `Kbar_3 <= P6`: independent 3-set `{0,2,4}` in P6.
  - Hence P6 and Kbar_3 are co-homomorphism equivalent, and monotonicity
    would force `phi(P6)=phi(Kbar_3)=3`; instead
    `phi(P6)-phi(Kbar_3)=18/61 > 0`.
- Validity is intact: `alpha(P6)=3 <= 201/61=phi(P6)`. The failing axiom is
  Vrana co-homomorphism monotonicity (P4), not validity.

## Shared gate v7 reproduction

The frozen Round-1 candidate files were copied read-only-equivalent into
`candidate_copy/` (Round-1 untouched). Running the shared verifier:

`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py --manifest .../candidate_copy/manifest.json --json-out .../gate_result_v7.json`

gives `gate_version: 2026-12-20-v7`, `passed: false`, and the **only** failed
check `gate0.monotonicity.P6_le_Kbar_3` (observed `Kbar_3=3.0`,
`P6=3.295081967213115`). `P3_le_Kbar_2`, `C4_le_Kbar_2`, and `P6_le_C7`
pass (the latter as exact equality `201/61=201/61`).

## Files

- `reproduce.py` — standalone exact rational certificate (exits 0; ~0.09 s).
- `output.json` — exact captured output; sha256
  `31fbbf65bcc308d79b6d361bcf5662e7ff901a2feb8f6176aa272d4e174a8f9f`.
- `gate_result_v7.json` — shared verifier output on the copied candidate;
  sha256 `9b20cfdba61cad695e8badc8a0c6ec5a7bb6d38e05d37d52f28aeafdbd26f8da`.
- `submission.json`, `candidate_copy/*` (copies of frozen Round-1 candidate).

No Round-1 artifacts were modified. No commits. No `__pycache__`.
