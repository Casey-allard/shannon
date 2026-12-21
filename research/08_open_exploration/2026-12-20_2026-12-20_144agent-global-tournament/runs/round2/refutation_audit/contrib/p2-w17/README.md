# p2-w17 — Round-2 refutation audit

**Agent:** `p2-w17` · **Pod:** `pod2_vrana` · **Workstream:** `refutation_audit`
**Status:** `computer-assisted (exact arithmetic)`

## Task

Independent copy + shared GATE **v7** (`2026-12-20-v7`) rerun on both frozen Round-1
provisional candidates, exact failed-check lists, verification of the co-homomorphism
`hom(P6bar -> K3)`, and an exact rational reproduction of the `P2-W22-MS-QUAD-47`
monotonicity violation. Round-1 artifacts were read-only; nothing was committed.

## Results

### 1. Shared v7 verifier on independent copies

Both Round-1 candidate directories were freshly copied into
`candidates/P2-W04-CLOSEDWALK-FCC/` and `candidates/P2-W22-MS-QUAD-47/`
(sha256 of `manifest.json`, `evaluate.py`, `output.json` match the frozen sources).
The copied evaluators were re-run directly, then the shared v7 verifier was run with
`--json-out` inside each copied directory. Both verifier runs exited `2` (`passed: false`).

**`P2-W04-CLOSEDWALK-FCC` — 4 failed checks (all co-hom monotonicity):**

| failed check | observed | required |
|---|---|---|
| `gate0.monotonicity.P3_le_Kbar_2` | `P3=2.4369773604518072`, `Kbar_2=2.0` | `P3 <= Kbar_2` |
| `gate0.monotonicity.C4_le_Kbar_2` | `C4=2.068510089292281`, `Kbar_2=2.0` | `C4 <= Kbar_2` |
| `gate0.monotonicity.P6_le_Kbar_3` | `P6=3.373720863910995`, `Kbar_3=3.0` | `P6 <= Kbar_3` |
| `gate0.monotonicity.P6_le_C7` | `P6=3.373720863910995`, `C7=3.278602262107158` | `P6 <= C7` |

**`P2-W22-MS-QUAD-47` — exactly 1 failed check:**

| failed check | observed | required |
|---|---|---|
| `gate0.monotonicity.P6_le_Kbar_3` | `P6=3.295081967213115`, `Kbar_3=3.0` | `P6 <= Kbar_3` |

The MS-QUAD `phi(P6)` is visually `201/61` in floating point
(`201/61 = 3.2950819672131146...`); the strict failure is `201/61 > 3` with margin
`18/61 = 0.2950819672...`. All other v7 checks passed for MS-QUAD (including
`P6 <= C7`, where `phi(P6)=phi(C7)=201/61`).

### 2. Verified co-homomorphism `P6bar -> K3`

Graph-homomorphism maps are built independently as integer adjacency matrices:

- `P6` path `0-1-2-3-4-5`; `P6bar` complement has **10 edges**:
  `(0,2),(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,4),(2,5),(3,5)`.
- Map `f = [0,0,1,1,2,2]`, i.e. colour classes `{0,1} -> 0`, `{2,3} -> 1`, `{4,5} -> 2`.
- Each colour class is an edge of `P6`, hence an independent set in `P6bar`;
  every one of the 10 edges of `P6bar` maps to a distinct pair (an edge) in `K3`.
- **Verified:** `all_domain_edges_map_to_K3_edges = true`,
  `classes_are_edges_of_P6_hence_independent_in_P6bar = true`, `hom_verified = true`.

Because `K3 = bar(Kbar_3)`, this co-homomorphism in the order convention
(`G <= H` iff `hom(bar G -> bar H)`) gives the necessary spectral-point inequality
`phi(P6) <= phi(Kbar_3)`. MS-QUAD violates it.

### 3. Exact rational support certificate for MS-QUAD

For `q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x`, exact support enumeration over `Q`
(`script.py`, `q_exact_support`) gives:

- **`q(P6) = 61/201`, `phi(P6) = 201/61`.**
  - Winning support `S = {0,1,2,3,5}` with
    `x = (49/201, 21/201, 21/201, 49/201, 61/201)` on `S`
    (`21/201=7/67`); all entries positive, sum `1`.
  - `(M_S x)_i = 61/201 = q` for every `i in S`; dual values on the complement
    are `(Mx)_4 = 440/1407 = 0.312722... > 61/201`.
  - Exact quadratic value `x^T M x = 61/201`; all non-singular KKT supports were
    enumerated (`-1/t=-7/4` is not an integer, so no principal `M_S` is singular
    since rational eigenvalues of symmetric integer matrices are integers).
- **`q(Kbar_3) = 1/3`, `phi(Kbar_3) = 3`** (uniform `x=(1/3,1/3,1/3)`, `M=I`).
- **Strict violation:** `phi(P6) - phi(Kbar_3) = 201/61 - 3 = 18/61 > 0`.

## Reproduction

```bash
cd <campaign root>/runs/round2/refutation_audit/contrib/p2-w17
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

`script.py` (~10.6 s) re-copies both frozen Round-1 candidate dirs into this contrib
directory, reruns their evaluators and the shared v7 verifier (`checks/verify_candidate.py`),
writes `gate_result.json` inside each copied candidate dir, verifies the co-hom map,
and performs the exact rational QP certificate. It prints and writes `output.json`.
Environment: `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`.
No `__pycache__`, no commits, no Round-1 writes.

## Files

- `script.py`, `output.json`, `README.md`, `submission.json`
- `candidates/P2-W04-CLOSEDWALK-FCC/{manifest.json,evaluate.py,output.json,gate_result.json,...}`
- `candidates/P2-W22-MS-QUAD-47/{manifest.json,evaluate.py,output.json,gate_result.json,...}`
- `logs/` — direct evaluator/verifier stdout/stderr captures.

Copy SHA-256 (frozen = copied):
- W04 `manifest.json` `e6f3080c63fb08600e2f8b85fe7a297261b165bc64e8f7a68d96630a84e14f1d`,
  `evaluate.py` `e2cc487d4b2fe136e53eaf380374f23dc6156f5fd7bb65070db8f3e6ee8b0fb4`,
  `output.json` `3fd5f7de174f0da993be7637e99cda724f0608d90e6e676b270bb94963e43477`.
- MS-QUAD `manifest.json` `6a0af067c5aa6903d2028f97d8d9eee9908b9ecc30d5bc6f0f818a9d9107c5d4`,
  `evaluate.py` `85da25aa970210fbe510a904fe7bb71dc92010f0ac459a6cacd08b35606144e8`,
  `output.json` `fc662a0541db79025c7479ad12bd5483950dafe4e4b59e1b97e87f59e0e87beb`.
