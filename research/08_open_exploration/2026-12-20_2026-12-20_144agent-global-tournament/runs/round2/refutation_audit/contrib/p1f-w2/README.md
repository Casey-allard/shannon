# p1f-w2 — independent refutation audit reproduction (Round 2)

**Agent:** `p1f-w2` · **Dir:** `runs/round2/refutation_audit/contrib/p1f-w2/`
**Purpose:** independently reproduce (i) all six gate-v7 monotonicity homomorphism
witnesses, (ii) the PO-1 `P2-W04-CLOSEDWALK-FCC` refutation values, and
(iii) the PO-2 `P2-W22-MS-QUAD-47` P6 refutation `P6=201/61>3`.

Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json` (exit 0, ~20 s, `run.log` empty).

## 1. Gate-v7 monotonicity homomorphisms (exact)

Convention `G ≤ H ⇔ hom(Ḡ → H̄)`; all six pairs verified by exact backtracking and
edge-preservation certification (`output.json: gate_v7_monotonicity_homomorphisms`):

| relation | complement hom | explicit map |
|---|---|---|
| `P3 ≤ Kbar_2` | `P3̄ → K2` | `[0,0,1]` |
| `C4 ≤ Kbar_2` | `C4̄ → K2` | `[0,0,1,1]` |
| `P6 ≤ Kbar_3` | `P6̄ → K3` | `[0,0,2,2,1,1]` |
| `P6 ≤ C7` | `P6̄ → C7̄` | `[0,0,4,4,2,2]` |
| `Cbar7 ≤ C5` | `C7 → C5̄` | `[0,2,0,2,4,1,3]` |
| `C5 ≤ C7` | `C5̄ → C7̄` | `[0,0,2,2,4]` |

Note the codomains `C5̄` and `C5` carry different labelings (complement of `C5` has
edges `{i,i+2}`), so the maps are certified against the actual complement matrices.
All six: `all_six_verified = true`.

## 2. PO-1 `P2-W04-CLOSEDWALK-FCC` — recomputed and refuted

Recomputed all 14 gate values independently from `c_j=((I+A)^j)_{vv}`,
`w=c4^3·c5^(-2.23)`, `φ=χ̄_f/w0` (regular) and corner LP (P3,P6); max deviation from
the frozen Round-1 `output.json` is `1.78e-15`. Violations against forced values:

- `P3 = 2.4369773604518072 > 2` (violates `P3 ≤ Kbar_2`, excess `+0.4369773605`)
- `C4 = 2.068510089292281 > 2` (violates `C4 ≤ Kbar_2`, excess `+0.0685100893`)
- `P6 = 3.373720863910995 > 3` (violates `P6 ≤ Kbar_3`, excess `+0.3737208639`)
- `P6 − C7 = 3.373720864 − 3.278602262 = +0.0951186018` (violates `P6 ≤ C7`)

Exact integer checks: `61^223 > 9261^100` **true** (bits 1323 vs 1318);
`8^50·6859^100 > 9^50·51^223` **true** (C9⊠C9 tensor-closure witness);
`8^100·6859^100 < 9^100·51^223` **true** (`w0<9/8`, `b∈STAB(C9)°`).

## 3. PO-2 `P2-W22-MS-QUAD-47` — exact P6 refutation

`φ(G)=1/min_{x∈Δ} x^T(I+(4/7)A_G)x`. On `P6` we enumerate all `2^6−1=63` nonempty
supports in exact `Fraction` arithmetic, solve the KKT stationarity system
`M_{SS}x=λ1`, `Σx=1`, keep the 3 feasible KKT candidates, and find the exact global
minimum `q = 61/201` at support `S={0,1,2,3,5}`:

```
x* = (49/201, 7/67, 7/67, 49/201, 0, 61/201)
M x* = (61/201, 61/201, 61/201, 61/201, 440/1407, 61/201)
q = x*^T M x* = 61/201,   φ(P6) = 201/61 = 3.295081967213114...
```

Outside-support KKT gradient `440/1407 = 0.31272... ≥ 61/201 = 0.30348...`, so the
KKT point is the global minimum among all supports. Margin over 3:
`201/61 − 3 = 18/61 = 0.2950819672... > 0`. Since `P6 ≤ Kbar_3` and
`φ(Kbar_3)=3`, this immediately refutes PO-2: `φ(P6)=201/61 > 3 = φ(Kbar_3)`.

## 4. Hashes (sha256)

See `hashes.json` (script.py, output.json, run.log, seven frozen Round-1 candidate
files, `checks/verify_candidate.py`, `SYNC_01.md`, `ROUND2_BRIEF.md`).
`script_sha256` and frozen hashes are also embedded in `output.json`.

## Verdict

- `P2-W04-CLOSEDWALK-FCC`: **REFUTED** (co-hom monotonicity + tensor closure).
- `P2-W22-MS-QUAD-47`: **REFUTED** by `P6=201/61>3` (co-hom monotonicity `P6 ≤ Kbar_3`).
- All six gate-v7 monotonicity pairs independently verified with explicit maps.
