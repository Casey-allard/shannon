# Refutation audit reproduction — `pod1-limits` (ORD-5)

**Purpose:** independently reproduce the gate-v7 kill certificates for the two
Round-1 provisional PO objects, per the lead's request.

## 1. Gate-v7 co-homomorphism certificates (exact)
Order convention: \(G\le H\) iff there is a graph homomorphism \(\bar G\to\bar H\).
Backtracking finds the following edge-preserving maps (all verified edge-by-edge):

| assertion | hom on complements | map |
|---|---|---|
| \(\overline C_7\le C_5\) | \(C_7\to \overline{C_5}\) | `[0,2,0,2,4,1,3]` |
| \(C_5\le C_7\) | \(\overline{C_5}\to\overline{C_7}\) | `[0,0,2,2,4]` |
| \(P_3\le \overline K_2\) | \(\overline{P_3}\to K_2\) | `[0,0,1]` |
| \(C_4\le \overline K_2\) | \(\overline{C_4}\to K_2\) | `[0,0,1,1]` |
| \(P_6\le \overline K_3\) | \(\overline{P_6}\to K_3\) | `[0,0,2,2,1,1]` |
| \(P_6\le C_7\) | \(\overline{P_6}\to\overline{C_7}\) | `[0,0,4,4,2,2]` |

## 2. PO-2 kill
\(P_6\le\overline K_3\) plus \(\varphi(\overline K_3)=3\) forces
\(\varphi(P_6)\le3\). The PO-2 functional gives
\(\varphi(P_6)=201/61=3.2950819672\ldots>3\) (excess \(18/61\)). Exact rational
check in `audit.py`.

## 3. Fresh shared-gate v7 runs (independent)
Run from the campaign root against the frozen Round-1 manifests, without
modifying them:

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py --manifest <frozen manifest> \
  --json-out gate_v7_<candidate>.json
```

| candidate | gate v7 verdict | failed checks |
|---|---|---|
| `P2-W04-CLOSEDWALK-FCC` | **False** (exit 2) | `gate0.monotonicity.P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `P6_le_C7` |
| `P2-W22-MS-QUAD-47` | **False** (exit 2) | `gate0.monotonicity.P6_le_Kbar_3` |

Gate file sha256: `checks/verify_candidate.py` =
`428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8`.
Frozen candidate hashes are in `sha256.txt`.

## Files
`audit.py`, `output.json`, `err.log` (empty), `gate_v7_P2-W04-CLOSEDWALK-FCC.*`,
`gate_v7_P2-W22-MS-QUAD-47.*`, `sha256.txt`, `submission.json`, `README.md`.

Status: computer-assisted (exact arithmetic) for the hom maps and the
`201/61>3` comparison; fresh formal gate verdicts for the two candidates.
