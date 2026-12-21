# c7-e-w2 — Phase 24: targeted B1 search on P2 — new min `.1703205` (positive), no negative

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-141`) |
| Target | targeted search `B1<0` on P2 (dim24): variable-support LP vertices, edges/faces, convex mixtures, boundary rays, `p=uniform+By`, SLSQP/Powell/multistart |
| Status | **negative-coverage** — no `B1≤0` among 1,488 points; new minimum `B1=+.1703205176` at support-25 LP vertex `LP_1` (`gauss_1`), beating prior min `.17877708`; 22 points below prior min; p2 `.1810922`; SLSQP/Powell return p2 |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_p2_b1_search.py`, `outputs/01_p2_b1_search.json` |

---

## 0. B1 evaluator / verified values

`B1=2−E C_1−E C_2−2Λln(1/u1)=Σ_i(1−E C_i)−target`, n2 `P2={p≥0:W_2p=θ^{-2}1}`;
evaluator via exact prefix recursion over positive prefixes; float64.

| point | `E C` | `B1` | `B2` | `R_J` |
| :--- | :--- | ---: | ---: | ---: |
| p2 | `[.73972229,.85066665]` | **`.1810922014`** | `.2261146694` | `.2346965315` |
| p1² | `[.709737,.709737]` | `.3048044383` | `.3890568830` | `.4099998068` |
| uniform n2 | `[.36299394,.36299394]` | `.6544726661` | `.1.060249386` | `1.4071988216` |
| S20 s=.6 (outside P2) | `[.80303888,.88056939]` | `.1632417435` | `.1897704214` | `.1933887094` |

## 1. Search coverage / results (1,488 points)

- **290 random-objective LP vertices:** 120 Gaussian objectives, 90 sparse
  objectives (k=1,2,3,5,8,12,20,30,49), 80 max-atom objectives. Supports
  observed: `21:...`, `23`, `24`, `25`; support histogram in JSON.
  - **min B1 = `.1703205175864`** at `LP_1` (`gauss_1`), support25,
    `EC=[.66397660,.84252001]`, `B2=.2391763521`, `R_J=.2576833623`.
  - 22 of 1,488 points are below the prior minimum `.17877708`; none negative.
  - Lowest vertex ranking: `LP_1 .1703205` (supp25), `LP_102 .1711246` (25),
    `LP_56 .1855826` (25), `LP_88 .1862301` (21), `LP_128 .1869671` (23),
    `LP_169 .1878877` (24), `LP_173 .1881020` (24), `LP_49 .1897746` (25).
- **Edges/faces:** 115 vertex pairs (all pairs among 8 lowest + first 12 LP
  vertices +20 random pairs), 5 interpolation points each = 575 points; min
  B1 remains `.1703205176` (no edge dip below endpoints).
- **Convex mixtures:** 120 random mixtures of `{p2,p1²,uniform}∪290 LP
  vertices`; all above new min; no negative.
- **Boundary rays from uniform:** 400 points `uniform+t v` with random
  nullspace directions `v∈ker W_2`, 5 fractions of positivity bound;
  min B1 remains `.1703205176`; no negative.
- **Deformed directions:** from p2 and from `LP_1` toward uniform/p1²/LP
  vertices at t∈{1e−4..0.7}; all ≥ new min; slopes at p2 below.
- **SLSQP/Powell over convex hull** (softmax over p2,p1²,uniform+8 lowest LP
  vertices; two starts each): all four runs return **p2 B1 `.1810922032`**
  (SLSQP) / `.1810922014` (Powell), success; they converge to the local p2
  minimum, not the global sampled `LP_1` `.1703205`.
- **Slopes at p2** (t=1e−4) all positive: `.81052–1.12381` (uniform .95580,
  p1² .96956, LP_0 1.12381, LP_1 1.04173, LP_2 .81052, LP_3 1.00282).
- **No `B1≤0`:** `any_B1_le_0=false`; `min_B1=.1703205175864>0`.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase24/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_p2_b1_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_p2_b1_search.py` → `outputs/01_p2_b1_search.json` | exact prefix B1 evaluator; 290 LP vertices, 575 edge points, 120 mixtures, 400 boundary rays, deformed directions, SLSQP/Powell, slopes/rankings |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff to `c7-pod-e`

- **No negative B1 on P2** in 1,488 tested points; `any_B1_le_0=false`.
- **New lower minimum:** `B1=.1703205176` at `LP_1` support25
  (`EC=[.6639766,.8425200]`, B2 `.23917635`, RJ `.25768336`), beating prior
  `.17877708`; 22 points below prior min. p2 B1 `.1810922014`; p1² `.30480444`;
  uniform `.65447267`; S20 s=.6 `.1632417435` (outside P2).
- SLSQP/Powell return p2 local min `.1810922`, all slopes at p2 positive
  `.8105–1.1238`; edges/mixtures/rays no negative; no exact proof/certificate;
  nonexhaustive. No unconditional Theta claim; EOH out of scope; corridor
  unchanged.
