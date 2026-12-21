# qd-p3-w02 — d=10 multi-layer / generalized Gao blow-up constructions

**Agent:** `qd-p3-w02` (Pod 3, seat `d10`, worker 2/12 of Part A).
**Write scope:** this directory only. No git, no installs, no other agents spawned.
**Environment for every run:** `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline result (honest labels)

| item | value |
|---|---|
| best d=10 materialized witness in this directory | **M = 134,753** (`witness_d10_M134753_canonicalPS.json`) |
| label | **recovery / equal of the prior BPZ d=10 record (134,753)**; **not** a new world record |
| relation to campaign seed 134,705 | +48 |
| relation to d=10 certified-baseline threshold 135,093 | **below** (short by 340) |
| beats certified baseline? | **No** — `135093 * 10^160 > 32588407547461085^10 >= 134753 * 10^160`; root `3.25802073729324` |
| pinned verifier | `ok=true`, `status=verified`, `accepted_as_certificate=1`, `failed=0`, both exact methods pass, 0 conflicts |
| witness sha256 | `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94` |
| new witness > 134,753? | **none produced** |
| maximality | the canonical Gao d=10 code is **maximal**: exact census over all 16,807 second-coordinate layers gives **0** single-point-addable vertices |

Note on the earlier provisional "M=135002 cavity extension": that artifact belongs to
`qd-pod3` and was caused by a 2-D mask-indexing bug (`forbidden[W-1]` instead of
`forbidden[:, W-1]`); the pinned verifier rejected it with an explicit conflict, and
the pod lead retracted it. My independent `s02` addability census (boolean
neighborhood unions, no packed 2-D masks) already gave **0 addable vertices**, in
agreement with the corrected result. Any follow-up should treat M=134753 as maximal
against single-point additions.

## Exact commands and captured outputs

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w02
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" $PY -B -W error s01_verify_gadgets.py      2>&1 | tee out/s01_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error s02_fibers.py             2>&1 | tee out/s02_stdout.txt   # ~82 s (writes 35 MB temp .npy, removed after)
CUDA_VISIBLE_DEVICES="" $PY -B -W error s03_materialize_canonical.py 2>&1 | tee out/s03_stdout.txt
cd ../../../..
CUDA_VISIBLE_DEVICES="" $PY -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w02/out/s03_verifier_report.json \
  2>&1 | tee runs/round1/pod3_lower_bound/agents/qd-p3-w02/out/s03_verifier_stdout.txt
cd runs/round1/pod3_lower_bound/agents/qd-p3-w02
CUDA_VISIBLE_DEVICES="" $PY -B -W error s04_orient_aux.py         2>&1 | tee out/s04_stdout.txt   # ~430 s (two 100k-swap heuristic runs)
CUDA_VISIBLE_DEVICES="" $PY -B -W error s05_profile_caps.py       2>&1 | tee out/s05_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error s06_bpz_binary_d10.py     2>&1 | tee out/s06_stdout.txt
```

## 1. Exact gadget re-verification (`s01`, `gaolib.py`)

Both available d=5 gadgets were re-verified from raw coordinates by exact integer
enumeration: independence of `I`, `P^H`, `P^V`, `X`; all private pairs exact
(`N(q) cap I = {r}`); complementary transversals; `X cap N(P^H) cap N(P^V) = empty`;
recomputed `X^0`, `X^H`, `X^V`; profile sizes.

| gadget | provenance | exact profile `(a,t,s,o,h,v)` |
|---|---|---|
| canonical Polak–Schrijver / BPZ (8 private pairs) | prior w09 `base_data.json` (decoded from public `ShannonC7/SmallPowers.lean`) | `(367, 8, 367, 322, 26, 19)` |
| w07 seed gadget (7 private pairs, t=4 selected) | prior w07 `gadget.json` (campaign d5 seed) | `(367, 4, 367, 349, 9, 9)` |

Exact binary Gao profiles (`a12 = (a1-t1)(a2-t2)+t1 s2+s1 t2`):

| ordered pair | resulting profile | M |
|---|---|---:|
| canonical + canonical | `(134753, 5152, 134689, 105709, 14490, 14490)` | **134,753** |
| canonical + w07 (either order) | `(134721, 4080, 134689, 113188, 11972, 9529)` | 134,721 |
| w07 + w07 | `(134705, 2792, 134689, 122125, 6282, 6282)` | 134,705 |

The canonical+canonical product has an exact block certificate: 7 Cartesian blocks
`B1xB2` (128,881), `R1xX2^0` (2,576), `PH1xX2^H` (208), `PV1xX2^V` (152),
`X1^0xR2` (2,576), `X1^HxP2^V` (208), `X1^VxP2^H` (152); every factor set is
independent and all 21 block pairs are cross-independent in at least one coordinate
(exact pairwise checks in `s01_verify_gadgets.py`; recorded in `out/s01_gadgets.json`).

## 2. Fiber/multi-layer census and maximality (`s02`)

The canonical d=10 code (M=134,753) was decomposed into fibers over the second
coordinate (16,807 possible layers):

- 710 used layers, total 134,753 points;
- fiber-size histogram: `{8: 335, 19: 5, 26: 3, 341: 3, 348: 5, 359: 327, 367: 32}`;
- for every one of the 16,807 layers the allowed first-coordinate set (points
  nonconfusable with all neighboring fibers) is **empty**;
- **total addable vertices in Z7^10 = 0** → the code is a maximal independent set
  (its closed confusability neighborhoods cover all 7^10 = 282,475,249 vertices).

This is the rigorous negative result for single-point cavity extensions of this
witness; it is consistent with the pod lead's corrected cavity computation.

## 3. Materialized witness and pinned verification (`s03`)

- File: `witness_d10_M134753_canonicalPS.json` (M=134,753 explicit `Z7^10` points).
- sha256: `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`.
- Pinned verifier v1.1.0 report: `out/s03_verifier_report.json`
  (`ok=true`, `accepted=true`, `status=verified`, `summary.accepted_as_certificate=1`,
  `passed=1`, `failed=0`; methods `bigint_grid_shifted_union` and
  `direct_bucketed_cyclic_chebyshev` both pass; `beats_certified_baseline=false`;
  `minimal_integer_M_to_beat_baseline=135093`; `root_M=3.25802073729324`).
- Honest label: this **equals** the prior BPZ d=10 record 134,753 (w08/w09) and
  improves on the campaign seed 134,705, but is **340 short** of the baseline-beating
  d=10 threshold 135,093. It is not a world record and does not move the corridor.

## 4. Orientation census, auxiliary-X and routed-family search (`s04`)

- Canonical PS gadget: only **32 of 256** complementary-transversal orientations
  make both transversals independent. Over all 32 valid orientations and all 7^5
  translations `X=(I+c)\Z`, the best auxiliary size is **s=359** (min overlap 8;
  bits=19). The paper's BPZ auxiliary `X` (a non-translate: `T(I)` with two word
  replacements) achieves **s=367** at orientation bits=67. `a12=359^2+16*367=134753`.
- w07 seed gadget: all **1,322** valid partial orientations × all 16,807
  translations of `I`, exact min overlap via FFT convolution verified at the argmin
  by exact set counting. Best `a12` per selected private-pair count `t`:

| t | best s | best a12 |
|---:|---:|---:|
| 1 | 367 | 134,690 |
| 2 | 367 | 134,693 |
| 3 | 367 | 134,698 |
| 4 | 367 | **134,705** |
| 5 | 365 | 134,694 |
| 6 | 363 | 134,677 |
| 7 | 361 | 134,654 |

  Overall best for the w07 seed family: **134,705** (reproduces w07).
- Bounded auxiliary search: bucketed 1-swap plateau local search inside `V\Z`
  (exactly maintained conflict counts) for 100,000 swaps on each of the two best
  canonical orientations found **no independent X larger than 367**
  (bits 19: starts/ends 359; bits 67: starts/ends 367). This is a bounded heuristic,
  not an optimality proof. (Any independent X ≥368 in Z7^5 would itself be a new d5
  record and would square to ≥135,424 > baseline; none was found.)

## 5. Generalized Gao / heterogeneous / multi-layer profile arithmetic (`s05`)

Exact private-neighbour censuses `T_d` (upper bounds on selectable private pairs `t`)
of the available seeds and theta-floor bounds `S_d = floor(3.31766720741^d)`:

| d | best known A_d | private neighbours T_d | S_d |
|---:|---:|---:|---:|
| 1 | 3 | 2 | 3 |
| 2 | 10 | 5 | 11 |
| 3 | 33 | 4 | 36 |
| 4 | 108 | 6 | 121 |
| 5 | 367 | 8 (canonical gadget) | 401 |
| 6 | 1120 | 238 | 1333 |
| 7 | 3686 | 1261 | 4424 |
| 8 | 12143 | 2194 (prior w07 census) | 14677 |

- **Binary Gao cap (verified d5 profiles):** the exact maximum over all ordered
  pairs of the verified profiles `{canonical, rev canonical, w07, rev w07}` is
  **134,753** (canonical+canonical). No heterogeneous choice can change this:
  Theorem 1 changes only `(s,o,h,v)`; `a_LR` and `t_LR` depend only on the input
  `a,t,s`, so `a_LR` at d=10 is fixed by the binary formula.
- **Exact threshold arithmetic** to reach 135,093 from a binary product with
  `a=367, s=367`: `a12 = 367^2 + t1 t2`, so one needs `t1 t2 >= 404`. Since the
  canonical code has only `t=8` private pairs, the best symmetric value is
  `367^2+8^2=134753` (340 short). If one varied `s` while keeping `t=8`, one would
  need `s >= 389` (`(359)^2+16s >= 135093`), which is impossible with `s=367` and
  would require a d5 independent set larger than 367 (not available). At `t=4`,
  one would need `s >= 416`.
- **k>=3 multi-layer trees:** A universal recursive bound using only the theta
  floors and private-neighbour counts is recorded in `out/s05_profile_caps.json`,
  but it is **too loose to be conclusive** (it exceeds 135,093 for many partitions
  because `S_d` is loose for small d); I do **not** claim a universal cap from it.
  What is exact: for the verified small-gadget profiles (d4 `(108,2,108,101,2,5)`,
  d3 `(33,1,33,29,1,3)`, established read-only by sibling w19) the best hetero Gao
  product is d=7 M=3,566 (`4+3`), and k>=3 pure products such as
  `4+3+3 = 117,612`, `5+4+1 = 118,908`, `5+3+2 = 121,110` are far below 134,753.
  No k>=3 tree over the verified gadgets approaches 135,093; a multi-layer tree
  reaching the d=10 threshold would require a new larger d<=5 base gadget (e.g.
  d5 A>=368 or s>=389), not a routing change.

## 6. BPZ two-input rules at d=10 (`s06`)

Using the exact Appendix-A tables extracted read-only by prior w08, with
`w = phi(canonical) = (B,N,A,D,O,H,V) = (359,322,19,26,8,8,8)` and its h<->v variant
`wrev = (359,322,26,19,8,8,8)`:

- all four `S2a` ordered pairings give main size `F_B+F_O = 134,753`;
- all four `S2b` pairings give 129,241.

So the non-binary two-input BPZ rules at d=10 do not exceed the Gao product 134,753.

## Files and sha256

Scripts (`script_sha` in `submission.json`):
- `gaolib.py`, `s01_verify_gadgets.py`, `s02_fibers.py`,
  `s03_materialize_canonical.py`, `s04_orient_aux.py`,
  `s05_profile_caps.py`, `s06_bpz_binary_d10.py`.
- Inputs copied from read-only prior: `input_w07_gadget.json`
  (`d400153d…`), `input_w09_base_data.json` (`97c23cd3…`).

Outputs:
- `witness_d10_M134753_canonicalPS.json` — sha256
  `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`.
- `out/s01_gadgets.json` (`751647be…`), `out/s02_fibers.json` (`77ff6e2d…`),
  `out/s03_materialize.json` (`294bce78…`), `out/s03_verifier_report.json`
  (`e29f8111…`), `out/s04_orient_aux.json` (`bc411c6e…`),
  `out/s05_profile_caps.json` (`d1a62a2d…`), `out/s06_bpz_d10.json`
  (`3c6d4f2a…`), plus captured stdout logs `out/s0*_stdout.txt`.

## Limitations

- No baseline-beating witness; best M=134,753 is a recovery of the prior BPZ
  d=10 record, not a new world record. d=10 threshold 135,093 remains open here.
- Maximality of the canonical Gao d=10 code is proven only against single-point
  additions; exchanges/removals or different constructions are not excluded.
- The auxiliary-X local search is bounded (100k swaps) and heuristic.
- Binary Gao profiles are exact for the verified gadget profiles; larger s would
  require a new d5 independent set (not found). The theta-only k>=3 bound is loose
  and explicitly not claimed as a proof of a universal cap.
- All work is exact finite arithmetic on explicit integer coordinates; no floats
  are used in any independence/profile/certificate decision.
