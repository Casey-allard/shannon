# qd-p3-w19 — d=7 non-K5 asymmetric lift: d4 M108 × d3 M33 Gao/gadget gluing, twisted/heterogeneous products

- **Agent:** `qd-p3-w19` (Pod 3 lower-bound assault, Part B seat 8/12, seat label `nonK5`)
- **Campaign tree:** `tree-a7e8c2de89848c9d`
- **Write scope:** this directory only. No git, no installs, no new agents. Pinned Python
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`.
- **Baseline:** `B = 3.2588407547461085 = 32588407547461085 / 10^16`; a d=7 witness beats it iff `M >= 3904` (exact integer `3903*10^112 < B_num^7 < 3904*10^112`).
- **Status:** **no baseline-beating witness; target M >= 3904 NOT reached; no corridor movement.**
  Best new construction produced and verified here: **d=7, M=3566** (heterogeneous Gao product
  d4 gadget × d3 gadget, +2 over the pure product 3564). The prior d=7 seed M=3686 was
  re-verified read-only for context and is still 218 short of 3904; it is not a new record of
  this seat. All work is exact integer / exact MILP (HiGHS) or explicitly labelled heuristic/
  time-limited; no floating-point claim is used as a proof of independence.

## Headline numbers

| object | d | M | status | relation to baseline |
|---|---:|---:|---|---|
| pure Cartesian product `I4 × I3` | 7 | 3564 | independent (exact block lemma) | below |
| **new heterogeneous Gao product (this dir)** | **7** | **3566** | **materialized + pinned verifier accepted** | below (threshold 3904) |
| prior d7 seed re-verified read-only | 7 | 3686 | pinned verifier accepted, NOT our record | below (218 short) |
| d4×d3 Gao-route ceiling (arbitrary auxiliary X) | 7 | ≤ 3640 | conditional on theta bound + public α(C7³)=33 | below 3686/3904 |
| same ceiling if α(C7⁴)=108 | 7 | ≤ 3588 | conditional | below |
| certified baseline threshold | 7 | 3904 | exact integer | first beating M |

Exact baseline relations are in `ceilings.json`: `3566*10^112 < 32588407547461085^7` and
`3686*10^112 < 32588407547461085^7`, while `3904*10^112 > 32588407547461085^7`.

## Deliverables and exact commands

Run from this directory unless noted (all commands use the pinned interpreter and
`CUDA_VISIBLE_DEVICES=""`):

```text
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w19
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error census_d4_d3.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gadget_analysis.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_hetero_gao.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error twist_and_relaxation.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_factors_check.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ceilings.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d7_seed_context.py

# pinned shared verifier, from the CAMPAIGN root:
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod3_lower_bound/agents/qd-p3-w19/qd-p3-w19-hetero-gao-d4xd3-d7-M3566-v1.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w19/verifier_M3566_report.json
```

Captured outputs: `*_stdout.txt`, `*_stderr.txt`, `verifier_*_report.json`, `verifier_*_stdout.txt`.
`exact_mis_d3.py` / a bitset MIS attempt for d3 was killed unfinished and removed; not used.

## (a) Census of d4 M108 and d3 M33; Gao gadget profiles

Inputs are read-only copies in this directory: `input_d4_M108.txt` (prior seed, 108 points),
`input_d3_M33.json` (prior Pod-5 witness, 33 points), `input_d7_M3686.txt` (prior seed, context).
Both d3 and d4 inputs are independently re-checked exact zero-conflict in `census_d4_d3.py`.

`census_d4_d3.py` → `census_d4_d3.json` (exact integer separable 3^d box sums + direct
private-neighbour recheck):

- **d4 M108:** exactly **6 private pairs** / 6 single-neighbour outside vertices, on **6
  distinct centres** (each with multiplicity 1). Pairs `(r,q)`:
  `(0,0,6,0)-(0,0,0,0)`, `(1,2,0,0)-(1,2,6,0)`, `(2,0,4,6)-(3,0,4,6)`,
  `(5,6,3,6)-(4,6,3,6)`, `(6,4,2,0)-(6,4,3,0)`, `(6,4,5,0)-(6,4,4,0)`.
  Outside/inside closed-neighbourhood count histogram is in the JSON.
- **d3 M33:** exactly **4 private pairs** on 4 distinct centres:
  `(0,6,4)-(0,0,4)`, `(1,2,5)-(1,1,5)`, `(5,5,2)-(5,5,1)`, `(6,6,6)-(6,6,0)`.
- Pure product size: `108*33 = 3564` (below the prior d7 record 3686 and target 3904).
- Optional context (`d7_seed_context.py`): the prior d7 M3686 seed projected over the last two
  coordinates has 21 base points in Z7²: 10 large fibres total 3574 sitting on an **independent**
  base of size 10 (=α(C7²)), plus 11 small fibres total 112 = 3686. It is an asymmetric fibre
  code, not a d4×d3 product. In contrast d4 M108 has only 6 private pairs on 6 distinct centres,
  so the d4×d3 split has little Gao-gluing room.

`gadget_analysis.py` → `gadget_profiles.json` (takes ~227 s; all arithmetic exact):

- Gao gadget conditions as in prior Tandon Lemma-1 extraction: selected partial orientations of
  the private pairs; independent complementary transversals `P_H,P_V`; `Z=N(P_H)∩N(P_V)`;
  independent auxiliary `X` with `X∩Z=∅`; profile `(a,t,s,o,h,v)` with `s=|X|`, split
  `X0,XH,XV` by membership in `N(P_H),N(P_V)`.
- Valid partial orientations (independent complementary transversals): d4 **440**
  (`t=1..6` counts `12,56,128,148,80,16`), d3 **48** (`t=1..4` counts `8,20,16,4`).
- For **translation candidates** `X = I + shift` (complete search over all 2401 / 343 shifts
  with exact set/difference pre-check):
  - d4: valid translations exist only for `t=1,2`; best profiles
    `(108,1,108,106,1,1)` and `(108,2,108,101,2,5)` (also `(108,2,108,102,2,4)` etc.);
  - d3: valid translations exist only for `t=1`; profiles `(33,1,33,29,1,3)`,
    `(33,1,33,29,3,1)`, `(33,1,33,30,1,2)`, `(33,1,33,30,2,1)` etc.
- Heterogeneous Gao product formula (Lemma 1 block construction applied to two distinct
  factors): `a12 = (a1-t1)(a2-t2) + t1*s2 + s1*t2`.
  Best over the fully enumerated translation-X family:
  **M = 3566**, e.g. left profile `(108,2,108,101,2,5)`, state `[1,0,0,0,1,0]`,
  shift `[0,0,6,0]`; right profile `(33,1,33,29,1,3)`, state `[0,0,0,1]`, shift `[0,0,6]`.
  Gain over pure product = `t1*t2 = 2`.

### Explicit witness and verification

`build_hetero_gao.py` → `hetero_gao_result.json`,
`qd-p3-w19-hetero-gao-d4xd3-d7-M3566-v1.json` (sha256
`a0e5e96cbf1b34f26701f776c8b6f7fec0903962c7504b86e897fc381e7a9d91`):
all gadget conditions exact-checked, 7 Cartesian blocks (`B1×B2`, `R1×X2^0`,
`PH1×X2^H`, `PV1×X2^V`, `X1^0×R2`, `X1^H×PV2`, `X1^V×PH2`), every block factor independent and
all 21 block pairs separated in at least one factor; all 3566 points materialized, distinct,
and additionally pairwise exact-checked. Pinned verifier v1.1.0:
`ok=true`, `accepted=true`, both `conflict_bigint_bitmask` and `conflict_direct_cyclic` pass,
`beats_certified_baseline=false`, `minimal_integer_M_to_beat_baseline=3904`, root 3.217025304...

### Gao-route ceiling (arbitrary auxiliary X)

The translation search is a lower-bound subfamily. For an upper ceiling over **all** gadget
choices, `s_i <= α(C7^d_i)`, `t1 <= 6`, `t2 <= 4` (number of private pairs). By the Lovász
theta bound `α(C7⁴) <= floor(θ(C7)^4) = floor(121.1521...) = 121`; `α(C7³)=33` is the public /
prior-campaign exact value (witness M33 exists and is verified here; see caveat below).
Maximizing `(108-t1)(33-t2)+t1*s2+s1*t2` over `t1∈[0,6], t2∈[0,4]` gives the **Gao-route
ceiling 3640** (attained bound at t1=6,t2=4). If `α(C7⁴)=108`, the ceiling is **3588**
(=3564+24). Thus **no d4×d3 heterogeneous Gao product can reach the prior seed 3686, let
alone 3904.** (`ceilings.py` → `ceilings.json`.)

Caveat: our own 240 s HiGHS MILP for `α(C7³)` reached incumbent 33 with dual bound 36 (status
time limit, gap 0.091) in `small_factors_check.json`; we use the prior/public exact value 33 as
a cited upper bound. For `α(C7⁴)` only the θ bound 121 is used; no global exact value is claimed.

## (b) Twisted / phase-shifted products

`twist_and_relaxation.py` → `twist_and_relaxation.json`:

- For a d3 code `C`, `C` and a translate `C+δ` are cross-independent iff
  `δ ∉ F(C) = (C-C) + {-1,0,1}^3`. For the full d3 M33 code: `|C-C| = 249`,
  **`|F| = 343` (all of Z7³), allowed shifts = 0**. Hence no two translates of the full
  33-code can sit on adjacent base vertices. A full-fibre phase-shifted/twisted product
  `{(a, c+φ(a)): a∈A, c∈C}` therefore requires the d4 base `A` to be independent:
  `M <= 33·α(C7⁴) <= 33·121 = 3993` from θ; at the concrete `A0=108` its size is at most
  **3564**, and twisting cannot change that.
- Punctured translate pairs `C'`, `C'+δ` cross-independent: any such union is an independent set
  of size `2|C'| <= α(C7³)=33`, so **`|C'| <= 16`** universally. Exact MILP results for sampled δ:
  `δ=(2,0,0)`: **max s=10, optimal status 0**; `δ=(0,2,0)`: **s=10, optimal status 0**;
  `δ=(1,1,1)∈cube`: s=0 (optimal, every point self-conflicts, as expected);
  `δ=(2,2,0),(2,2,2),(3,1,0),(3,3,3)`: MILP hit 30 s time limit with incumbents 1–2 and large
  gaps (not exact; only feasible lower bounds). Explicit solutions and verification of
  independence/cross-independence are stored in the JSON.
- Consequence for a 2-layer translate twisted product over two independent d4 bases of size at
  most 108 each: `M <= 16·(108+108) = 3456 < 3564`; even with the θ bound `α(C7⁴)<=121` it is
  `16·242 = 3872 < 3904`. So this twisted family cannot reach the target.

## (c) Structured MILP / layered subfamilies

`twist_and_relaxation.py` → `projection_pool_relaxations` in `twist_and_relaxation.json`:

1. **Fix the d4 projection to all 108 codewords (`A0`).** Since `A0` is independent in Z7⁴,
   distinct base words never conflict; each fibre is an independent subset of Z7³ of size at
   most `α(C7³)=33`. Exact maximum total **108·33 = 3564**, attained by the pure product
   `A0 × I3`. This holds for arbitrary per-base-word, per-coordinate-layer or per-coset fibre
   choices over `A0`; shifting a d3 code by any function of the d4 coordinate is size-neutral.
2. **Projection pool `A0` ∪ private neighbours (c≤1, 114 vertices, 8 internal edges).**
   Necessary weight relaxation `max Σ s_v` with `s_u+s_v<=33` on base edges, `0<=s_v<=33`:
   **LP and integer optimum = 3564 exact** (HiGHS status 0). So any code whose d4 projection lies
   in this 114-vertex pool has total fibre weight ≤3564 under the necessary edge inequalities.
3. **Larger pools** (necessary-condition relaxation, not sufficient for actual realizable
   fibres): c≤2 pool 404 vertices/1947 edges → LP ceiling 6732; integer MILP time-limited with
   incumbent 6632 (not optimal). c≤3 pool 1088 vertices/17766 edges → LP ceiling 17952.
   These relaxations become too weak to bound the target; only the fixed-A0 and c≤1 results are
   tight exact ceilings. Over the full Z7⁴ the same weight LP allows 33·2401/2=39616.5, so it is
   not useful without realizability constraints.
4. **Lovász theta bounds** (`ceilings.json`): `θ(C7)=3.317667207394096...`,
   `θ(C7)^4=121.1521932...` so `α(C7⁴) <= 121`; `θ(C7)^3=36.517...`.

## Cross-pollination / honest limitations

- The d4×d3 split is much weaker than the d5×d2 split behind the prior d7 M3686 seed: d4 M108
  has only 6 private pairs on 6 distinct centres, so its full heterogeneous Gao gain is at most
  24 and observed translation-X gain is only +2. d2 M10 (computed in `small_factors_check.json`)
  has 5 private pairs on 3 centres (one centre with 3 private neighbours), consistent with the
  prior seed's 21-base/10-large-fibre structure.
- Global optimality of `α(C7⁴)` is not claimed or resolved; `α(C7³)=33` is cited from prior exact
  work (our own MILP only reached incumbent 33 with dual bound 36 in 240 s).
- No baseline-beating witness; no M >= 3904; the best verified object in this directory is the
  prior d7 M3686 reference (`prior_seed_d7_M3686_witness.json`, sha256
  `db03513b55af631b5bc1220dec06cebad57199a3f33ef7b76e39a224b8e0725a`, pinned verifier accepted,
  clearly labelled NOT a new record), while the best **new** construction is d7 M3566
  (`qd-p3-w19-hetero-gao-d4xd3-d7-M3566-v1.json`, sha256
  `a0e5e96cbf1b34f26701f776c8b6f7fec0903962c7504b86e897fc381e7a9d91`).
- Kill-list respected: no d5 M367 / d6 M1120 K5 polishing, no pure/defected circulant or
  skew-circulant Bragg lattices d=6..9, no unreduced CLARABEL lift. No protected paths touched.

## File manifest (this directory)

- Scripts: `z7lib.py`, `census_d4_d3.py`, `gadget_analysis.py`, `build_hetero_gao.py`,
  `twist_and_relaxation.py`, `small_factors_check.py`, `ceilings.py`, `d7_seed_context.py`.
- Inputs (read-only copies): `input_d4_M108.txt`, `input_d3_M33.json`, `input_d7_M3686.txt`.
- Results: `census_d4_d3.json`, `gadget_profiles.json`, `hetero_gao_result.json`,
  `twist_and_relaxation.json`, `small_factors_check.json`, `ceilings.json`,
  `d7_seed_context.json`.
- Witnesses: `qd-p3-w19-hetero-gao-d4xd3-d7-M3566-v1.json` (new, verified),
  `prior_seed_d7_M3686_witness.json` (reference only).
- Verifier receipts: `verifier_M3566_report.json`, `verifier_M3566_stdout.txt`,
  `verifier_M3566_stderr.txt`, `verifier_prior_M3686_report.json`,
  `verifier_prior_M3686_stdout.txt`, `verifier_prior_M3686_stderr.txt`.
- Captured logs: `*_stdout.txt`, `*_stderr.txt`.
