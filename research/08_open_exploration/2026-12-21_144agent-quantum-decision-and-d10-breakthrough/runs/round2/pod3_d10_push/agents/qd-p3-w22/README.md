# qd-p3-w22 — Round 2 (d=10): outer-code design with d4-gadget / canonical-PS inner families

Pod 3 `pod3_d10_push`, agent `qd-p3-w22`, seat non-K5/d10 outer-code design.
Write scope: this round-2 agent directory only. Pinned env:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No new agents, no git, no installs, no protected-path writes.

## Result (honest negative: no new d10 witness, no M>134753, no baseline beat)

Best verified d10 object remains the existing canonical PS Gao product
**M=134753** (root 3.25802073729324536 < baseline 3.2588407547461085;
threshold d10 >=135093; +340 short). No improved witness was produced or
materialized in this round. The canonical Gao product is feasible in the 5+5
atom-pack family below, so that family's exact optimum lies in
**[134753, 136919]** (MILP dual bound at 1200 s wall timeout; LP bound
252562 is looser).

## Families tried and exact/recorded ceilings

### 1) Two-layer 5+5 with inner packs from the canonical PS/Gao pools

`outer_milp_5plus5.py` -> `outer_milp_5plus5_results.json` (+stdout).

- Outer support `S_all` = union of the 9 canonical pool components
  `B5(359), R5_centers(8), PH5(8), PV5(8), X05(322), XH5(26), XV5(19),
  X5(367), canonical_PS_I5(367)` in `Z7^5`: **710** distinct outer points
  (the exact outer support of the canonical Gao product).
- Signature atoms of the pool: **9 atoms** of sizes
  `[19, 26, 290, 3, 5, 5, 3, 327, 32]` (all internally independent).
  Exact atom-level cross-confusability gives 10 internal conflicting atom
  pairs and 29 ordered cross-conflicting atom pairs; `S_all` has **2014**
  confusable outer point pairs.
- Inner pack at each outer point = any internally independent union of the
  9 atoms (mixed inner packs, not restricted to translates of a single I5).
  Exact MILP formulation: binary `y[p,i]` (710*9 = **6390** vars;
  **65506** constraints, 131012 nnz) with internal atom-conflict rows per
  outer point and cross rows on every outer-confusable pair.
- **Recorded bounds:** known feasible canonical Gao **134753**; HiGHS MILP
  at 1200 s wall (`time_limit=1200`, machine load ~368) returned status 1
  (time limit), weak incumbent 22464, solver-reported dual bound
  **136919** (so 134753 <= optimum <= 136919). LP relaxation:
  **252562** (status 0, 2.27 s; loose, not a tight ceiling).
  **No improvement; exact optimum unresolved.**

### 2) Partition 4+4+2: outer `Z7^2` x inner `Z7^4 x Z7^4` with d4-gadget atom-product packs

`outer_milp_4plus4plus2.py` -> `outer_milp_4plus4plus2_results.json` (+stdout).

- d4 gadget (round-1 seed `d4_M108_seed.txt`, state `[0,1,0,0,0,1]`,
  translate `[0,0,1,0]`, profile `(108,2,108,102,2,4)`): pool union
  `B,R,PH,PV,X0,XH,XV,X,I` = **218** points; **6 signature atoms** sizes
  `[4,2,102,2,2,106]`.
- Inner `Z7^8` atoms = Cartesian products `atom_i x atom_j`: 36 product
  atoms, weights `|atom_i||atom_j|` (max 11236); conflict between product
  atoms iff conflict in both d4 factors (strict, including shared points).
- Outer `Z7^2`: 49 points, 196 confusable pairs. MILP vars **1764**,
  constraints **70560** (144 internal conflict pairs, 324 ordered cross
  conflict pairs).
- **Recorded bounds:** explicit feasible pure-product assignment
  `d2 M10 code x I4 x I4 = 10*11664 = 116640`; HiGHS MILP at 300 s wall
  returned status 1 (time limit), weak incumbent 31212, solver-reported
  dual bound **145200**. LP relaxation **1164338** (status 0, 2.07 s; very
  loose). **No improvement; exact optimum unresolved** (known best
  134753 far above the explicit feasible value).

### 3) Partition 4+6: outer `Z7^4` x inner `Z7^6` — EXACT ceiling for the restricted family

`outer_milp_4plus6.py` -> `outer_milp_4plus6_results.json` (+stdout).

- Outer support `S4` = same 218-point d4-gadget pool union in `Z7^4`;
  298 confusable outer pairs. Inner `Z7^6` packs = (union of the 6 d4
  signature atoms) x D2, where D2 is the exact d=2 **M=10** code in `Z7^2`
  (from round 1). This is a mixed-inner-pack family built from the d4
  M108 gadget pool; objective weights `|atom_i|*10`.
- MILP vars **1308**, constraints **6672** (6 internal conflict pairs, 18
  ordered cross pairs). LP relaxation 237620 (0.23 s).
- **Exact result:** HiGHS status 0 **Optimal**, optimum = dual bound =
  **116680** (= 10 * 11668, i.e. the d4-gadget-atom d8 optimum 11668 times
  the exact d2 M10 factor). This is an exact ceiling for this restricted
  4+6 family, far below 134753.
- Reference (not d4-derived): fixed inner pack = d6 M1120 seed on an
  independent outer d4 M108 code gives 108*1120 = 120960, still below
  134753.

### Other calibration

- `d2` exact M=10 (round 1: `small_dim_mis.py`, HiGHS MILP status 0,
  49 vertices/196 edges) used as the `Z7^2` factor.
- `d4` seed M=108 profile and components imported read-only from round 1;
  no round-1 file modified.
- `outer_lp_bounds.py` -> `outer_lp_bounds_results.json` solves the exact
  LP relaxations of families 1 and 2 (6390/1764 vars; 2.3/2.1 s).
- `canonical_pool_structure.json` stores the 710 outer points, 9 atoms, 83
  independent atom unions (max size 367), and 2014 outer edges derived
  from the canonical w09 `base_data.json` (read-only).

## Commands (pinned, from this directory)

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_milp_5plus5.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_milp_4plus4plus2.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_milp_4plus6.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error outer_lp_bounds.py
```

`outer_milp_5plus5.py` ran ~1201 s wall (time limit; machine load ~368 from
24 concurrent pod agents); `outer_milp_4plus4plus2.py` ran 304.5 s wall
(300 s time limit); `outer_milp_4plus6.py` proved optimal in 57.8 s wall;
LP bounds ran 2.3 s / 2.1 s / 0.23 s.

## No new witness / verification

No M>134753 witness was found, so no new witness JSON was materialized and
no pinned verifier call was needed for a new claim. Existing round-1
canonical/best records are unchanged. Files:
`README.md`, `submission.json`, `z7lib.py`, `d6_M1120_seed.json`,
`canonical_pool_structure.json`, `outer_milp_5plus5.py` + stdout + results,
`outer_milp_4plus4plus2.py` + stdout + results,
`outer_milp_4plus6.py` + stdout + results,
`outer_lp_bounds.py` + stdout + results.

Status: complete negative exploration with exact 4+6 ceiling 116680,
bounded 5+5 family [134753,136919] (MILP dual; LP 252562), bounded 4+4+2
family (explicit feasible 116640; MILP dual 145200; LP 1164338). No
baseline beat; no M>134753.
