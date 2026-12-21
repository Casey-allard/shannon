# qd-p3-w15 — d=11 lifted products from d4 M108 / d3 M33 / d5 M367 and twisted multi-block gluing

- **Agent:** `qd-p3-w15` (direct worker, Pod 3 `lower_bound`, Part B seat 4/12, campaign 2026-12-21)
- **Seat:** `nonK5`
- **Subtasks:** enumerate all pure products of the available atoms in d=11; find the best pure-product d11 candidate; go beyond pure products with Gao-style gadgets, phase/translation twists, domain-wall translate unions, Polak–Schrijver/circular considerations and d4/d3/d6 private pairs; try to reach the baseline-beating d11 target `M>=440246`.
- **Write scope:** this directory only. No new agents, no git, no installs, no files outside this directory. All Python run with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No `__pycache__` left.
- **Baseline:** `B = 3.2588407547461085 = 32588407547461085/10^16`. A discrete `Z7^d` witness beats B iff `M*10^(16d) > 32588407547461085^d`. True d11 threshold: **440246**.

## Headline result (honest status)

**No baseline-beating witness and no `M>=440246` candidate were found; no corridor movement is claimed.**

| object | d | M | root (30 digits) | beats B? | gap to d11 threshold 440246 |
|---|---:|---:|---|---|---|
| certified baseline | — | — | 3.2588407547461085 | — | — |
| best **pure product** over available atoms | 11 | **411040** | 3.238568585177134388786536532007 | no | −29206 |
| best **materialized beyond-pure** candidate (heterogeneous Gao product d5×d6) | 11 | **411232** | 3.238706079688801099539569597676 | no | −29014 |

- Best pure product: partition **6+5**, `1120 × 367 = 411040` (witness `witness_best_pure_d11_M411040.json`, sha256 `8b33ee95bdc4b5ac833071f140ecf282ed99ff32b3a3351c7352b1d42cc0f0e4`).
- Best beyond-pure: heterogeneous **Gao binary product** of the d5 M367 gadget `(a,t,s,o,h,v)=(367,4,367,349,9,9)` and an optimized d6 M1120 gadget `(1120,80,1088,853,87,148)`:
  `a12 = (367−4)(1120−80) + 4·1088 + 367·80 = 411232 = 411040 + 4·(80−32) = 411040 + 192`.
  Witness `witness_gao_d56_d11_M411232.json`, sha256 `b5d523f5c3729f2a376f54e7da25225db42bcfcb568861f9e0c22b97fefac220`, materialized 411232 distinct points in `Z7^11`; all gadget axioms, all 7 factor independences and all 21 cross-block separations were checked exactly (`gao_d56_product.json`, `04_gao_product.py`).
- Pinned verifier: see section "Pinned verifier status" below (report file `verifier_report_gao_d56_d11_M411232.json` when complete).

## Exact commands

Run from this directory (`.../runs/round1/pod3_lower_bound/agents/qd-p3-w15`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_atoms.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_pure_products.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d5_scan.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_opt_d6.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_gao_product.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_private_pairs.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_twists_unions.py
```

Pinned verifier (run from campaign root):

```bash
cd /Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round1/pod3_lower_bound/agents/qd-p3-w15/witness_gao_d56_d11_M411232.json \
  --json-out runs/round1/pod3_lower_bound/agents/qd-p3-w15/verifier_report_gao_d56_d11_M411232.json
```

(`d5_scan.py` and `gao_opt_d6.py` are the gadget-search stages; `gao_probe.py` is a small exploratory benchmark retained for transparency, it is not needed for any record.)

Captured logs are in `logs/` (`01_atoms.log`, `02_pure_products.log`, `d5_scan.log`, `gao_opt_d6.log`, `04_gao_product.log`, `03_private_pairs.log`, `05_twists_unions.log`, `verify_gao.out/err`).

## 1. Atoms audited (`01_atoms.py`, `atoms.json`)

Every atom was loaded and checked for exact independence with an independent int64 numpy bucketed cyclic-Chebyshev checker (`check_independent_fast`), and hashes recorded.

| d | M | source | independence |
|---:|---:|---|---|
| 1 | 3 | explicit `{0,2,4}` | ok |
| 2 | 10 | prior read-only `lq-p5-w16/witness_d2_M10.json`; **independently proved optimal** by SciPy/HiGHS MILP `status=0, gap=0`, 49 vars, 196 edges (`alpha(C7^2)=10`) | ok |
| 3 | 33 | prior read-only `lq-p5-w16/witness_d3_M33.json` (prior exact MILP optimum 33) | ok |
| 4 | 108 | prior read-only `seeds/d4_M108.txt` | ok |
| 5 | 367 | new campaign `seeds/d5_M367.txt` | ok |
| 6 | 1120 | new campaign `seeds/d6_M1120.json` | ok |
| 7 | 3686 | prior read-only `seeds/d7_M3686.txt` | ok |
| 8 | 12143 | new campaign `seeds/d8_M12143.txt` | ok |
| 9 | 39636 | prior read-only `common/witnesses/pod3-d9-M39636-v1.json` | ok |
| 10 | 134705 | new campaign `seeds/d10_M134705.json` | ok |

Our independent MILP on C7^3 reached incumbent 33 at the 180 s time limit (`status=1`, gap 0.1212); we only use the known d3 atom M=33, not a new optimality claim for C7^3 (the prior campaign's witness records the exact MILP optimum). No `sympy`/OR-Tools used.

## 2. Pure-product optimum in d=11 (`02_pure_products.py`, `pure_products.json`)

All 55 integer partitions of 11 into available atom dimensions were evaluated with exact Python integers. Top 10:

| partition | M | root | beats B? | to threshold |
|---|---:|---|---|---|
| **[6,5]** | **411040** | 3.238568585177 | no | −29206 |
| [10,1] | 404115 | 3.233570023362 | no | −36131 |
| [5,5,1] | 404067 | 3.233535105367 | no | −36179 |
| [8,3] | 400719 | 3.231090221722 | no | −39527 |
| [5,3,3] | 399663 | 3.230315222684 | no | −40583 |
| [7,4] | 398088 | 3.229155863428 | no | −42158 |
| [5,4,2] | 396360 | 3.227879073663 | no | −43886 |
| [9,2] | 396360 | 3.227879073663 | no | −43886 |
| [4,4,3] | 384912 | 3.219290232338 | no | −55334 |
| [6,3,2] | 369600 | 3.207431951033 | no | −70646 |

**Exact pure-product optimum over available atoms: `M=411040` at partition 6+5 = 1120×367.** All 55 products are below B with negative exact integer gaps (`pure_products.json` records every partition and its exact `M*10^(16*11) − 32588407547461085^11`). The best pure witness is materialized in `witness_best_pure_d11_M411040.json` (points sorted, compact JSON, 411040 distinct points).

## 3. Beyond pure products

### 3.1 Gao gadgets and heterogeneous Gao gluing (`d5_scan.py`, `gao_opt_d6.py`, `04_gao_product.py`)

A Gao gadget on an independent code `I` consists of selected endpoint-disjoint private pairs `(r_i,q_i)` with `N(q_i)∩I={r_i}`, independent complementary transversals `P^H,P^V`, and an independent auxiliary set `X` with `X∩N(P^H)∩N(P^V)=∅`; profile `(a,t,s,o,h,v)` with `s=|X|`, `o=|X\\(N(P^H)∪N(P^V))|`, `h=|X∩N(P^H)|`, `v=|X∩N(P^V)|`. The Gao binary product has

```
a12 = (a1−t1)(a2−t2) + t1 s2 + s1 t2  <= a1 a2 + t1 t2
```

since `s_i<=a_i`. We verified the exact block construction with 7 blocks `B1xB2, R1xX2^0, PH1xX2^H, PV1xX2^V, X1^0xR2, X1^HxPV2, X1^VxPH2` and all 21 cross-block separations.

- **d5 left gadget:** the d5 seed has exactly 7 private pairs (7 distinct centres). All `3^7=2187` partial selections/orientations were scanned (`d5_scan.py`, 14.84 s): 1322 give independent complementary transversals; best at t=4: profile **(367,4,367,349,9,9)** (state `[1,0,0,1,1,0,1]`, shift `(0,0,0,6,0)`, Z size 470, overlap 0) — independently reproduces prior `lq-p3-w07`'s gadget. At t=5 best s=365, t=6 best s=363, t=7 best s=361.
- **d6 right gadget:** d6 M1120 has **238 private neighbours on 234 distinct centres**; the private-neighbour Q-conflict graph has 106 edges (4 same-centre conflicts), and its max valid endpoint-disjoint transversal size is exactly 234 (all distinct centres; HiGHS MILP with corrected bipartite constraints, `status=0`). Our optimized gadget search (`gao_opt_d6.py`, deterministic RNG 20261221, 9618 evaluations, ~423 s) used exact integer-rounded FFT cyclic correlations on `Z7^6` and component-flip orientation hill-climbing. Best record: `t=80`, selected 80 pairs on distinct centres, `Z` size 34499, min overlap **32** at shift `(6,0,0,0,0,0)`, `s=1120−32=1088`, profile **(1120,80,1088,853,87,148)**, score `t−overlap=48`, gain `4·48=192`.
- **Materialized heterogeneous Gao product:** `a12=363·1040 + 4·1088 + 367·80 = 411232`. All factor sets were checked independent; all 21 cross-block pairs were verified separated in the d5 or d6 coordinate block (`gao_d56_product.json`), and all 411232 concatenated points are distinct and were materialized sorted to `witness_gao_d56_d11_M411232.json`.

**Gao upper bounds over all d11 splits with both atoms ≤8** (`03_private_pairs.py`, `private_pairs.json`). Here `t_bound` is the exact max valid transversal size where HiGHS proved optimal, otherwise the safe bound `distinct_centres`:

| d | private pairs | distinct centres | Q-graph edges | Q-graph bipartite | t_bound used |
|---:|---:|---:|---:|---|---:|
| 1 | 2 | 2 | 1 | yes | 2 |
| 2 | 5 | 3 | 7 | no | 3 |
| 3 | 4 | 4 | 2 | yes | 4 |
| 4 | 6 | 6 | 2 | yes | 6 |
| 5 | 7 | 7 | 2 | yes | 7 (MILP optimal) |
| 6 | 238 | 234 | 106 | no (4 same-centre edges) | 234 (MILP optimal) |
| 7 | 1261 | 1257 | 2929 | no | 1257 (MILP optimal) |
| 8 | 2194 | 1866 | 7657 | no | **1866 safe bound** (MILP 60 s timed out with incumbent 1324, not used as a proof) |

Using `a12 <= pure + t_a t_b` (an upper bound that ignores overlap losses and is not attained):

| split | pure M | t_a·t_b | M upper bound | beats 411232? | reaches 440246? |
|---|---:|---:|---:|---|---|
| 3+8 | 400719 | 4·1866 = 7464 | 408183 | no | no |
| 4+7 | 398088 | 6·1257 = 7542 | 405630 | no | no |
| 5+6 | 411040 | 7·234 = 1638 | 412678 | (bound only) | **no** |

Thus **no Gao binary product using d3×d8, d4×d7 or d5×d6 can reach the baseline threshold 440246**; even the loose `t_a t_b` upper bound for the strongest split 5+6 is 412678, 27568 below threshold. Splits 1+10 and 2+9 involve the d10 atom; the known d10 gadget has profile `(134705,2792,134689,122125,6282,6282)` and pairing with d1 M3 gives at most `3·134705 + 2·2792 = 409699` (with s1=a1=3 ideal), below 411040; we did not compute a raw private-pair census for d9/d10 (memory boundary 7^10 cells).

**d4 M108 private pairs used explicitly:** only 6 private pairs (6 centres, Q-graph 2 edges), so `t4<=6`; even paired against d7's 1257 centres, the total Gao gain is at most 7542 (`4+7` row above), so d4 cannot build an improved d11 product.

### 3.2 Phase twists / conditional translation twists (`05_twists_unions.py`, `twists_unions.json`)

For independent `A⊂Z7^5` (`|A|=367`) and `B⊂Z7^6` (`|B|=1120`), and **any** phase map `φ:A→Z7^6` (including nonlinear / piecewise / domain-wall choices), the twisted set

```
T_φ = { (a, b + φ(a)) : a∈A, b∈B }
```

is independent of exact size `|A||B|=411040`: within one fiber, translation is an isometry of `C7^6`, and between distinct fibers `a≠a'` the first-coordinate projections already differ by ≥2 in some coordinate (verified min over distinct pairs of max-coordinate cyclic distance = 2). So translation twists can never change the size.

More generally, if the projection onto the d5 block lies in an independent set of size ≤367 and every fiber is an independent subset of `Z7^6`, then total size `≤367·α(C7^6)`; hitting 440246 from 367 fibers would require a fiber average of `ceil(440246/367)=1200`, i.e. `α(C7^6)>=1200` (`1199·367=440033 < 440246 < 440400=1200·367`). Current explicit d6 record is 1120 (78 short of 1198 baseline threshold; 80 short of 1200). Non-injective fiber maps only shrink fibers, so no phase twist yields a gain over the product.

### 3.3 Two-translate unions / domain-wall stitching (`05_twists_unions.py`)

For `S=A×B` and a translation `t=(t5,t6)`, the bipartite conflict graph between `S` and `S+t` is the tensor product of the bipartite conflict graphs `G_A(t5)` (between A and A+t5) and `G_B(t6)`. If both have perfect matchings, the tensor product has a perfect matching (map `(a,b)↦(M_A(a),M_B(b))`), so by König `α(S∪(S+t)) = 2|S|−|S| = |S|`.

- We exhaustively checked **all 16807 translations** of the d5 M367 seed with exact Hopcroft–Karp matching: **0 shifts had deficiency** (max matching always 367; 250.2 s).
- For d6 M1120 all 117649 translations were already verified deficiency 0 in the prior read-only Round-2 campaign (`lq-p3-w10`, exact bipartite matching); we rely on that prior exact result.

Therefore every two-translate union (a simple domain-wall stitching of two copies of the best pure product) has α equal to |S|=411040, no gain. Longer/multi-shift unions were not exhaustively solved (a 7^11-scale problem), so this is a negative result for two-translate domain-wall stitching only.

### 3.4 Polak–Schrijver / circular-graph gluing

Prior read-only campaign `lq-p3-w15` reproduced Polak–Schrijver Proposition 2.1 exactly: 382 independent points in circular graph `C_{108,382}^5` (min distance 108 over 72,771 pairs), but `382/108=191/54>7/2`, so it does not map to C7^5 (explicit confusable pair t=7,15; floor map not well-defined). For any circular graph with `n/k<=7/2`, the exact coordinatewise map `φ(i)=floor(2i/k)` maps independent sets injectively into independent sets of `C7^D` for every D (`alpha(C_{k,n}^D)<=alpha(C7^D)`), with equality at `n/k=7/2`; the PS Section-3 adaptation reproduces the d5 M367 code (not 368). Hence the PS circular-code route cannot produce a d11 code exceeding the present C7 atoms without first finding a new C7 code, and its one excess-ratio example is provably non-liftable. No new PS-based d11 witness was found.

## 4. Structural reason no d11 target was reached

- The strongest available atom is d10 M134705 (`root 3.257904...`, itself obtained from the d5 Gao product) and d5 M367 (`root 3.257866...`); the d6 atom M1120 has root `3.222575`, and d4/d3 atoms are weaker (`3.2237`, `3.2075`). Pure products are weighted geometric means and therefore `<=max atom root < B`: best d11 pure product is 6+5 = 411040, root **3.238568585177**.
- Any product built from these atoms is `411040` at best; reaching the threshold 440246 requires **+7.105%** over the best pure product. Gao binary gluing gains at most `t1 t2`: exact private-pair counts bound all d≤8 splits below 412678 (and d4/d3 splits below 406000), while the actual optimized 5+6 Gao product gains only +192 (411232).
- Twists/translations of the d6 block over an independent d5 base preserve size exactly (411040); two-translate union stitching is size-neutral; PS circular codes with ratio>7/2 fail to lift and ratio<=7/2 preserves alpha. A genuine improvement would need a stronger atom (e.g. d5≥368 or d6≥1200; `1199·367=440033<440246<440400=1200·367`) or a fundamentally non-product/non-Gao construction; none was materialized.

## 5. Pinned verifier status

`verifier_report_gao_d56_d11_M411232.json` is written by the pinned shared verifier command above. Status when last updated is recorded here and in `submission.json`. (Method A for d>10 is the big-int coordinate-value bitset over 411232 point indices; under 290+ machine load the run is CPU-starved; the process is left running in the background and its result is the authoritative status.)

Round-1 wrap-up update: the pinned verifier was still running (pid 57868, >4 CPU-minutes consumed under load average ~300 from 144 agents); `verifier_report_gao_d56_d11_M411232.json` was not yet written and `logs/verify_gao.status` is still absent. Verification is therefore **pending, not claimed accepted**; see `submission.json["verification"]`. If the report lands later with `ok=true`, the witness is pinned-verifier accepted. Exact structural checks in `gao_d56_product.json` all passed.

## 6. Artifacts

- Scripts: `common.py`, `01_atoms.py`, `02_pure_products.py`, `d5_scan.py`, `gao_probe.py`, `gao_opt_d6.py`, `04_gao_product.py`, `03_private_pairs.py`, `05_twists_unions.py`
- Data: `atoms.json`, `atoms_points.json`, `pure_products.json`, `d5_orientations.json`, `gao_d6_search.json`, `gao_d56_product.json`, `gao_d56_gadgets.json`, `private_pairs.json`, `twists_unions.json`
- Witnesses: `witness_best_pure_d11_M411040.json` (sha256 `8b33ee95...`), `witness_gao_d56_d11_M411232.json` (sha256 `b5d523f5...`)
- Logs: `logs/*.log`, `logs/*.err`, `logs/verify_gao.*`
- `submission.json`, `README.md`
