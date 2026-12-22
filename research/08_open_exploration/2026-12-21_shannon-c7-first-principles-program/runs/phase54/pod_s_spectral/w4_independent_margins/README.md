# Phase 54 / W4 — independent φ7, candidate scalar lower bounds, margins

**Worker:** `c7-pod-s/c7-s-w4` (task-231, tree-6be26c8968d658d3)
**Write scope:** `runs/phase54/pod_s_spectral/w4_independent_margins/` only.

## 0. Bottom line

- Implemented independent φ7(C) (support m=2..7, KKT/two-valued collision
  formula) and dense-grid validity tests [1/3,1] and [1/7,1]. Verified table:
  φ(1/7)=ln7=1.945910149, φ(1/3)=ln3=1.098612289,
  φ(0.5)=ln2=.693147181, φ(0.530629)=.662197545,
  φ(0.576242)=.614838707, φ(1)=0. Derivatives: φ' at1/3≈−10.7339
  (right), at.5≈−7.5612, at.530629≈−1.0212, at.576242≈−1.0561,
  at1−≈−3.8772; visible kinks at C=1/m.
- Candidate bounds tested pointwise on [1/3,1] (2001 grid):
  - **b=−ln C valid** (min φ−b≈0), margin equals R2: worst `−.025739337`
    at negative-R2 n12 D171 negperm; n9 C0 margin `.006290758767`;
    fails worst-known positivity because R2 negative counterexamples.
  - **b=1−C valid**, worst margin `−.570052514` (n18 n9base²).
  - **b=C² INVALID** (exceeds φ; min φ−C²=−1 at C=1).
  - **b=ln C valid**, worst margin `−8.50978` (n21 additive).
  - **b=φ valid**, margin equals Rphi; **positive for all 11 known crystal
    laws**, worst `.429682791149` at n9_C1; n9 C0 `.516431574789`;
    negative-R2 n12 D171 `.613493723`, D149 `.658238108`.
  - tangents/chords to φ at nodes 1/7,1/3,.4,.5,.6,.7,.8,.9,1: **none is
    pointwise valid except at node1/3 (min0), whose margin is
    −94.34**; tangents at interior/boundary overshoot φ (negative min
    φ−b) so invalid as lower bounds. Concave/linear minorant from tangents
    not valid.
- **No pointwise scalar bound b≤φ can have margin exceeding M_φ=Rphi on
  any crystal** because φ is pointwise maximal in this class. Thus φ is the
  best all-known positive scalar envelope; worst Mφ `.429683` (n9C1).
  Proof route via scalar C only caps out at φ; improving requires
  further structure beyond C (support/type/prefix/graph) or a uniform
  lower bound on Rphi ≥c n; none proved here. No finite-only Θ(C7) claim.

## 1. Known laws and margins

All margins computed from **actual atom distributions** of C_i per level
(nodes mass*(b(C))) minus target, not b(E C):

| crystal/law | n | R2 | Rphi | M_{-lnC} | Mφ |
|---|---:|---:|---:|---:|---:|
| n9_C0 baseline | 9 | .006290758767 | .516431574789 | .006290759 | .516431575 |
| n9_C1 Rphibest | 9 | .261451487651 | .429682791149 | .261451488 | **.429682791** |
| n12_D141 identity | 12 | .348599872351 | .573899143626 | .348599872 | .573899144 |
| n12_D141 perm record | 12 | .341589235681 | .569253308209 | .341589236 | .569253308 |
| n12_D171 negperm | 12 | **−.025739337032** | .613493723356 | **−.025739337** | .613493723 |
| n12_D149 edit | 12 | **−.012314902275** | .658238108061 | **−.012314902** | .658238108 |
| n12_D171 baseline | 12 | .013283064285 | .638258822395 | .013283064 | .638258822 |
| n15 n6bestR2+n9 | 15 | .028246190993 | .843853624984 | .028246191 | .843853625 |
| n18 n9base² | 18 | .012581517534 | 1.032863149578 | .012581518 | 1.032863150 |
| n18 n9phi² | 18 | .522902975303 | .859365582298 | .522902975 | .859365582 |
| n21 D141+n9phi additive | 21 | .603040723333 | .998936099358 | .603040723 | .998936099 |

Rphi column equals Mφ to floating precision (validates evaluator); R2 column
equals M_{-lnC}. Negative-R2 n12 makes −lnC margin negative while φ margin
positive.

Candidate margins summary:
| b(C) | pointwise valid [1/3,1] | min(φ−b) grid | worst margin | worst crystal |
|---|---|---:|---:|---|
| −ln C | yes | ~0 | **−.025739337** | n12 D171 negperm |
| 1−C | yes | 0 | −.570052514 | n18 n9base² |
| C² | **no** | −1 | (unusable) | — |
| ln C | yes | 0 | −8.50978 | n21 additive |
| φ(C) | yes (equality) | 0 | **+.429682791** | n9_C1 |
Tangents: only node1/3 survives pointwise (min0), worst margin −94.34;
others have min(φ−b)<0 (invalid); see JSON.

## 2. Assessment / proof-route limits

1. φ(C) is the pointwise supremum of scalar lower bounds depending only on
   C∈[1/3,1]. Any b≤φ has M_b(crystal)≤Mφ(crystal)=Rphi; hence scalar
   bounds cannot beat worst Rphi `.429683` nor give asymptotic c n without
   an independent lower bound on Rphi.
2. −lnC is sharper for R2 at positive crystals but fails on negative-R2
   counterexamples (margins negative), so it cannot serve as all-known
   positive scalar bound. 1−C and lnC are far weaker.
3. Tangent/chord minorants to φ are not globally below φ except at kink
   boundary and have terrible margins; concave minorant via inf tangents is
   not useful.
4. To improve worst-case margin/proof beyond φ need use support-class/
   prefix-type structure (barG/type-conditioned, support≤3) or derive a
   uniform Rphi lower bound; this scalar envelope alone cannot close all-n.

## 3. Files / timings

- φ/margins script runs <1s; all laws evaluated exactly from D-atoms.
- [scripts/01_phi_margins.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase54/pod_s_spectral/w4_independent_margins/scripts/01_phi_margins.py>)
- [outputs/01_phi_margins.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase54/pod_s_spectral/w4_independent_margins/outputs/01_phi_margins.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase54/pod_s_spectral/w4_independent_margins/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase54/pod_s_spectral/w4_independent_margins/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
