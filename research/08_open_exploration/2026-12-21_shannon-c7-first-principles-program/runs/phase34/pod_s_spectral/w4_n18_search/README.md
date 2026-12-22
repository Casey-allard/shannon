# Phase 34 / W4 — n=18 hitting-plane search for low R2/R_phi

**Worker:** `c7-pod-s/c7-s-w4` (task-171, tree-6be26c8968d658d3)
**Write scope:** `runs/phase34/pod_s_spectral/w4_n18_search/` only.

## 0. Bottom line

- Implemented n18 **MITM D-trie** evaluator (split9+9, syndromes in F7^6,
  D18 implicit3^18=387M); validated:
  - n9 direct sum n9bestR2⊕n9bestR2: A=1521, **R2=.012581517534**,
    Rphi=1.032863149578, RJ=−.041645140200, Rfull=.006351569738 (matches
    additive Phase34 baseline);
  - n15best⊕line baseline: A=1287, **R2=.109497402081** (matches assignment
    .109497402), Rphi=.996344287938, RJ=.048859725646, Rfull=.132598107036.
- Searched **3,324** n18 hitting planes (triangular hitting-preserving shears
  A/B/C, local parameter mutations, coordinate permutation hillclimb):
  **no n18 R2 below n9 `.006290758767`, no R2≤0, no Rphi≤0.**
  Best n18 R2 remains direct sum `.012581517534` (twice n9 best).
  Best n18 R_phi found `.912006041902` (permutation hillclimb from a shear),
  still above n9 min `.429682791`; n18 direct Rphi minimum among baselines
  `.946114365938` (n9R2⊕n9Rphi) / `1.03286` for R2 pair.
- All final best candidates verified hitting all117,648 nonzero k∈F7^6.
  No finite-only Θ(C7) claim.

## 1. Evaluator and validation

`scripts/01_n18_eval.py`: D9 arrays (3^9=19,683 each half), weights u1^{a};
enumerate matched syndromes for K 6×18; build D=K⊥∩D18; compute Z, C_full,
E,target,Rfull; sequential prefix recursion for RJ/R2/Rphi. Direct-sum
additivity matches known n9/n12/n15. Runtime ~0.02–0.03s/eval (D~1500–1600).

## 2. Search

`scripts/02_search18.py` (3324 evaluations, ~265s wall):
- Baselines: direct n9R2⊕n9R2 A1521 R2 .012581517534 Rphi1.032863149578;
  n15best(n6best⊕n9R2)⊕line A1287 R2 .109497402081 Rphi .996344287938;
  K6best^3 A1331 R2 .065866296676 Rphi .982266150585; n9R2⊕n9Phi A1599
  R2 .267742246419 Rphi .946114365938.
- Family A: triangular shear `[K9a rows | φ]` ⊕ `[0 | K9b]`, φ∈F7^{3×9},
  pairs R2/R2,R2/Phi,Phi/R2,Phi/Phi; 80 random shears/pair. Hitting preserved
  because first block projection stays K9a.
- Family B: K15⊕line, rows `[K15 rows | φ(5×3)]` + last line `(1,2,3)`;
  bases K6best/K6star/K6lead with K9R2/K9Phi; 80 random φ each.
- Family C: three n6 blocks with upper-triangular shears (block A→B,C 2×12,
  B→C 2×6); bases K6best/star combos; 60 random/pair.
- Local optimization: 500 single-parameter mutations for each family's best
  R2 candidate; coordinate-permutation hillclimb 500 R2 +500 Rphi from best.
- Best R2 stayed baseline direct sum `.012581517534`; best Rphi improved to
  `.912006041902` (K in JSON `best_R_phi`, meta perm_hill_Rphi).
- `lower_than_n9_count=0`, `negative_R2_count=0`. Hitting check for both best
  candidates: all117,648 nonzero k hit {3,4} =true.

## 3. Best witnesses

- **Best R2:** direct sum K9bestR2 twice, block diag 6×18:
  rows1-3 `[4,5,0,2,5,1,1,0,0 | 0...0]` etc; full matrix in
  `outputs/02_search18.json` (`best_R2.K`), A=1521, R2 `.012581517534`.
- **Best R_phi:** full 6×18 matrix in `best_R_phi.K` (meta perm_hill_Rphi),
  A=1681, R2 `.394621661131`, Rphi `.912006041902`, RJ `.275017503860`,
  Rfull `−.094288885041` (negative Rfull allowed; R2/Rphi positive).
- Baseline n15best⊕line generator in JSON.

## 4. Assessment / obstruction

n18 direct sum doubles n9 R2 (additive) to .01258; random triangular shears
did not lower R2 below direct sum; Rphi also remained positive/much above n9
minimum. No n18 negative R2/Rphi; global n18 hitting-plane space not
exhausted (only triangular/shear families and local mutations), general
greedy 6×18 covers not sampled. Need non-triangular/shear (or higher-order
coupled) constructions to drop below n9; no evidence yet. No finite-only Θ(C7)
claim.

## 5. Files

- [scripts/01_n18_eval.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase34/pod_s_spectral/w4_n18_search/scripts/01_n18_eval.py>)
- [scripts/02_search18.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase34/pod_s_spectral/w4_n18_search/scripts/02_search18.py>)
- [outputs/02_search18.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase34/pod_s_spectral/w4_n18_search/outputs/02_search18.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase34/pod_s_spectral/w4_n18_search/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
