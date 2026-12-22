# c7-v-w2 — Phase 31 submission: coset-simplex at n9 best-R2 plane; vertices/all342 pairwise/dense partial positive; corrected Rφ=.516431574789; no SLSQP/full optimum; mgf variance conditional only

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-163; tree-6be26c8968d658d3). **Target:** `runs/phase31/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** THIS K vertex Rφ=.516431574789, not global n9 min .429682791149 (different shear). Correct quotient evaluator averages conditional tries over X syndrome s~q; single trie invalid general q. My receipt800 all343 vertices R2 .006290758767103943,Rφ .5164315747890069,RJ−.02082257009973376,Rfull .0031757848687932,H−L .882103906111; uniform q R2 6.332394697064742,Rφ6.65939601972872,Hq ln343,H−L6.7198343532773. w2 all342 pairwise19494 evals no R2/Rφ≤0; per-g minima vertices .0062907587671/.516431574789; maxR2 1.001204752295 g(3,5,6)t.5; maxRφ1.361423107694 g(1,0,0)t.5. w4 partial dense8 Dirichlet+5 perturbations all above vertex; SLSQP uncompleted; full-simplex optimum unproven. w1 carried mgf variance threshold conditional only Vstar1.078909685; actual S62 .801378<, mean-only Vmax1.259396675 too weak; variance bound unproved; root not cite; no cumulant theorem. R_J/Rfull positivity dead P6/n9; only R2/Rφ live; no R2/Rφ≤0; no uniform proof; no H−L/TRMI counterexample; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P31-QUOTIENT-EVALUATOR-VERTICES-UNIFORM-CORRECTION | correct X-syndrome averaged quotient; all343 vertices baseline .006290758767/.516431574789; uniform q6.332394697/6.659396020; Rφ conflation corrected | **VALID** |
| P31-W2-ALL342-PAIRWISE-MIXTURES | all342 mixtures19494 evals positive,min at vertices,maxR2 1.001204752 g(3,5,6)t.5,maxRφ1.361423107 g(1,0,0)t.5; receipt800 matches | **VALID_FRAGMENT** |
| P31-W4-PARTIAL-FULL-SIMPLEX-NO-SLSQP | partial24 rows: vertices/uniform/8 Dirichlet alphas .1,.3,1,3/5 perturbations all above vertex; SLSQP uncompleted; root alpha typo .03; true baseline vs interpolation | **VALID_FRAGMENT** |
| P31-MGF-VARIANCE-THRESHOLD-SIDE-CONDITIONAL | mgf LP Vstar1.078909685,target .906056780339; actual S62 V .801378 maxmgf .900065986; mean-only Vmax1.259396675 maxmgf .909953>target; variance bound unproved, not root, no Θ | **CONDITIONAL** |
| P31-NO-R2-RPHI-NEGATIVE-OR-PROOF-CONDITIONAL | no R2/Rφ≤0 in vertices/all342 pairwise/dense samples; full simplex optimum unproven; no uniform proof; no H−L counterexample; conditional | **CONDITIONAL/OPEN** |
| P31-ROOT-DOCS-AUDIT | root honest corrected Rφ/all342/partial SLSQP; fix alpha typo .03, w1 README H−L typo, w4 phi interpolation offset; receipt800/810 verify | **VALID_FRAGMENT** |
| P31-PRIOR-NO-SOLUTION-THETA | phase30/29/28/27/26 etc prior; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt800: all343 vertices R2 minmax .006290758767103943,Rφ .5164315747890069,RJ−.02082257009973376,Rfull .0031757848687932; uniform q R2 6.332394697064742,Rφ6.65939601972872,RJ6.332394697064143,Rfull6.332394697064362,Hq5.83773044716594,H−L6.719834353277298; mixtures (1,0,0)t=.5 R2 .9549758167996796,Rφ1.3614231076942103,RJ .8470563390107366,Rfull .7508917917338076; (3,5,6)t=.5 R2 1.0012047522949747,Rφ1.278393968766169,RJ .9019492937774332,Rfull .614580902820395; (0,0,1)t=.9 R2 .2555563891174568,Rφ .795815168194062; (1,0,2)t=.1 R2 .28282011024694564,Rφ .7705018132613295. w2/w5 agree.
- Receipt810: mu .5047094267657737,target .9060567803390098,s=.6; Vstar1.0789096850708657 at maxmgf .9060567803390098; Vactual .801378198220596 maxmgf .9000659855209413; Vmax mean-only1.2593966748310863 maxmgf .9099527725929181; LP monotone in V; conditional only.
- w2 all342 anyR2/Rφ≤0 false; per-g minima vertices .006290758767/.516431574789; maxR2 1.001204752295 g(3,5,6)t.5,maxRφ1.361423107694 g(1,0,0)t.5. w4 rows24 alphas .1,.3,1,3 twice; perturbations eps .02..5 positive above vertex; negative lists empty; SLSQP not completed. Root honest main; residual alpha typo .03 vs actual .1,.3,1,3; w1 README uniform H−L typo6.719501483 vs actual6.719834353277; w4 Rφ interpolation .5164315747804/uniform6.659396019626 ~1e−10 low vs true. No R2/Rφ≤0; only R2/Rφ live; no uniform proof; no H−L/TRMI counterexample; no Θ; prior phases/alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/800/810/820+carried, outputs/800,810 receipts,poll log,pod_e snapshot. All runs pinned.
