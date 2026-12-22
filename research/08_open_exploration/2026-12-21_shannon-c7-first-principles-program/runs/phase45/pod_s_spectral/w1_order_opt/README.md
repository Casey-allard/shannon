# Phase 45 / Pod S / worker `c7-s-w1` — permutation/sign order optimization of Phase44 n12 witness

**Write scope:** only `runs/phase45/pod_s_spectral/w1_order_opt/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

On the Phase44 n12 witness (K12 rows given, D=149, baseline order identity R2=.040428933615,Rphi=.661998980405,RJ=−.003234735524,Rfull=−.065035952278), **order optimization finds a big drop from one swap**:
- **swap coordinates 3↔4**: R2 **.019390791170** (halves baseline, well below 2a .043910864451), Rphi **.647015195134**, RJ **−.020930932167**, Rfull invariant −.065035952278.
- **Best R_phi from swap hillclimb**: **.597010956279** at order **[0,1,2,5,6,4,3,7,8,9,10,11]** (still above known n12 best Rphi .573899143626).
- Single-swap exhaustive66, random120, greedy swap hillclimb from identity+4 random starts for R2/R_phi/R_J (141s). Hillclimb did **not** improve R2 or RJ beyond swap[3,4]; Rphi best as above.
- All 12 single coordinate sign flips + global negation: R2/Rphi/RJ max diff vs baseline **0.0** (invariant symbol relabelings). Target/Rfull invariant under all permutations.
- No local K12 entry/shear edits were run by w1 in Phase45 due wrap; lead reports w2 edit [3,6]=5 gives R2=.0132830642853,D171,Rphi=.6382588224 (not independently verified here). No R2≤0; all R2/Rphi positive. No finite-only Θ claim.

## 1. Baseline / invariants (`01_order_opt.json`, 147 s)

- K12 rows from Phase44; D=149 enum; weights u1^wt; Z=3.241831803465; target=2.263053643645; Rfull=−.065035952278 (order invariant).
- Baseline identity: R2 .0404289336148249, Rphi .661998980404623, RJ −.003234735523714.

## 2. Permutation search

| search | coverage | best result |
| :--- | :--- | :--- |
| all single swaps | 66 swaps, 2.12 s | **swap [3,4]: R2=.019390791170,Rphi=.647015195134,RJ=−.020930932167** |
| random permutations | 120 perms, seed20261245, 2.19 s | best R2 .191692017213; best Rphi .613190414049 (none beat swap) |
| greedy swap hillclimb | 5 starts×R2/Rphi/RJ, 8 sweeps cap, 141.41 s | **R2 best .019390791170** at [0,1,2,4,3,5,6,7,8,9,10,11] (swap[3,4]); **Rphi best .597010956279** at [0,1,2,5,6,4,3,7,8,9,10,11]; **RJ best −.020930932167** at swap order |
| sign flips/reflections | 12 single flips+global negation | max abs diff **0.0** invariant |

Best Rphi hillclimb order `[0,1,2,5,6,4,3,7,8,9,10,11]`: R2? Rphi .597010956279; other values in `01_order_opt.json`/`summary.json`; Rphi still **above** known n12 best `.573899143626` (no Rphi record). Best R2 swap result `.019390791170` is **below** previous witness `.040428933615` and below 2a; lead/w2 further entry edit lower `.0132830642853` reported separately (w1 did not run it).

## 3. Status / limits

- Only coordinate permutation/sign order optimization performed; no local K9/K12 entry/shear twists or column swaps in w1 due lead wrap. (w2 report: edit [3,6]=5 gives R2 .0132830642853,D171,Rphi .6382588224; not independently run here.)
- D-trie float64; no all-permutation proof (sampled hillclimb/random+all single swaps); no R2≤0; actual R2/Rphi positive; RJ/Rfull negative allowed; H−L12 positive. No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_order_opt.py` — single swaps/random/hillclimb/sign flips (~147 s).
- `outputs/01_order_opt.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
