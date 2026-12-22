# Phase 51 / Pod S / worker `c7-s-w1` — all2401 n15 shears from D141 n12 R_phi record

**Write scope:** only `runs/phase51/pod_s_spectral/w1_n15_shears/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Scanned **all 2401 s∈F7⁴** rank-1 shear extensions of the D141 n12 record to n15:
`K15 rows=[K12_i | s_i,0,0] (i=1..4), row5=[0_12|L=(1,2,3)]`.
**Best R_phi = .7217439711627698 at s=[0,0,0,0]**, D=423, R2=.422840446769817, RJ=.349594441601772, Rfull=.0339493617493805, Ea=4.576529394707505, target=2.694947024712384, Cfull=.06529130629110999.
- This **improves the prior n15 best R_phi `.72638980658`** but is **above the n12 record `.5692533082091198`** (it equals n12 Rphi .569253308209 + line .152490662954); **no n15 R_phi below n12 record and no R_phi≤0**.
- Best R2 among scans .3785973938318619 at s=[5,5,0,0], D=429 (R_phi .7718428713912653).
- K12 record validated exactly: D=141, R2=.3415892356811647, R_phi=.5692533082091198, R_full=−.0473018493392723.

## 1. Evaluation (`outputs/01_n15_shear_scan.json`, 2401 evals, 293.36 s)

- K12 given ordered rows (already reordered by Phase29/47 perm; identity order gives record values). D12all=3^12=531441, K12 syndrome→D12 offsets; kernel preimage size **141**. Preimage counts per syndrome 131–255.
- For each s: D15=(D12_kernel,000) ∪ (preimage(−s), +v) ∪ (preimage(s), −v), v=(1,1,6), wt(v)=3; weights u1^wt; D15 size range **403–651**. Stats via Phase36 n15 prefix-DP evaluator; all2401 rows saved (s,D,Rphi,R2,RJ,Rfull,Ea,target,Cfull). Progress checkpoints printed every200.
- D=423 at s=0 is **exact structural count**: φ_i=(s_i,0,0)=0 for s=0, so K12δ12+φδ3=K12δ12; δ3∈D3∩L⊥={0,±v} three values; D15=D12_kernel×{0,±v} → 3×141=423. This is consistent with formula and K15 rank5/hitting validation.
- **D discrepancy flag:** lead/w3 reported s0 D625 with same s0 metrics. Our independent formula/count gives **423**, and metrics reproduce exactly; likely w3 used a different K12 row ordering/basis or counted extra offsets. K15 best rows rank5, all16806 nonzero coefficients hit {3,4} bad0 (`02_validate_best_n15.json`); K12 D141 validated. D625 not reproduced.

## 2. Best witness full K15 rows (`02_validate_best_n15.json`)

s=[0,0,0,0], L=(1,2,3):
```
[6,4,4,0,0,3,1,4,0,2,0,6, 0,0,0]
[6,6,1,0,0,0,2,4,4,2,0,3, 0,0,0]
[0,0,0,0,0,1,0,0,3,0,0,2, 0,0,0]
[2,2,4,1,2,2,1,2,4,0,3,6, 0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0, 1,2,3]
```
rank mod7=5; hitting all7^5−1=16806 nonzero bad0; D=423; values above. This is a valid n15 hitting crystal, exact P15; D-trie stats.

## 3. Coverage / L variation / limits

- All2401 s covered for baseline L=(1,2,3), φ_i=(s_i,0,0); **no lower than s0** found, no Rphi≤0.
- L variation argument (not separately rescanned due wrap): for any hitting line L, D3∩L⊥={0,±v_L}; D15 depends on s through syndromes ±(s_i v_{L,0}). If v_{L,0}≠0 all y∈F7⁴ occur as s varies over F7⁴, giving the same D set collection; if v_{L,0}=0 only syndrome0 occurs, already the s=0 D set 3·D12_kernel. So all hitting L are covered up to reparameterization/D collisions; φ representatives with same φ·v_L give identical D. No local order/permutation/sign/edits on best n15 run due lead wrap; no K12⊗L3 length36 relevant.
- No R_phi < .5692533082091198 or ≤0; best n15 .721743971163; R2 positive. No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_n15_shear_scan.py` — all2401 scan (~293 s; progress saved every200).
- `scripts`? validation script inline in outputs `02_validate_best_n15.json` (generated from Phase36 stats/K15 hit check).
- `outputs/01_n15_shear_scan.json` (2401 rows + summaries), `02_validate_best_n15.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
