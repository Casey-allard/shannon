# Pod S / W3 Phase 34 — n18 6D hitting-space structure, block-triangular shears, and R2-lowering mechanisms

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-171, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase34/pod_s_spectral/w3_n18_theory/` only |
| status | phase-34 complete; block-triangular shear theorem stated/proved and verified on10 random φ (0/117648 violations); direct-sum arithmetic and n9 shear lesson quantified; candidate φ families for w2/w4; no all-n proof |

## 0. Hitting / Fourier background

n=18, dim K=6 = n/3, tight for Alon–Füredi linear hitting bound k≤n/3. Hitting K∩B18={0} (B={0,±1,±2}) ⇔ every nonzero k∈K has a coordinate3/4 ⇒ K⊂A18. Uniform p on K⊥ has Fourier support K; W1 zero eigen at±3, λ0=7/θ; nonzero k∈K has some±3 ⇒ n18 W eigen0; only zero mode survives ⇒ W^⊗18 p=θ^{-18}1; m=θ^{-18}; R18p=0 ⇒ p∈P18 exact u1 minimizer. H−L18=12ln7−18lnθ=**1.764207812223**.

## 1. Projection/extension constructions and shear theorem

**Basic 15+3 extension:** let K15≤F7^15 be hitting dim5, L=⟨ℓ⟩ a hitting line in F7^3, and φ:K15→F7^3 any linear map. Define
\[
K_{18}=\{(k_{15},\ \phi(k_{15})+t\ell): k_{15}\in K_{15},\ t\in\mathbb F_7\}.
\]
Then dim=6 and **K18 is hitting for every φ**: a nonzero element with k15≠0 hits first15 because K15 is hitting; if k15=0,t≠0, tℓ hits last3 because L is hitting. Thus hitting is independent of all15 entries of φ. Modulo adding an L-valued linear functional to φ (absorbed into t), distinct shears number \(7^{5\cdot(3-1)}=7^{10}=\mathbf{282,475,249}\) per K15 and hitting line L. Verified computationally: K15=5 direct-sum hitting lines (1,2,3), L=(1,2,3), 10 random φ (3×5): all **117,648 nonzero elements checked, 0 hitting violations** each.

**General block-triangular family:** partition coordinates into blocks, each diagonal block K_i hitting; fill off-diagonal blocks with arbitrary linear maps from earlier diagonal components into later blocks (upper/lower block triangular). For any nonzero vector, take the first block whose diagonal component is nonzero; that component belongs to the hitting block K_i and supplies a coordinate3/4; later off-diagonal shears are irrelevant. So arbitrary off-diagonal maps preserve hitting. Direct sums are the zero off-diagonal case. In particular n9bestR2⊕n9bestR2 admits arbitrary maps from the first K9 into the second 9-block; more generally n18 tight constructions need not be 15+3 extensions of a dim5 plane.

**Difference set under 15+3 shear:** \(D18(\phi)=\{(d_{15},d_3)\in D15\times D3: d_3\cdot L=0,\ d_{15}+\phi^T d_3\in K_{15}^\perp\}\). For φ=0 this is the product \((D15∩K15^\perp)\times(D3∩L^\perp)\); nonzero φ couples the factors through φ^T d3. Weight u1^{a(d15)+a(d3)}; Z,Cfull,E,target and prefix-DP R2/Rphi follow. Product additivity holds exactly for φ=0.

## 2. Direct sums / known values (R2 additive under tensor/product)

| construction | R2 | Rphi | notes |
|---|---:|---:|---|
| n9bestR2⊕n9bestR2 | **.012581517534** | **1.032863149578** | 2×(.006290758767,.516431574789); Rfull=.006351569738,RJ=−.041645140199 |
| n6bestR2^⊕3 | **.065866296676** | .936489327* | 3×.021955432225; *Rphi using orbit5 order-min .312163109 |
| n12bestR2⊕n6bestR2 | **.065866296** | — | .043910864+.021955432 |
| n15bestR2⊕line | **.109497402089** | — | .028246191+.081251211 |
| six lines | .487507266532 | .914943977722 | 6×(.081251211,.152490663) |

R2 is smallest for n9bestR2⊕n9bestR2 (.01258), but splitting n15bestR2+line is .10950; shearing the last block is a candidate to lower it.

## 3. n9 shear lesson and likelihood for n18

Phase28/30 n9 baseline: K6 ordering base alone R2=.044034953,Rphi=.331307187. Split product K6⊕L3 has R2=**.125286164**,Rphi=.483797850. The optimal φ-shear (baseline K9) has R2=**.006290759** (95.0% reduction vs split;85.7% below K6 base alone) while Rphi=**.516431575** (+6.75% vs split;+55.9% vs base). So a shear coupling can collapse R2 dramatically through prefix-collision concentration, while **Rphi increases**; R2 and Rphi minima are not aligned.

For n18 n15bestR2⊕L split R2=.109497402; a similar n9-like reduction is plausible (a speculative scaled estimate .1095×.143≈.0157, not a computation) and shears might even push below the n9bestR2⊕n9bestR2 .01258. No n18 shear was numerically evaluated in this theory task; w2/w4 must scan. Obstruction: at dim6 rate1/3 tight, available difference/coupling structures are sparser; whether R2 can go near/below zero is open. R2≤Rphi always; any R2≤0 would force Rphi≤0.

## 4. Prefix-collision / support / order effects

* Every conditional collision has support s≤3 symbols ⇒ C_i∈[1/3,1], Y_i=−lnC_i∈[0,ln3]; \(E[-\ln C_i]\in[0,\ln3]\), R2=Σ_i E[−lnC_i]−target; R2=RJ+Σ gaps.
* Split product: R2/Rphi/RJ add across blocks. Shear changes D18 from product to coupled set, altering which d15 patterns coexist with each d3; this changes early prefix collision distributions and the junction levels; R2 can fall while Rphi rises (n9 example). Coordinate order (block order and interleaving) changes prefix groups and hence order-dependent R2/Rphi; Rfull,target are order-invariant.
* Support-conditioned moments: partition prefixes by conditional support s∈{1,2,3}; each class has range [0,ln s]. Support envelopes can certify positivity at one crystal (Phase32/33), but class masses/moments are crystal-specific; no universal bound.
* Mechanisms toward R2≤0: need ΣElog≤target. Shear concentration lowers some Elog_i; target=E[a]ln(1/u1) depends on D distribution and can move either way; RJ may be negative. n9 achieved R2=.00629 with RJ=−.02082 (so gaps had to offset negative RJ). At n18 six blocks/dim6, no proof that gap sum uniformly exceeds −RJ; no lower bound on R2 beyond RJ (which can be negative).

## 5. Candidate φ / block families for w2/w4

1. 15+3 extension of n15bestR2 with L=(1,2,3): φ∈F7^{3×5} modulo L-valued functionals (7^10 distinct). Start φ=0 (split .1094974), hillclimb/random rank1/rank2 φ; target last-block coupling.
2. Apply the n9 optimal shear pattern to the last n6/n9 subblock; extend φ columns from nested n9best construction; optimize each block order.
3. General block triangular: n9bestR2⊕n9bestR2 with arbitrary off-diagonal map from first K9 into second 9-block; n6best^3 with off-diagonal maps; n12best⊕n6best with maps; arbitrary hit-diagonal blocks.
4. Coordinate interleavings/permutations of tight crystal K18; R2/Rphi order-dependent; Rfull invariant.
5. Search for R2≤0/lower bounds: scan φ, rank/structured, coordinate orders; monitor Rphi (may rise), RJ, target, support classes; any R2≤0 candidate must also have Rphi≤0 by R2≤Rphi and actual gap sum positive. No finite-only Θ claim; no all-n/uniform proof.

## 6. Files

* `scripts/01_theory.py` → `outputs/01_theory.json` — H−L18, direct-sum arithmetic, n9 shear comparison, block-triangular hitting verification (10 random φ,117648 elements each), structure/formula/candidate summary.
Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Proved/verified:** block-triangular/15+3 arbitrary shear preserves hitting (first nonzero diagonal block hits; checked 10 random φ,0/117648 violations); K18 dim6 tight rate1/3 exact P18 minimizer; D18 shear formula/7^10 distinct shears; product additivity/direct-sum values. **Numeric:** n9 shear reduced split R2 .125286→.006291 (95%) while Rphi .483798→.516432 (+6.75%); plausibly n18 shears lower split .109497, no n18 shear computed here. **Open:** actual n18 shear R2/Rphi minima, whether R2≤0/lower bound; all-n proof. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
