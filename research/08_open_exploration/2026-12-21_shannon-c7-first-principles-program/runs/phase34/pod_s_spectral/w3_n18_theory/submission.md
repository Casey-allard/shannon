# W3 Phase-34 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-171, tree-6be26c8968d658d3). **Scope:** only `runs/phase34/pod_s_spectral/w3_n18_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. n18 hitting/extension theorem

n18 dim6=n/3 tight (Alon–Füredi); hitting ⇒K⊂A18 ⇒ uniform K⊥ exact P18 u1 minimizer; H−L18=12ln7−18lnθ=**1.764207812223**.

**15+3 shear:** K15 hitting dim5, L=⟨ℓ⟩ hitting line in F7^3, any linear φ:K15→F7^3:
\[
K_{18}=\{(k,\phi(k)+t\ell):k∈K_{15},t∈F_7\}
\]
is hitting for every φ: k≠0 hits first15; k=0,t≠0 gives tℓ hitting last3. Distinct shears modulo L-valued φ: \(7^{5·2}=7^{10}=\mathbf{282,475,249}\) per K15,L. Verified: K15=5 direct-sum hitting lines, 10 random φ (3×5), all **117,648 nonzero elements, 0 violations**.

**General block-triangular:** diagonal blocks hitting, arbitrary off-diagonal maps from earlier blocks into later blocks; first nonzero diagonal component lies in a hitting block and supplies coord3/4. Direct sums are zero off-diagonal special case; n9bestR2⊕n9bestR2 admits arbitrary maps from first K9 into second 9-block.

**D18 shear:** \(D18(\phi)=\{(d15,d3):d3·L=0,\ d15+\phi^T d3∈K15^\perp\}\). φ=0 gives product D15∩K15⊥ × (D3∩L⊥); nonzero φ couples factors.

## 2. Direct-sum values (verified arithmetic)

| construction | R2 | Rphi |
|---|---:|---:|
| n9bestR2⊕n9bestR2 | **.012581517534** | **1.032863149578** |
| n6bestR2^⊕3 | **.065866296676** | .936489327* |
| n12bestR2⊕n6bestR2 | **.065866296** | — |
| n15bestR2⊕line | **.109497402089** | — |
| six lines | .487507266532 | .914943977722 |

*Rphi n6 order-min orbit5 .312163109×3. n9bestR2² also has Rfull=.006351569738,RJ=−.041645140199.

## 3. n9 shear lesson / likelihood n18

n9 K6base R2=.044034953,Rphi=.331307187. Split product K6⊕L3: R2=**.125286164**,Rphi=.483797850. Optimal φ-shear: R2=**.006290759** (95.0% reduction vs split;85.7% below base) but Rphi=**.516431575** (+6.75% vs split;+55.9% vs base). Shear collapses R2 via prefix concentration while **Rphi rises**; minima not aligned.

For n18 n15bestR2⊕L split R2=.109497402: a similar n9-like reduction is plausible (speculative scaled .1095×.143≈.0157, not computed) and might fall below n9bestR2² .01258; no n18 shear numerically evaluated in this theory task. Dim6 tight structures may be sparser; whether R2→0 or ≤0 is open. R2≤Rphi; R2≤0 would force Rphi≤0.

## 4. Prefix/support/order & R2≤0 mechanism

C_i∈[1/3,1] (≤3 symbols), Y_i∈[0,ln3]; R2=Σ E[−lnC_i]−target=RJ+Σgaps. Split product adds R2/Rphi/RJ; shear couples D factors, changing early prefix collisions/junction; R2 can fall while Rphi rises. Coordinate order changes prefix groups (R2/Rphi order-dependent; target/Rfull invariant). Support-class moments s∈{1,2,3} give per-crystal envelopes only, no universal bound. R2≤0 needs ΣElog≤target; shear concentration lowers some Elog while target can move either way; RJ can be negative (n9 RJ=−.02082, R2=.00629); no proof gap sum uniformly offsets −RJ at n18.

## 5. Candidate families for w2/w4

1. 15+3 shear of n15bestR2 with L=(1,2,3), φ∈F7^{3×5} mod L-valued (7^10 distinct); random/rank1/rank2/hillclimb from split.
2. Apply n9 optimal shear pattern to last n6/n9 subblock; nested extension; optimize block order.
3. General block triangular: n9bestR2⊕n9bestR2 with arbitrary off-diagonal map first K9→second9-block; n6best^3, n12best⊕n6best; arbitrary hit-diagonal blocks.
4. Coordinate interleavings/permutations; order-dependent R2/Rphi vs invariant Rfull.
5. Monitor R2/Rphi; any R2≤0 requires Rphi≤0 by R2≤Rphi. No all-n/uniform proof.

## Files

- `scripts/01_theory.py` → `outputs/01_theory.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Proved/verified:** block-triangular/15+3 arbitrary shear preserves hitting (checked 10 random φ,0/117648 violations); K18 dim6 tight rate1/3 exact P18 minimizer; D18 shear formula/7^10 shears; product additivity/direct-sum values. **Numeric:** n9 shear cut split R2 .125286→.006291 (95%) while Rphi .483798→.516432 (+6.75%); n18 shears plausibly lower split .109497 but uncomputed here. **Open:** actual n18 shear minima, R2≤0/lower bound, all-n proof. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
