# W3 Phase-28 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-153, tree-6be26c8968d658d3). **Scope:** only `runs/phase28/pod_s_spectral/w3_n9_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Projection-rank classification

K≤F7^9 dim3; π:K→F7^3 last3; r=rankπ; K0=K∩(F7^6×0), dim=3−r. Hitting ⇒ K⊂A9 ⇒ uniform K⊥ exact P9 u1 minimizer via Fourier proof (nonzero k∈K has coordinate±3 ⇒ W eigen0; only zero mode survives ⇒ W^9p=θ^{-9}1). K0 must be hitting in F7^6; Alon–Füredi dimK0≤2 ⇒ r∈{1,2,3}.

- **r=1:** K0 one of7 n6 orbits. Image line L=<w>. If L is one of8 hitting lines (e.g.<1,2,3>), every nonzero multiple hits last3, so **any shear u∈F7^6 works**, K=K0+⟨(u,w)⟩; distinct shears 7^6/49=**2401 per K0 per hitting line**. Splitting iff u∈K0 mod. If L non-hitting, bad a require affine coset au+K0 disjoint B6 (open).
- **r=2:** K0 dim1 hitting line in F7^6; W=π(K) 2-plane in F7^3. No 2-plane in F7^3 can be hitting (dim≤1 by AF), so W has bad w∈B3; entire affine line v_w+K0 over w must avoid B6. Existence needs B6-avoiding affine cosets; not constructed, not proved impossible.
- **r=3:** K graph of A:F7^3→F7^6; all215 nonzero t∈B3 need At∉B6. No kernel; w4 random0/3000; no example/no impossibility proved.

## 2. Weight enumerator / formula

For any dim3 hitting K: N_a=|{d∈D9∩K⊥:a(d)=a}|; Z=ΣN_a u1^a=7^6θ^{-9}; E[a]=ΣaN_a u1^a/Z; C_full=θ^{18}ΣN_a u1^{2a}/7^{12}; target=E[a]ln(1/u1); R_full=−lnCfull−target. R2/Rphi are prefix-DP of weighted D9∩K⊥ (weights∝u1^a, prob w/Z).

- Splitting K=K0⊕L: weight counts convolve; Z,Cfull multiply; R_full,R_J,R2,Rphi add.
- r1 shear: K⊥={(y6,y3):y6∈K0⊥, y3·w=−y6·u}; D9∩K⊥={(d6,d3)∈D6×D3:d6∈K0⊥, d3·w=−d6·u}; counts coupled by shear dot product.

## 3. r1 shear probes (orbit6 lead, orbit5; L=(1,2,3); 12 random shears each; fixed order)

| K6 | split Rfull | shear Rfull range | split RJ | shear RJ range | split R2 | shear R2 range | split Rphi | shear Rphi range |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| orbit6 | +.015904210 | **[−.204708069,−.094499835]** | .186899978 | [.175028750,.211225508] | .271504684 | **[.301045446,.349537333]** | .481310714 | **[.505382487,.543977581]** |
| orbit5 | +.129422322 | **[−.077177145,+.003175785]** | .185122557 | [.173678141,.209448087] | .296514519 | **[.326263014,.374547169]** | .540143931 | **[.564170723,.602810799]** |

- **R_full more negative** under sampled shears: orbit6 down to −.2047; orbit5 down to −.0772 (some negative where split positive).
- **R2/Rphi larger than splitting in all24 sampled shears**; no sheared extension found with smaller R2/Rphi. Not exhaustive over2401 shears×8 hitting lines×orders.
- RJ can be smaller than split (orbit5 .17368<.18512) but positive in samples; Phase27 order-dependence applies.

## 4. Candidate families for w2/w4

1. Exhaustive r1 orbit5/6: 8 hitting lines×2401 distinct shears u modK0; scan R2/Rphi/RJ minima over orders; test whether R2/Rphi beat split (.2715/.4813 orbit6; .2965/.5401 orbit5).
2. r1 non-hitting image line L: shears making au+K0 avoid B6 for bad a.
3. r2: 1D hitting K0 lines + B6-avoiding affine lifts over bad w in W⊂F7^3.
4. r3 graph: SAT/CP/constraint search for A with At∉B6 for all215 bad t; random w4 failed.
5. r1 shears can substantially deepen negative R_full; test product/order for R2/Rphi.

## Files

- `scripts/01_structure.py` → `outputs/01_structure.json` (imports prior w4 n9 analyzer read-only)
- `README.md`, `submission.md`

## Verdict / gaps

**Exact:** rank decomposition r=1,2,3; any shear over hitting image line; 2401 distinct shears per K6/line; r2 B6-avoiding coset obstruction; r3 graph constraint; weight enumerator/skew formulas/product additivity. **Numeric:** sampled r1 shears deepen negative R_full; R2/Rphi larger than splitting in24 samples; no smaller R2/Rphi found. **Open:** exhaustive shear/line/order; r2/r3 examples; R2/Rphi≤0 search. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
