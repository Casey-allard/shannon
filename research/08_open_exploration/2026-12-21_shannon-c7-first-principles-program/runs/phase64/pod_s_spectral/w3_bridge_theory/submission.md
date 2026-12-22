# W3 Phase-64 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-252, tree-6be26c8968d658d3). **Scope:** only `runs/phase64/pod_s_spectral/w3_bridge_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Exact inequalities

Iq=H(p)−H(Y|X)=I(X;Y)=logM+H(q)−ΣqH(row), M=7^{n−k}. Rphi=Σq Eφ(C)−target. Define G(q)=ΣqE[H(row)−φ(C)]≥0 (H(row)≥φ(C)). Since ΣqEφ=Rphi+target:
\[
\boxed{Iq+Rphi+G=H(p)-target},\quad Iq\le H(p)-target-Rphi,\quad Iq/Rphi\le(H(p)-target)/Rphi-1.
\]
H(p)=logM+H(q)=(n−k)ln7+H(q); H(q)≤3ln7. Pure coset Hq=0.

**Crude bounds:** H(p)≤nln7 gives Iq/Rphi≤nln7/Rphi−1; if Rphi≥c n then ≤ln7/c−1 (~40.77 for c=.04659069). Pure n12 rank4 logM=8ln7,target2.37255,Rphi.559088: bound (logM−target)/Rphi−1=**22.60**, actual21.50; G=.617050. General mixtures Hq≤3ln7: crude ((n−k)ln7+3ln7)/Rphi−1 ≈**37.29** for n12K vertex Rphi.559; n9 C1≈39.78. Bounds ignore target/G and use unproven mixture min; loose.

## 2. Observed Iq/Rphi (uniform crystals/products q=δ)

| crystal | n,k | Iq | Rphi | Iq/Rphi |
|---|---:|---:|---:|---:|
| n6 K6r minRphi |6,2|6.153054|.296847404|20.7280|
| n9 C0 |9,3|9.143809|.516431575|17.7058|
| n9 C1 bestRphi |9,3|9.084897|.429682791|21.1433|
| H3 |3,1|3.1477|.152490663|20.6422|
| n12 D149 negR2 |12,4|12.0760|.658238108|18.3460|
| n12 D171 |12,4|11.960? |.638258822|18.7389|
| n12 D141 identity |12,4|12.146 |.573899144|21.1644|
| n12 D141 perm |12,4|12.1462|.569253308|21.3371|
| n12 old D153 |12,4|12.0153|.565016543|21.2653|
| **n12 new D153v2** |12,4|**12.018593**|**.559088280**|**21.4968 max**|
| n15 new⊕H3 |15,5|15.1663|.711578943|21.3136|
| n18 new⊕n6min |18,6|18.1716|.855935685|21.2302|
| n21 new⊕n9phi |21,7|21.1035|.988771071|21.3432|

Iq=(n−k)ln7−logZ−target; products additive. Ratios **17.7–21.497**; max new D153v2. Negative-R2 D149 has lower ratio18.35. **C=21.5 empirically plausible all known; C=22 conservative.** Products ratio=Rphi-weighted average factors, so stay in factor range; nonproducts may vary.

## 3. Plausibility/proof routes

No counterexample; ratios cluster~21. Empirical C≈21.5 (or conservative22). Pure-coset bound22.60 for new n12; mixtures add Hq up to3ln7 crude33–40, so need joint structure.

Routes:
1. Joint entropy/collision inequality: H(p)−target≤(C+1)Rphi+G; equivalently H(q)+logM−target−G≤(C+1)Rphi. Need control H(q) vs Rphi/G; mixtures raising Hq appear to raise Rphi (uniform q Rphi6.66).
2. Prove q-simplex lower bound Rphi(q)≥R0(K)>0 all q∈Δ343 (Phase48/58 open); crude C≤((n−k)ln7+3ln7−target_min)/R0−1 (~37 for new n12 K with R0≈.559). Need stronger mixture/Rphi≥c n for all-n constant.
3. Per-symbol Rphi≥c n would give C≤ln7/c−1 (~40.77 at c=.04659); rank-aware pure n12 gives22.6. Need uniform rank fraction/control.
4. Spectral/Λ: Iq=nΛ ln(1/u)−logm uniform crystal; bridge Λ to Rphi via inequality; unknown; Phase6 TRMI/spectral tools natural.
5. Pointwise gap G=ΣqE[H(row)−φ(C)]≥0 can be large; proving G lower bound H(p)−target−(C+1)Rphi would prove ratio. D153v2 G=.617050.
6. Finite-K proof: interval/branch/LP lower bound of Iq−C Rphi≥0 over q∈Δ343; Phase54 b* bounds φ (hence Rphi) but need H(row) upper/lower and H(p)−target control; not done.

## 4. Limits

No universal/fixed-K Iq≤C Rphi proven; C may exceed22 for untested mixtures/crystals; Rphi positivity/global q minimum unproved; no all-n proof; no finite-only Θ claim.

## Files

- `scripts/01_iq_ratio.py` → `outputs/01_iq_ratio.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Proved:** Iq+Rphi+G=H(p)−target,G≥0; Iq≤H(p)−target−Rphi; rank/Hq bounds; products ratio weighted avg. **Computed:** known ratios17.71–**21.496772** max new D153v2; pure n12 bound22.60/G.61705; mixture crude~37–40; C≈21.5 plausible,22 conservative. **Open:** rigorous Iq≤C Rphi universal/fixedK; joint Hq/G/Rphi or spectral proof; no Rphi≤0/all-n; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
