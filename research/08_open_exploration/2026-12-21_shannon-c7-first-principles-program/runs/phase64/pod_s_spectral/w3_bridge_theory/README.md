# Pod S / W3 Phase 64 — Iq vs Rphi: exact inequalities, observed ratios, plausibility of Iq≤C·Rphi and proof routes

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-252, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase64/pod_s_spectral/w3_bridge_theory/` only |
| status | phase-64 complete; rigorous Iq+Rphi+G=H(p)−target (G=entropy−φ gap≥0); Iq≤H(p)−target−Rphi; known ratios 17.7–21.50 max at new D153v2; C≈21.5 observed, crude bounds ~22.6 pure/33–41 mixtures; no universal Iq≤C Rphi / all-n proof |

## 0. Definitions / exact identity

Iq=H(p)−H(Y|X)=I(X;Y); general coset q∈Δ343:
\[
I_q=\log M+H(q)-\sum_c q_c H(\text{row}_c),\qquad M=|K^\perp|=7^{n-k}.
\]
Rphi=Σ_c q_c E_c φ(C)−target(q), target(q)=Σ_c q_c target_c.

For every row distribution, H(row)≥φ(C(row)) (φ is minimum entropy at collision C); define the nonnegative entropy–φ gap
\[
G(q)=\sum_c q_c E_c[H(\text{row})-\phi(C)]\ge0.
\]
Since \(\sum_c q_cE_c\phi(C)=R_\phi+target\), we get the exact accounting
\[
\boxed{I_q+R_\phi+G(q)=H(p)-target(q)}.
\]
Consequences:
\[
\boxed{I_q\le H(p)-target(q)-R_\phi\le H(p)-R_\phi},\qquad
\boxed{\frac{I_q}{R_\phi}\le\frac{H(p)-target(q)}{R_\phi}-1}.
\]
Also φ(C)≥−lnC and H(row)≥φ(C)≥−lnC; Rphi≥R2; G≥0.

## 1. Rank/entropy bounds

H(p)=logM+H(q)=(n−k)ln7+H(q), with H(q)≤log343=3ln7. For pure coset/uniform crystal q=δ0, H(q)=G? H(q)=0 and Iq=logM−logZ−target.

* Using H(p)≤nln7: Iq+Rphi≤nln7−target≤nln7 ⇒ Iq/Rphi≤nln7/Rphi−1; if Rphi≥c n then ratio≤ln7/c−1. For c≈.04659069 (new n12 per-symbol), ln7/c−1≈**40.77** (minus target/n).
* Pure rank4 n12: logM=8ln7=15.567281192; target2.372549158; **Iq=12.018593493**; bound without G: ratio≤(logM−target)/Rphi−1=**22.60** (actual21.50; G=.617050261 supplies the difference). Using G=0 gives a rigorous C=23 pure-coset bound for this exact target/Rphi; target/Rphi varies with crystal.
* General mixtures for fixed K: H(q)≤3ln7=5.837730; universal crude bound (dropping target/G):
\[
I_q/R_\phi\le\frac{(n-k)\ln7+3\ln7}{R_\phi}-1.
\]
For n12,k4 with Rphi≥vertex .559088 this is ≈**37.29**; for n9,k3 with Rphi≥.429683: (6ln7+3ln7)/.429683−1≈**39.78**. These use unproven q-simplex positivity/minimum and are loose because they ignore target and G.
* If Rphi≥c>0 constant (no n growth), the crude bound grows with n (logM term) and does not give a fixed C for all n; need either Rphi≥c n or rank-controlled H(p) with a uniform lower bound. All-n proof requires joint control of H(q), target(q), G(q), Rphi(q).

## 2. Observed Iq and Iq/Rphi (uniform crystals/products; q=δ)

| crystal | n,rank | Iq | Rphi | **Iq/Rphi** |
|---|---:|---:|---:|---:|
| n6 K6r Rphi-min |6,2|6.153054|.296847404|**20.7280**|
| n9 C0 |9,3|9.143809|.516431575|**17.7058**|
| n9 C1 bestRphi |9,3|9.084897|.429682791|**21.1433**|
| H3 |3,1|3.1477|.152490663|**20.6422**|
| n12 D149 negative-R2 |12,4|12.075998|.658238108|**18.3460**|
| n12 D171 |12,4|11.960? (11.9607)|.638258822|**18.7389**|
| n12 D141 identity |12,4|12.146? |.573899144|**21.1644**|
| n12 D141 perm |12,4|12.1462|.569253308|**21.3371**|
| n12 old D153 |12,4|12.0153|.565016543|**21.2653**|
| **n12 new D153v2** |12,4|**12.018593**|**.559088280**|**21.4968 (max)**|
| n15 new⊕H3 |15,5|15.1663|.711578943|**21.3136**|
| n18 new⊕n6min |18,6|18.1716|.855935685|**21.2302**|
| n21 new⊕n9bestRphi |21,7|21.1035|.988771071|**21.3432**|

(All Iq use Iq=(n−rank)ln7−logZ−target; products additive.) Known ratios lie **17.7–21.497**, with new D153v2 highest. **C=21.5 is empirically plausible for all known tested crystals; C=22 is a conservative finite-data bound.** Negative-R2 D149 has lower ratio18.35, so R2 negativity does not drive ratio up. Products ratio are Rphi-weighted averages of factor ratios (Iq,Rphi additive), so tensor products stay in factor ratio range; non-product shears/mixtures can raise/lower.

## 3. Plausibility / proof routes

**Plausible:** no known counterexample; ratios cluster near~21; empirically C≈21.5 (or22 conservative). Tensor products preserve range by weighted averaging. Worst finite crude: pure coset22.60; mixtures can add H(q) up to3ln7 → ~33–40 crude, so a universal proof needs joint structure, not just H≤nln7.

**Routes to Iq≤C Rphi:**
1. **Joint entropy/collision inequality:** prove \(H(p)-target \le (C+1)R_\phi+G\). Equiv since G≥0 enough to show \(H(q)+logM-target-G \le(C+1)R_\phi\). Need control H(q) (mixtures) against Rphi/G; mixtures that raise H(q) appear to raise Rphi (uniform q gives huge Rphi6.66 though ratio?); a true theorem could exploit \(\sum qH(row)\) growth with mixing.
2. **q-simplex lower bound:** prove Rphi(q)≥R0(K)>0 all q∈Δ343 (Phase48/58 global task); then crude bound \(C\le((n-k)\ln7+3\ln7-target_{\min})/R0-1\). For new n12 K with R0≈.559 gives ≤~37; need stronger mixture lower bound/Rphi≥c n for fixed all-n constant.
3. **Per-symbol bound Rphi≥c n:** if proven for a class, C≤ln7/c−1 (minus target/n); with c=.04659 gives40.77 crude; using rank-aware H(p)=(n−k)ln7 and pure cosets gives22.6 for k/n=1/3. Need uniform rank fraction/control.
4. **Spectral/Λ interpretation:** Iq=nΛ ln(1/u1)−logm for uniform crystals; bridge would relate spectral entropy Λ to Rphi and show Λ−logm/(nln1/u) ≤(C+1)Rphi/(nln1/u); no such inequality known; Phase6 TRMI/spectral tools are natural source.
5. **Pointwise gap G:** H(row)−φ(C) can be large for nonuniform rows; G subtracts from H(p)−target. For D153v2 G=.617050; proving lower bound G≥H(p)−target−(C+1)Rphi would prove the ratio; G is q- and row-dependent (entropy vs collision-min entropy).
6. **Finite-q proof:** for fixed K (e.g. new n12 or n9), enumerate/verify all q∈Δ343? Continuous; prove minimum of Iq−C Rphi≥0 via branch/interval/LP lower bounds; Phase54 b* margin enters lower bounds for Rphi and for H(row)? b* is lower bound on φ not H(row); H(row)≥φ; need upper bound H(p)−target or lower Rphi.

**Limits:** no universal Iq≤C Rphi proved; C may exceed22 for untested crystals/mixtures; Rphi positivity/global q minimum unproved; no all-n proof; no finite-only Θ claim.

## 4. Files

* `scripts/01_iq_ratio.py` → `outputs/01_iq_ratio.json` — known crystal Iq/ratios (n6,n9,H3,n12 records,n15/n18/n21 products), pure/mixture entropy bounds, G for D153v2, proof-route notes.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Proved:** Iq+Rphi+G=H(p)−target with G=ΣqE[H(row)−φ(C)]≥0; Iq≤H(p)−target−Rphi; rank/Hq bounds; products additive ratio weighted average. **Computed:** known ratios max **21.496772** at new D153v2, min17.71; pure n12 bound22.60/actualG.61705; crude mixture bound~37–40; C≈21.5 empirically plausible, C=22 conservative. **Open:** rigorous universal/fixed-K Iq≤C Rphi; need joint H(q)/G/Rphi control or Rphi≥c n/spectral inequality; no Rphi≤0/all-n proof; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
