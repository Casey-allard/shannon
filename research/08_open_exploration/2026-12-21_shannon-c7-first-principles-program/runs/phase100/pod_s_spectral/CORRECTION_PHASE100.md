# Pod S — Phase100 CORRECTION / POST-PodE-RETRACTION VERDICT

**Trigger:** PodE reports preliminary c21 DFS certificate invalid (bad Z normalization, missing zero row/factor2) and withdrawn; PodV w4 reports independent disjoint-spanning-basis bounds H_W≤.9144893/.9154979/.9314987.

## 1. Our Phase100 hyperplane certificates verified against corrected Z
Our w1/w4 weights are `p_y=u^{wt(y)}/Z` with `Z=Σ_{y∈D}u^{wt(y)}`, including the unique zero row and both members of each nonzero pair. Thus `Z=1+Σ_{w>0}count_w u^w=1+2Σ_pairs u^w`, exactly the full/corrected normalization (not PodE's withdrawn preliminary missing-zero/factor2 Z):
- n21 Z=7.832192218161073 (hist zero count1, counts>0 even),
- n24new Z=10.509473441956604,
- n30new Z=18.92239902041133.
These equal PodV w4's authoritative Z (7.832192218161072/10.509473441956603/18.922399020411333 rounding). Our hyperplane probability masses are normalized ratios p; no PodE DFS code/output or c21 was used. **No retraction of our w1/w4 hard outside>Bmax certificate is needed; PodE's withdrawn c21 claim was never ours.**

## 2. Own wording correction (important)
Our Phase100 summary wording 'every nonzero functional has outside mass ≥.090918980026475' was too strong globally. What w1/w4 actually prove rigorously is:
- every nonzero functional β on V=span(D_B) has **outside mass > Bmax=.004995645777792601** (strict), by forced-zero induction + residual enumeration/branching;
- residual-compatible functionals attain minimum outside .09091898002647505(n24new)/.09091898002647508(n21,n30new); functionals outside that residual subspace were only proven outside>Bmax, not ≥.09091898.
So rigorous bound from our cert alone: outside>Bmax (zero mass<.9950043542222073). PodV w4's global restricted bounds below strengthen this.

## 3. PodV w4 disjoint-basis certificate — independently audited by PodS
We re-read PodV w4 raw D/cert binaries and independently recomputed row-index validity/global disjointness/F7 rank of every basis/pair mass sum/H upper bound (no PodV verifier code reused). Saved `lead/outputs/audit_w4_disjoint_certs_by_podS.json`, script `lead/scripts/audit_w4_disjoint_certs.py`.
- **B=n21:** 420 bases, 5460 rows, all globally disjoint, every basis F7-rank13=dimW, recomputed sum min pair masses `.08551070058734231` ⇒ H_W≤`.9144892994126577`, outside≥`.08551070058734231`; max|recomputed−cert pair min|1.14e−16.
- **B=n24new:** 1336 bases,18704 rows, all disjoint, every basis rank14=dimW, sum `.08450213507998011` ⇒ H_W≤`.9154978649200198`, outside≥`.08450213507998011`; maxdiff6.04e−16.
- **B=n30new:** 3983 bases,75677 rows, all disjoint, every basis rank19=dimW, sum `.06850134138673679` ⇒ H_W≤`.9314986586132632`, outside≥`.06850134138673679`; maxdiff6.50e−15.
Certificate SHA256s match PodV receipts: n21 5ab391a8…, n24new 514a0f70…, n30new cbb974e7…. Scope exactly a nonzero on W=span(D_B); annihilator a gives zero mass1 but is irrelevant to rate target.
All three global restricted outside lower bounds are >Bmax=.00499564577779 by factors ~17.12,16.92,13.71, and H_W bounds are below both thresholds. PodV w4 S100-01 is CONFIRMED by our independent audit. PodV S100-02 no-gain theorem for U(W) not⊆span(t_A) is logically consistent with our proof; their S100-03 caveat ambient rank≥2 ≠ effective rank on W is correct and already reflected in our effective-rank wording.

## 4. Corrected final verdict
- **PodE corrected c21 status:** corrected DFS proved only n21/n24new c21=.010540394276585707; n30new corrected DFS not closed. We make no reliance on c21; no c21 claim from PodS.
- **Our w1/w4 hard bound outside>Bmax remains valid with correct Z** and suffices for our effective-rank≥2 no-go. PodV w4 independent global restricted bounds outside≥.0855107/.0845021/.06850134 are stronger and independently verified, also imply outside>Bmax and the no-gain theorem.
- **Final no-go:** any linear F2 map with outer A=n21 and effective rank≥2 on W=span(D_B) over B∈{n21,n24new,n30new} cannot raise effective p>p* or beat gamma; using PodV bounds directly, if U(W) not⊆span(t_A), B_bad≥m_B>Bmax contradicts gain budget; if U(W)⊆span(t_A), restriction rank≤1 scalar gap (U(W)=0 additive no gain; dim1 line in low span scalar functional not covered by hyperplane bound). Outer A=n12 ruled out by Rmin/12=.046294699>gamma and B rates≥gamma. No counterexample/no map p>p*. Effective scalar rank≤1 arbitrary functional P1 exact bound remains open/search-only; nonlinear maps outside scope. PodE c21 invalid preliminary claim withdrawn; no Phase96/97/98/99 record changes; recurrence-only not Θ(C7); corridor unchanged.
