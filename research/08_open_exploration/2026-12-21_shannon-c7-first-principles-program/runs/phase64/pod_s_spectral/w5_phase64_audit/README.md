# w5_phase64_audit — Phase 64 Iq/ratio audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-252** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase64/pod_s_spectral/w5_phase64_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Iq formula/baseline sample values computed; no Phase64 worker outputs at audit time.

## Iq definition / baseline samples
Iq=H(p)−H(Y|X)=**log M−log Z−target** for uniform K⊥ crystals; M=|support|=7^(n−rankK); H(p)=logM, H(row)=logZ; additive under products.
- n9 C1: Mlog=6ln7, logZ=ln2.4159773526158603, target1.7084599282760013 ⇒ **Iq=9.08489705994452**.
- D141: Mlog=8ln7, Z=3.241831803464918 (independently enumerated equal D153 Z), target2.2449099777066657 ⇒ **Iq=12.146232673254032**.
- D153v2: Mlog=8ln7,Z3.241831803464918,target2.372549157898806 ⇒ **Iq=12.018593493061891**.
- n15new: Mlog=10ln7,Z=Z153×Zline, Zline=1.341830377654359 (L3 independent), target2.8225862049045243 ⇒ **Iq=15.166342108796346**.
- n18/n21 sample pending Z6min/Z9bestRphi; not computed here. Full baseline JSON in `outputs/phase64_baselines.json`.

## Pending
No Phase64 w1/w2/w4 ratio tables/candidates, independently recomputable Iq/Rphi/ratio at max-ratio candidates/adversarial q, q feasibility/H(p)/H(row) checks or w3 theory/proof-route outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w1/w2/w3/w4 present)
- **NEW observed max ratio archive D133 independently verified:** K rows [[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]]; rank4; all2400 nonzero hitting bad0; **D133,Z3.2418318034649185,Rφ=.5640953422540909,R2=.34586434164697977,target2.196383598737044,Iq12.194759052223652,ratio21.618258721112877** — exact match to w1 archive_candidates top (from phase62 w1_deep_anneal archive). Valid max observed ratio moves21.49677→21.6183; still no blowup; Rφ positive/no≤0.
- **w1 known D153 max ratio21.4967723645** (Iq12.0185934931,Rφ.5590882803).
- **w4:** independent max D153 ratio21.496772364529,min n9C0 17.70575158; coset n9C1 adversarial max ratio20.9255661722 (<base21.1433),min Rφ.4341003556; no q increased ratio. **w2 n9_searches empty/log coverage incomplete flagged**; only vertex ratios reported.
- **w3 theory:** exact identity Iq+Rφ+G=H(p)−target,G≥0; Iq/Rφ≤(H(p)−target)/Rφ−1; observed ratios17.71–21.62; C21.5 empirically plausible,C22 conservative; crude bounds22.6 pure/C~40.77; mixtures loose37–40; proof routes joint entropy/G/q-simplex/spectral. No proof C finite uniform/all-n; no overclaim.
- n18/n21 sample Iq pending factor Z (flagged). Semi-audit only; no finite-only Θ claim.

## w1 final ratios docs/outputs confirmed
- D133 full metrics independently verified/confirmed: H(p)=15.567281192442506,H(Y|X)=3.372522140218854,Z3.2418318034649185,target2.196383598737044,R2=.34586434164698,RJ=.28368175649036,Rfull=−.00564941245048,Iq12.194759052223652,ratio21.618258721112877. D143 ratio21.539456720127 below; D153new21.496772364529; no ratio>D133 in197 archive candidates.
- Samples: n9C1 9.084897059944522,n9C0 9.143809173183712,D141 12.146232673254032,D153new12.018593493061891,n15new15.166342108796348,n18new18.171647432711964,n21new21.103490553006413. Old n18/n21 Iq18.169794/18.299287 and21.317543/21.231130; new lower. n9 Z=2.4159773526158603 correct; prompt n9 Z3.2418318 is n12 value. No counterexample Iq≤22Rphi; no proof; no Rφ≤0; semi-audit; no finite-only Θ claim.
