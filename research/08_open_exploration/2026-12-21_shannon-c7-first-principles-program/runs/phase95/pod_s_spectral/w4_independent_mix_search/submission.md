# Submission — c7-pod-s/c7-s-w4, solve-phase95

**Scope:** `runs/phase95/pod_s_spectral/w4_independent_mix_search/` only. Prior dirs read-only.

## Results

- n21=n12(K12 D153)⊕n9(K9 Kopt D47) F2 B-first coset mixing independent: all2401 K12 cosets exact, Rcos min .5555363850341815, R0 .55908828028962, coset Z uniform; D9 kernel47, R9base .41896528721671067; formula U=0 .9780535675063307 exact. Searched54 single-col uniform candidates+30000 random multi-column U: best formula .9766820704484918, > current n21 .9468978101681191 by .02978426, no lower. Best full validated K7×21 D7047,rank7,hittingbad0/823542, Rphi .9766820704486339,R2 .48608495389469564.
- n24=n15+n9 baseline1.1064502432676978 vs current1.099388473121 (gap+.00706177); n27=n18+n9 baseline1.2391139908767408 equals current n27, n15+n12 baseline1.2465732363406019; coset spectra for n15/n18 not evaluated due short window, search not completed/honest coverage.
- No lower/Rphi≤0. Propagation if lower n21 Δ>0 hits n30(new1.36563321956745)Δ,n42 2Δ,n48 Δ,n51 2Δ,n57 2Δ,n60 2Δ; no Δ. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n21_mix_search.py`; `outputs/01_n21_mix_search.json`.
