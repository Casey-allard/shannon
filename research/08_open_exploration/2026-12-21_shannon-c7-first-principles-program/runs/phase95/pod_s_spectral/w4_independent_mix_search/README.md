# Phase 95 / W4 — independent F2 coset-mixing search (n21=n12+n9 completed; n24/n27 partial coverage)

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase95, tree-6be26c8968d658d3)
**Write scope:** `runs/phase95/pod_s_spectral/w4_independent_mix_search/` only.
No Phase92 invalid exact_dp used; full kernel coset evaluation/MITM; no D-slicing.

## 0. Bottom line

- **n21=n12(K12 D153)⊕n9(K9 Kopt D47) F2 B-first coset mixing searched
  independently; no lower than current n21 `.9468978101681191`.**
  - Built full ternary coset spectrum for K12 rank4 length12: all7^4=**2401
    cosets** exact stats; coset Rphi min `.5555363850341815` (argmin key1715),
    Rphi(0)=`.55908828028962`; coset Z uniform to4.1e−16.
  - D9 kernel rows47, weights p9, R9base `.41896528721671067`.
  - Formula `Rphi_F2(U)=R9base + Σ_{y∈D9} p9(y) R12coset(−U y)` verified:
    U=0 gives baseline additive `.9780535675063307` exactly.
  - Searched 54 single-column uniform-direction candidates + **30,000 random
    multi-column U**: best formula `.9766820704484918` (random_4), **still
    above current n21 `.9468978101681191` by +0.02978426**.
  - Best candidate full validated: Knew7×21 block `[[U,K12],[K9,0]]`
    B-first order y9 then x12; full D=**7047 rows**, **rank7**, full hitting
    bad0/823542, full stats Rphi `.9766820704486339`, R2
    `.48608495389469564`, full EC/K in JSON. Not a record.
- **No lower n21 found; current n21 record unchanged.** Propagation if a
  lower n21 Δ>0 were found: n30(new coset record1.36563321956745) lowersΔ;
  n42 lowers2Δ; n48 lowersΔ; n51 lowers2Δ; n57 lowers2Δ; n60 lowers2Δ; etc.
  No Δ.
- **n24=n15+n9 and n27=n18+n9/n15+n12 search not completed** in this short
  window (coset spectra n15 7^5=16807 / n18 7^6=117649 not evaluated):
  baseline additive gaps: n24 B15+C9new `.6874849560509868+.41896528721671098
  =1.1064502432676978` vs current n24 `1.099388473121` (+.00706177 above);
  n27 N18+C9new `1.2391139908767408` equals current n27 record, n15+C12
  `1.2465732363406019` above. No lower claim for those; coverage partial and
  honest. No Rphi≤0/counterexample; no finite-only Θ(C7) claim.
- We read Phase94 F2 coset-mix mechanism for methodology context; our n21
  coset table/search/validation were built independently with own code.

## 1. Files

- [scripts/01_n21_mix_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase95/pod_s_spectral/w4_independent_mix_search/scripts/01_n21_mix_search.py>)
- [outputs/01_n21_mix_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase95/pod_s_spectral/w4_independent_mix_search/outputs/01_n21_mix_search.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase95/pod_s_spectral/w4_independent_mix_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase95/pod_s_spectral/w4_independent_mix_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
