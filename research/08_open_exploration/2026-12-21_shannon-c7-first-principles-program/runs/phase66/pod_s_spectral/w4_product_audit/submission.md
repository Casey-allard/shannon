# Submission — c7-pod-s/c7-s-w4, solve-phase66

**Scope:** `runs/phase66/pod_s_spectral/w4_product_audit/` only. Prior dirs read-only.

## Results

- Independently verified n15new K15 via MITM D539 (Rphi=.7019461729036856,R2=.42917146275873286,RJ=.318212694252,Rfull=−.187679887236,Z=4.349988393135243,Cfull=.06251426854509566) and L3 D3 (Rphi=.1524906629536505,R2=.08125121108865302,Z=1.3418303776543588,Cfull=.5878471827791364).
- Constructed K18=n15new⊕L3 full6×18; rank6,hitting117648 bad0,D=1617; **Rphi=.8544368358573444**,R2=.5104226738473847,RJ=.3994639053409448,Rfull=−.10642867614778861,E=5.79095590796649,target=3.4100773858161406,Cfull=.03674883664773286. Additivity matches factor sums/products; new n18 best improves Phase63 n12new+K6min .8559356846309742 by .00149884877363 and old records .859365582298/.866100712550.
- Landscape from n15new: n21 .998793577245 >current .988771071439; n24 1.131628964053 >ref1.118176561; n21+2L3 1.006927498811; n27 1.261034453193; n30 1.403892345807; no further additive improvement. No Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n18_verify.py`; `outputs/01_n18_verify.json`.
