# R2-6 lq-p4l-w07 summary

No m=11 witness, no residual < 1e-12, no povm_code manifest. Round-2 completed GNS r=16 correct-conjugation reconstruction: normalized cross residual 3.263580081073688e-5 (min eig all G +1.1868885e-6, sum residual 2.32e-16, max Hi-H0 2.78e-17). Round-1 Upper W08 GNS formula audited and shown site-invariant (variation 1.84e-18) due to same permutation on both factors: it is a constant operator, not a genuine site-dependent GNS tuple (lead: upper-formula normalized residual 2.29078e-5; both non-certificates). Factor s=2..6 continuation and K>1 block-frame searches were not launched after the lead round-2 stop-searches directive; round-1 baselines recorded.

| method | ranks | best residual/Fo |
|---|---|---|
| frame-exact K=1 (round-1 inherited) | 9..16 | Fo 0.08408 (r15) to 0.12377 (r9) |
| factor-rank s=2 PSD (round-1 inherited) | 9..12 | cross residual 4.948e-4, 3.492e-4, 4.051e-4, 2.862e-4 |
| factor-rank s=3..6 PSD | 9..12 | not run (wrap-up stop-searches); utilities ready |
| block-frame K>1 | 9..16 | not run (wrap-up stop-searches); utilities ready |
| GNS r=16 correct conjugation | 16 | 3.263580081073688e-5 (PSD near-ensemble, non-certificate) |
| GNS r=16 W08 upper formula | 16 | site variation 1.84e-18 => constant operator; lead normalized residual 2.29078e-5 |

Files: README.md, submission.json, outputs/summary_r2.json, outputs/gns_r16.json, outputs/gns_r16.npz, scripts/{gns_r16.py,r2_utils.py,summarize_r2.py,graphutil.py,round1_psd_psd_search.py}.
