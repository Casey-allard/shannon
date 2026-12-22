# c7-v-w4 — Phase-80 audit: NO genuine lower n21/n24 Rφ at monitor03:32:16. CURRENT n21 D7721 `.9468978101681209–.9468978101683643` and CURRENT n24 D23163 `1.0993884731214152–121775` hold. Independent n21 baseline full MITM/brute: rank7,piv[0,1,2,3,4,7,11],hit823542bad0,D7721,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391733,R2 `.603579007196684`,RJ `.4161688672901036`,Rφ `.9468978101681396`,Rfull `−.4681753191386666`. Independent n24 baseline full MITM/brute: rank8,piv[0,1,2,3,4,7,11,21],hit5764800bad0,D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.01136990094457184,R2 `.6848302182853745`,RJ `.4974200783793137`,Rφ `1.0993884731217891`,Rfull `−.3869241080500121`. **n24 alternate order perm `[0..8,11,10,9,12..23]`: Rφ `1.0993884731217909` rounding TIE not lower; R2 `.684473769298493` LOWER improves `.000356449`; RJ `.499008423013489` WORSE/higher `+.001588345`; secondary R2 tradeoff only, NOT record.** S root complete no n24 Rφ lower/no≤0; S w2 structural32 worse; S w1/w4 none lower; PodE fresh w1/w2 states baseline `.9468978101681209/.9468978101681191` rounding complete mix; PodE root absent cutoff. Phase79 additive products n27..n48 different lengths excluded as n21/n24 candidates. Old targets stale. NO proof/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase80 · **4 candidates** (`S80-01..03`, `ALL80-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates |
| [submission.md](submission.md) | full phase-80 audit report |
| `outputs/audit_phase80_n21_baseline_clean.json`, `.out` | independent n21 D7721 baseline receipt |
| `outputs/audit_phase80_n24_baseline_alt_clean.json`, `.out` | independent n24 baseline + alt-order full MITM/brute |
| `outputs/audit_phase80_summary.json` | complete summary/monitor receipt |

## FINAL ANSWER
**Current n21 D7721 and n24 D23163 hold; no genuine lower Rφ at monitor.** n24 alternate order secondary R2 tradeoff only. No proof/Θ; corridor unchanged; α(C7⁴)=108 never upper. See `submission.md`.
