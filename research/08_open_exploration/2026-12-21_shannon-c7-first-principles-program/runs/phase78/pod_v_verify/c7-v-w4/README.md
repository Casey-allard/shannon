# c7-v-w4 — Phase-78 audit: NO genuine lower Rphi than CURRENT n21 D7721 `.9468978101681209–.9468978101683643` at monitor02:56:40. Independent baseline: **rank7, piv[0,1,2,3,4,7,11], direct brute ALL823542 nonzero bad0, full MITM D7721**, Z7.832192218161073, Ea7.4952505068511135, target4.4136727443008965, Cfull.019341592981391733, **R2 `.603579007196684` positive**, RJ `.4161688672901036`, **Rφ `.9468978101681396`**, Rfull `−.4681753191386666`; within brief range/rounding. w1 final sign gauge row0col20 2→5 gives `.9468978101681325`,RJ `.4161688672901347` same code rounding. **S w2 alternate order perm `[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20]` independently rank7 hit823542bad0,D7721: Rφ `.9468978101681405` rounded TIE not lower; R2 `.6032225582098034` LOWER improves `.000356449`; RJ `.41775721192427895` WORSE/higher `+.001588345`; Rfull/Ea/target/Cfull same — secondary R2 tradeoff only, NOT Rφ record.** S root/w5 agree. PodE w1/w2 states baseline `.9468978101681191` diff−1.8e−15 rounding completeFalse still running; PodE root absent at cutoff. n24 FINAL Phase77 record `1.0993884731214152–121775` D23163 unchanged; no valid new product. NO proof/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase78 · **4 candidates** (`S78-01..03`, `ALL78-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates |
| [submission.md](submission.md) | full phase-78 audit report |
| `outputs/audit_phase78_baseline_clean.json`, `.out` | independent D7721 baseline full MITM+brute/hist/EC |
| `outputs/audit_phase78_s_w2_alt_order_clean.json`, `.out` | independent alternate-order tie/R2/RJ audit |
| `outputs/audit_phase78_summary.json` | complete summary/monitor receipt |

## FINAL ANSWER
**Current n21 D7721 Rφ record holds at monitor; no genuine lower Rφ.** Alternate order is Rφ rounding tie, R2 lower but RJ worse — secondary tradeoff, not Rφ record. n24 unchanged D23163. No proof/Θ; corridor unchanged; α(C7⁴)=108 never upper.
- **S78-01 VALID baseline:** rank7,piv[0..5,7,11],brute823542bad0,D7721,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391733,R2 `.603579007196684`,RJ `.4161688672901036`,Rφ `.9468978101681396`,Rfull `−.4681753191386666`; positive>n9.
- **S78-02 VALID secondary order audit:** alt order Rφ `.9468978101681405` tie NOT lower; R2 `.6032225582098034` improves lower `.000356449`; RJ `.41775721192427895` worse/higher `.001588345`; Rfull/Ea/target/Cfull same; not Rφ record.
- **S78-03 VALID PodE monitor/other S:** PodE states baseline `.9468978101681191` diff−1.8e−15 rounding completeFalse at02:56:40; PodE root absent; S root complete no Rφ lower; S w1 partial baseline; n24 unchanged; no Q_H²/108/Θ overclaim. See `submission.md`.
