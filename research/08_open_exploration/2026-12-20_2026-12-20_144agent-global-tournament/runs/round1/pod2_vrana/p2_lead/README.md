# `p2_lead` — Pod 2 (`pod2_vrana`) Lead Synthesis

Full synthesis: [`../POD2_SUMMARY.md`](../POD2_SUMMARY.md)  
Structured submission: [`submission.json`](submission.json)  
Runnable audit: [`script.py`](script.py) → [`output.json`](output.json)  
Live gate v3 re-checks: [`recheck_p2_w11_gate_v3.json`](recheck_p2_w11_gate_v3.json), [`recheck_p2_w12_gate_v3.json`](recheck_p2_w12_gate_v3.json)

## Proved / Exact Arithmetic Checks Executed by `p2_lead/script.py`
- Verified exact co-homomorphism witnesses: $\overline{C_7} \le C_5$ (`[0,1,2,3,4,0,1]`), $\overline{C_9} \le \overline{C_7}$ (`[0,1,0,1,2,3,4,5,6]`), $C_5 \le C_7$ (`[0,2,4,6,3]`).
- Verified exact `p2_w11` graph-level Gate 1 failure values ($C_5^{\boxtimes 2} = 25/\sqrt{15} = 6.454972 > 5.555556$; $C_7^{\boxtimes 2} = 49/\sqrt{15} = 12.651746 > 10.888889$) and uniform-formula $\overline{C_7} \le C_5$ threshold ($a \ge 12$).
- Verified exact `p2_w11` Fourier cubic symbols at $a=1.75$: $\widehat{T}_7(2,2,3) = -0.57034586$, $\widehat{T}_7(3,3,1) = -0.37485592$, $|\widehat{T}(2,2,3)|/(\widehat{T}(2,5,0)\sqrt{\widehat{T}(3,4,0)}) = 1.364152$, $|\widehat{T}(3,3,1)|/(\widehat{T}(3,4,0)\sqrt{\widehat{T}(1,6,0)}) = 3.058408$.
- Verified live `checks/verify_candidate.py` (`2026-12-20-v3`) on `p2_w11` (`passed: true`, `2.129s`, exit `0`) and `p2_w12` (`passed: false`, failed `gate3.C7_below_vartheta`, `1.043s`, exit `2`).
- Verified schema, status vocabulary, file completeness, and numeric v3 replay across all 23 worker directories (`p2_w01`–`p2_w23`).

## Numerical Lead Checks
- Multi-start SLSQP simplex-min checks of $T_G(1.75)$ on `P6` (`3.26614026`), `C5` (`2.35702260`), `C7` (`3.29983165`), `Cbar7` (`2.47487373`), `C9` (`4.26614026`), `Cbar9` (`2.65395521`), `C11` (`5.26614026`), `C19` (`9.26614026 >= 9 = alpha(C19)`): confirms Vrana Axiom 3 violations ($\overline{C_7} \le C_5$ excess `+0.11785113`, $\overline{C_9} \le \overline{C_7}$ excess `+0.17908148`) and exact odd-cycle detachment onto $P_6 + \overline{K}_{k-3}$ for $k \ge 4$ (within `1.2e-13`).

## What Was Killed / Not Claimed
- `p2_w12`'s v1 gate pass (`8.88e-16` rounding) is killed cleanly by gate v3.
- `p2_w11` is **not** claimed as a proved $\Theta(C_7)$ upper bound or Vrana dual corner (supermultiplicative unless uniform wins for all $d$; shrinking `a_crit(d)`; Axiom 3 fails).
- Legacy hyphenated `candidates/P2-W01-{BUDGETRAY,DIAGTWIST}` are excluded as hardcoded toy/control uniform-ray assignments (not part of `p2_w01..p2_w23`).
- All 7 consolidated Round-1 obstruction families (proposed **Buckets 29–35**) are documented in [`../POD2_SUMMARY.md`](../POD2_SUMMARY.md).

## Reproducibility
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_lead/script.py
```
