# c7-v-w3 — Phase-34 independent adversarial audit: n18 direct sum n9bestR2⊕n9bestR2 verified exact P18 (R2 .012581517534, R_phi 1.032863149578 positive; R_J −.04164514 negative); w3 theory/rate/hitting checks valid; w1/w4 search outputs absent, w2 log only positive >n9 min; w5 early incomplete; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-172`
**Write scope:** `runs/phase34/pod_v_verify/c7-v-w3/` only; phase0–33 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 34; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase34 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE34_RESULTS` absent at close—worker outputs only. Pod E exists not audited here.
>
> ## n18 direct sum n9bestR2⊕n9bestR2 — VALID/INDEPENDENTLY VERIFIED exact P18
> Six blocking rows `[r1,0],[r2,0],[r3,0],[0,r1],[0,r2],[0,r3]`, where r1=`[4,5,0,2,5,1,1,0,0]`, r2=`[5,3,4,5,5,6,6,1,1]`, r3=`[0,0,0,0,0,0,1,2,3]`.
> - My independent enumeration: `|K|=117649`, **all117648 nonzero hit `{3,4}`**, `K∩D18={0}`; `D=D9×D9` size **1521**, `Z=Z9²=5.83694656835274`; `Z/7^12=4.21705473168e−10=θ^−18` residual `−1.03e−24`, so `W18p=θ^−18·1` and uniform `K⊥` is exact P18 u1 minimizer.
> - **Independent D-trie:** `Ea=5.602487911091`, `target=3.299095630074`, `C_full=.036682803625`, `R_full=.006351569738`;
>   **`R_J=−.041645140200` NEGATIVE**, **`R2=.012581517534` POSITIVE** (2×`.006290758767`), **`R_phi=1.032863149578` POSITIVE** (2×`.516431574789`), `H−L=1.764207812223`. Matches w5 additive to `1e−11`; additivity diffs R2 0, Rphi `−6e−15`, RJ `−7e−14`, Rfull `−4e−16`, Cfull ratio residual `1e−17`.
>
> ## w3 n18 theory — VALID
> - n18 dim6 = n/3 tight rate `1/3` (Alon–Furedi); `H−L18=1.764207812223`.
> - Direct sums: n9best×2 `R2 .012581517534,R_phi 1.032863149578,R_full .00635157,R_J −.04164514`; n6bestR2×3 `R2 .065866297`; n12bestR2+n6bestR2 `.065866296`; n15best+line `.109497402`; six lines `R2 .487507267,R_phi .914943978`.
> - **10 random block-triangular 3×5 φ checks**, each enumerates **117648 nonzero vectors, zero violations**: for any linear φ, nonzero `(k15,φ(k15)+tL)` hits first15 if k15≠0, else tL hits last3; hitting preserved for any linear φ; dim6 tight. Theory/direct sums only; no all-n positivity proof.
>
> ## n18 search outputs — NO FINAL RESULTS at close
> - `w1_n18_direct/outputs` and `w4_n18_search/outputs` **EMPTY**; only scripts.
> - `w2_n18_shears/outputs` only `search.log` (no summary JSON/candidate/cert): baseline n6bestR2+n9bestR2 `R2 .1094974020812,R_phi .99634428793,D1287`; sparse390 evals bestR2 `.0400169629121061`; random600 evals total972 bestR2 `.0400169629121061`, bestPhi `.9684142661368806`. All positive and **> n9 min `.006290758767`**; no n18 drop below n9 or R2/R_phi≤0 in logged runs; no final minima/cert; processes running.
>
> ## w5 audit — EARLY INCOMPLETE
> `verify`: **`pass:false`, `audit_complete:false`, `core_checks_pass:true`**: independent direct-sum D-trie/additivity validated n18 D1521/R2 `.012581517534`/Rphi `1.032863149578`/RJ `−.04164514`/Rfull `.00635157`/H−L `1.764207812223`; reason no w1/w2/w4 candidate outputs at audit time; discrepancies no candidate outputs/other direct sums unaudited. w2 log baseline later appeared but no final outputs; w5 not updated.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P34-N18 | n18 n9bestR2⊕n9bestR2 P18/R2/Rphi | **VALID n18 DIRECT SUM/P18 EXACT.** K117649/117648 hit,D1521,Z=7^12θ^−18; independent D-trie RJ `−.04164514<0`, R2 `.012581517534>0`, R_phi `1.032863149578>0`, Rfull `.00635157>0`, H−L `1.764207812223`; additive 2×n9; matches w5. |
| P34-C1 | w3 n18 theory/rate/block-triangular hitting | **VALID THEORY/HITTING CHECKS.** dim6=n/3 tight; H−L18; direct sums positive R2/Rphi;10 random block-triangular φ checks each117648 nonzero zero violations; no negative/no global proof. |
| P34-S1 | w1/w2/w4 n18 search drops/negatives | **NO FINAL SEARCH RESULT.** w1/w4 outputs empty; w2 only search.log baseline + sparse/random972 evals bestR2 `.0400169629`,bestPhi `.9684142661` positive/no drop≤n9 min; no final summary JSON/minima/cert; no R2/Rphi≤0 verified. |
| P34-A1 | w5 final PASS/audit | **EARLY INCOMPLETE/NO FINAL PASS.** pass false/audit_complete false/core true; direct-sum calibration valid; candidate search unaudited; w2 log later no final outputs; no cert. |
| P34-T1 | counterexample/Theta/roots | **NO R2/RPHI≤0 COUNTEREXAMPLE; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** RJ negative persists only; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p34_receipts.{json,out}` — independent K hitting/D18/P18/D-trie; matches w5; w3 theory/block checks; w1/w2/w4 output status/w2 log; w5 early pass/discrepancies.
- `outputs/phase34_pods_poll.log`; inherited receipts.
- Pod S w3 `01_theory.json`/README; w2 `search.log` + scripts; w1/w4 scripts only; w5 `phase34_audit.json`/`verify_phase34_audit.json`/README.

## 3. Errata / scope notes
1. **n18 direct sum verified:** K117649/nonzero117648 hit,D1521,Z5.836946568353=7^12θ^−18 residual−1e−24; independent R_J `−.04164514` NEGATIVE,R2 `.012581517534` POSITIVE,R_phi `1.032863149578` POSITIVE,Rfull `.00635157`,H−L `1.764207812223`; additive 2×n9; matches w5 to1e−11.
2. **n18 search outputs:** w1/w4 outputs empty only scripts; w2 only search.log baseline n6bestR2+n9bestR2 R2 `.109497402`,Rphi `.996344288`,D1287 plus sparse390/random600 total972 evals bestR2 `.040016962912`,bestPhi `.968414266137`; positive/no drop below `.006290758767`; no final summary JSON/minima; no R2/Rphi≤0 verified; processes running.
3. **w3 theory:** dim6=n/3 tight,H−L18 `1.764207812223`;10 random block-triangular φ checks each117648 nonzero zero violations hitting preserved; direct sums positive R2/Rphi (n6best×3 `.0658663`,n15best+line `.1094974`,six lines `.4875073`); no global proof.
4. **w5 audit:** early pass false/audit_complete false/core true; direct-sum calibration validated; no w1/w2/w4 candidate outputs at its run; w2 baseline log later no final outputs; no final PASS/cert.
5. **Scope/Theta:** Pod S root absent close; Pod E not audited; Pod L absent; no R2/Rphi≤0; no complete proof/certificate; no Θ(C7) proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 4. Bottom line
Phase34 Pod S: n18 direct sum n9bestR2⊕n9bestR2 independently verified exact P18 (K117649/nonzero117648 hit,D1521,Z=7^12θ^−18); **R_J=−.04164514<0**, **R2=.012581517534>0**, **R_phi=1.032863149578>0**, Rfull `.00635157>0`, H−L `1.764207812223`; additive 2×n9; matches w5. w3 theory rate1/3 tight and 10 block-triangular φ hitting checks zero violations; direct sums positive R2/Rphi. w1/w4 outputs empty; w2 only search.log with baseline `.1094974` and sparse/random972 evals bestR2 `.0400169629`,bestPhi `.9684142661` positive/no drop≤n9 min; no final summary/minima/cert; w5 early pass false/incomplete/core direct-sum true. No R2/Rphi≤0; Pod S root/Pod L absent; no complete Θ(C7) proof; corridor unchanged.
